"""
Linear perturbations: the Einstein-Boltzmann hierarchy.

Conformal Newtonian gauge, following Ma & Bertschinger (1995). The equations as
implemented -- including the derivation of the adiabatic initial conditions --
are written out in `docs/src/perturbation_equations.md`. Read that alongside this
file: a sign error in a Boltzmann hierarchy is invisible until it surfaces as a
wrong power spectrum, so the derivation is kept where it can be checked.

Each Fourier mode evolves independently (the equations are linear over a
homogeneous background), so "solving" means picking a k and integrating one ODE
system from deep in radiation domination to today.

Time variable is x = ln a: the interesting physics -- horizon crossing, equality,
recombination -- is spread over eight decades in a, and a linear grid would spend
all its effort where nothing happens.
"""

using LinearAlgebra: BLAS
using OrdinaryDiffEq: ODEProblem, ODEFunction, CompositeAlgorithm, solve, KenCarp4,
    DP8, DiscreteCallback, CallbackSet
using SparseArrays: SparseMatrixCSC, sparse, nzrange, rowvals
import QuadGK

# --- Background cache -------------------------------------------------------
#
# The right-hand side is evaluated tens of thousands of times per mode, and it
# needs ℋ(a), η(a), the Thomson rate, and the baryon sound speed each time.
# Computing η(a) from its integral inside the RHS -- which is the obvious thing
# to write -- runs a fresh adaptive quadrature per evaluation and costs gigabytes.
# Everything here depends only on the background, not on k, so it is tabulated
# once and shared across every mode.

struct BackgroundCache{C,R,I1,I2,I3,I4,I5,I6,I7,T,D}
    cosmo::C
    rec::R
    ℋ::I1        # x = ln a  ->  aH        [1/Mpc]
    η::I2        # x         ->  conformal time [Mpc]
    κ̇::I3        # x         ->  a nₑ σ_T  [1/Mpc]
    c_s2::I4      # x         ->  baryon sound speed squared
    P_mν::I5      # x         ->  massive-neutrino P/ρ_c0
    dP_mν_dx::I6  # x         ->  d(P_mν/ρ_c0)/dln a
    rhoP_mν::I7   # x         ->  massive-neutrino (ρ+P)/ρ_c0
    Ω::NamedTuple{(:γ, :ν, :b, :c),NTuple{4,T}}   # today's densities
    drag::D       # x -> dark-matter drag rate [1/Mpc] and sound speed squared, or nothing
end

"Solvers take the species from `c` and the expansion from `bg`."
_check_cache(c, bg) = _same_universe(c, bg.cosmo) || throw(ArgumentError(
    "this BackgroundCache belongs to another cosmology: make one with BackgroundCache(c, rec)"))

function BackgroundCache(c::Cosmology, rec::RecombinationSolution;
    x_min=log(1e-10), x_max=0.0, n=6000)
    n >= 5 || throw(ArgumentError("BackgroundCache requires n ≥ 5"))
    _check_recombination(c, rec)
    xs = range(x_min, x_max; length=n)
    as = exp.(xs)

    ℋs = [ℋ(c, a) for a in as]
    # η from one exact integral to the first node plus a running integral of
    # dη = dx/ℋ. A separate adaptive quadrature from a = 0 at every node gives the
    # same numbers and took nearly all of the time spent here.
    invℋ = _smooth_table(xs, 1 ./ ℋs)
    ηs = similar(ℋs)
    ηs[1] = conformal_time(c, as[1])
    hx = step(xs)
    gl = sqrt(3 / 5) / 2
    for i in 2:n
        xm = (xs[i-1] + xs[i]) / 2
        ηs[i] = ηs[i-1] + hx / 18 * (5invℋ(xm - gl * hx) + 8invℋ(xm) + 5invℋ(xm + gl * hx))
    end
    κ̇s = [-τ_dot(rec, a) for a in as]

    # Baryon sound speed (CLASS `thermodynamics.c`, index_th_cb2):
    #
    #     c_s² = k_B T_b / (μ m_H c²) · [ 1 - (1/3) dlnT_b/dlna ]
    #
    # Two things here are easy to get wrong, and both matter at high k because
    # c_s² sets the baryon Jeans scale:
    #
    #  * **μ, the mean molecular weight.** ρ_b/n_total = μ m_H with
    #    μ = (1 + 3.9715 f_He)/(1 + f_He + x_e) -- helium weighs its actual mass in
    #    units of m_H, not its nucleon count. The plasma is fully ionized before
    #    recombination, so every electron counts as a particle: μ ≈ 0.59. After
    #    recombination the electrons are gone and μ ≈ 1.23. Using μ = 1 makes c_s²
    #    ~1.7x too small in the era that actually matters.
    #
    #  * **The bracket is not a constant.** It equals 4/3 only while T_b ∝ 1/a
    #    (tightly Compton-coupled). Once the gas decouples thermally it cools as
    #    1/a² and the bracket becomes 5/3. Taking it from the actual T_b(a) rather
    #    than hard-coding 4/3 keeps both regimes right.
    fHe = f_He(c)
    Tbs = [T_matter(rec, redshift(a)) for a in as]
    dlnT_dlna = _slope(log.(Tbs), hx)
    c_s2s = map(as, Tbs, dlnT_dlna) do a, T_b, slope
        μ = (1 + 3.9715 * fHe) / (1 + fHe + x_e(rec, redshift(a)))
        # the light that reionizes the gas also heats it, so its T(a) no longer tells T(ρ)
        response = rec.late !== nothing && redshift(a) < rec.late.z ?
                   rec.late.slope(log(1 + redshift(a))) : -slope / 3
        Constants.k_B_SI * T_b / (μ * Constants.m_H_SI * Constants.c_SI^2) * (1 + response)
    end

    # Massive-neutrino background pressure enters the Horndeski scalar equation
    # through p̃̇_m. Evaluating its momentum integral and a finite difference on
    # every ODE RHS call made a single massive-ν MG mode needlessly expensive.
    # Tabulate it once on the same uniform ln(a) grid. The derivative stencils
    # and pressure interpolants are fourth-order accurate.
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    P_mνs, rhoP_mνs = zero(ℋs), zero(ℋs)
    if !isempty(mν)
        for (i, a) in enumerate(as), m in mν
            P = P_over_ρc0(m, a)
            P_mνs[i] += P
            rhoP_mνs[i] += ρ_over_ρc0(m, a) + P
        end
    end
    dP_mνs_dx = _slope(P_mνs, hx)

    drag = nothing
    if rec.dm !== nothing
        s = rec.dm.model
        T = [T_dark_matter(rec, redshift(a)) for a in as]
        R = [drag_rate(s, c, redshift(a), T_matter(rec, redshift(a)), t) for (a, t) in zip(as, T)]
        # c² = (k_B/m)(T_χ - dT_χ/dln a / 3), with T_χ = ratio × T_cmb/a
        ratio = T .* as ./ c.Tcmb
        c2 = [_thermal(c.Tcmb / a * (4r - d) / 3, s.m) for (a, r, d) in zip(as, ratio, _slope(ratio, hx))]
        drag = (rate=_smooth_table(xs, R), c2=_smooth_table(xs, c2))
    end

    BackgroundCache(c, rec,
        # Cubic, so that the coefficients of the ODE have no kinks for the step-size
        # controller to trip over and κ̇ is accurate through recombination.
        _smooth_table(xs, ℋs),
        _smooth_table(xs, ηs),
        _smooth_table(xs, κ̇s),
        _smooth_table(xs, c_s2s),
        _smooth_table(xs, P_mνs),
        _smooth_table(xs, dP_mνs_dx),
        _smooth_table(xs, rhoP_mνs),
        NamedTuple{(:γ, :ν, :b, :c)}(float.(promote(Ω_γ(c), _Ω_or_zero(c, MasslessNeutrinos), Ω_b(c), Ω_c(c)))), drag,
    )
end

"Fourth-order derivative of samples with spacing `h`."
function _slope(f, h)
    n = length(f)
    d = similar(f)
    d[1] = (-25f[1] + 48f[2] - 36f[3] + 16f[4] - 3f[5]) / 12h
    d[2] = (-3f[1] - 10f[2] + 18f[3] - 6f[4] + f[5]) / 12h
    for i in 3:n-2
        d[i] = (f[i-2] - 8f[i-1] + 8f[i+1] - f[i+2]) / 12h
    end
    d[n-1] = (3f[n] + 10f[n-1] - 18f[n-2] + 6f[n-3] - f[n-4]) / 12h
    d[n] = (25f[n] - 48f[n-1] + 36f[n-2] - 16f[n-3] + 3f[n-4]) / 12h
    d
end

# --- Massive-neutrino momentum grid -----------------------------------------

"""
    MassiveNuGrid

Gauss nodes in comoving momentum q for the weight q f₀(q). The perturbations of slow neutrinos do
not vanish at q → 0, and the integrands q²εf₀Ψ are then a smooth function times this weight, but not
times the q³f₀ of the background density, for which the error falls only like a power of the number of nodes.

Massive neutrinos are the one species that cannot be reduced to a fluid. A fluid
has a single velocity at each point. A free-streaming gas of *massive* particles
has particles of different momenta moving at different speeds through the same
point, and that spread in velocity is precisely what erases small-scale structure.
So the perturbation has to be tracked as a function of momentum -- a whole
hierarchy per momentum bin -- which is why this is expensive and why it is the last
thing to get implemented in any Boltzmann code.
"""
struct MassiveNuGrid{T<:Real}
    q::Vector{Float64}
    w::Vector{Float64}       # weights of ∫dq
    f0::Vector{T}            # f₀(q)
    dlnf0::Vector{T}         # dln f₀/dln q as the quadrature sees it, `_quadrature_slope`
end

"The distribution without derivatives: it fixes the nodes."
_plain(d::FermiDirac) = FermiDirac(_value(d.ξ))
_plain(d::WarmRelic) = WarmRelic(_plain(d.dist))
_plain(d::TabulatedNu) = TabulatedNu(q -> _value(d.f0(q)), q -> _value(d.dlnf0(q)))
_plain(d) = d

"""
Momentum beyond which `dist` has less than 1e-7 of its energy, at least 25. The background density is an integral to
infinity, and the perturbations must see the same particles.
"""
_momentum_reach(dist::NeutrinoDistribution) = lock(() -> get!(() -> _find_momentum_reach(dist), _NU_REACH, dist), _NU_NODES_LOCK)

function _find_momentum_reach(dist)
    energy(q) = quadgk(u -> (x = u / (1 - u); x^3 * nu_f0(dist, x) / (1 - u)^2), q / (1 + q), 1.0; rtol=1e-3)[1]
    total, q = energy(0.0), 25.0
    while energy(q) > 1e-7 * total
        q *= 1.25
        q < 1e4 || throw(ArgumentError("this momentum distribution has more than 1e-7 of its energy above q = 10⁴"))
    end
    q
end

function MassiveNuGrid(nq::Int; dist::NeutrinoDistribution=FermiDirac(), qmax=_momentum_reach(_plain(dist)))
    plain = _plain(dist)
    W(q) = q * nu_f0(plain, q)
    slope(d, q, w) = _quadrature_slope(x -> nu_dlnf0(d, x), W, q, w, qmax)
    q, w, plain_slope = lock(_NU_NODES_LOCK) do
        get!(_NU_NODES, (nq, float(qmax), plain)) do
            q, w = QuadGK.gauss(W, nq, 0.0, qmax; rtol=1e-10)
            (q, w ./ W.(q), slope(plain, q, w))
        end
    end
    f0 = [nu_f0(dist, x) for x in q]
    eltype(f0) === Float64 && return MassiveNuGrid(q, w, f0, plain_slope)
    MassiveNuGrid(q, w, f0, convert(typeof(f0), slope(dist, q, w .* W.(q))))
end

"""
    _quadrature_slope(g, W, q, w, qmax)

Values gᵢ at the Gauss nodes `q` (weights `w`) of the weight `W` for which Σ wᵢgᵢp(qᵢ) = ∫W g p dq for every
polynomial p of lower degree than the number of nodes.

A perturbation of a collisionless species is Ψ(q) = (dln f₀/dln q)·Φ(q), and the momentum enters Φ only through the
speed q/ε, so Φ is smooth whatever the spectrum. The slope is not smooth when the spectrum has a peak, where it
swings from large positive to large negative values between two nodes. The hierarchies are linear in the slope;
with these values they integrate it exactly, and only the smooth Φ is sampled.
"""
function _quadrature_slope(g, W, q, w, qmax)
    λ = [1 / prod(q[i] - q[j] for j in eachindex(q) if j != i; init=1.0) for i in eachindex(q)]
    y = similar(q)
    first(quadgk(0.0, q..., qmax; rtol=1e-10, norm=v -> maximum(abs, v)) do x
        @. y = λ / (x - q)                       # Lagrange polynomials, barycentric form
        W(x) * g(x) / sum(y) .* y ./ w
    end)
end

const _NU_NODES = Dict{Any,NTuple{3,Vector{Float64}}}()
const _NU_REACH = Dict{Any,Float64}()
const _NU_NODES_LOCK = ReentrantLock()

@inline _nu_grid(G::MassiveNuGrid, _) = G
@inline _nu_grid(G::Tuple, s) = G[s]
@inline _nu_grid(G::AbstractVector{<:MassiveNuGrid}, s) = G[s]

"""
Number of momentum nodes for wavenumber `k`. Ten give the density today to 1e-5 for neutrinos up to 1 eV. Warm dark
matter is most of the matter, and past its cutoff what is left of its perturbation is the sum of particles that
have run out of step by k times the difference of their free-streaming distances, so the nodes have to follow that phase.
"""
function _momentum_nodes(c, mν, k)
    n = 10
    for m in mν
        _is_warm(m) || continue
        Ωr = Ω0(get_species(c, Photons)) * (1 + 0.2271 * 3.044)
        Ωm = _value(Ω0(get_species(c, Baryons)) + Ω0(get_species(c, ColdDarkMatter)) + ρ_over_ρc0(m, 1.0))
        y = _value(m.y1)
        λ = log(max(8 / 3 * _value(Ωr) / Ωm * y, exp(1))) / (y * _value(Constants.H0_in_invMpc(c.h)) * sqrt(_value(Ωr)))
        n = max(n, min(10 + ceil(Int, 5 * _value(k) * λ), 64))
    end
    n
end

_massive_ν_grids(mν, nq) = Tuple(MassiveNuGrid(nq; dist=m.dist) for m in mν)

"Background density integral ∫dq q²ε f₀ on the grid, in units where ρ ∝ this/a⁴."
function _Iρ(G::MassiveNuGrid, am)
    s = 0.0
    @inbounds for i in eachindex(G.q)
        ε = sqrt(G.q[i]^2 + am^2)
        s += G.w[i] * G.q[i]^2 * ε * G.f0[i]
    end
    s
end

# --- State vector layout ----------------------------------------------------
#
# 1              δ_c
# 2              θ_c
# 3              δ_b
# 4              θ_b
# 5              φ                       (evolved, not reconstructed -- see below)
# iγ .. iγ+lγ    F_γ0 .. F_γ,lmax_γ      photon temperature
# iE+2 .. iE+lγ  E_γ2 .. E_γ,lmax_γ      photon polarization, as -4√6 E_ℓ/(2ℓ+1)
# iν .. iν+lν    F_ν0 .. F_ν,lmax_ν      massless neutrinos
# iM ..          Ψ_ℓ(q) for each massive species, each q node: the momentum-
#                resolved hierarchy. Indexed by _imν below.

struct Layout
    lmax_γ::Int
    lmax_ν::Int
    lmax_m::Int
    nq::Int
    nmν::Int          # number of massive neutrino species
    iγ::Int
    iE::Int
    iν::Int
    iM::Int
    # decaying DM + its dark radiation. The block sits at the very end of the
    # state so that a cosmology without dcdm has exactly the layout it always
    # had. idc = δ_dcdm, idc+1 = θ_dcdm; idr..idr+lmax_dr = density-weighted
    # dark-radiation moments F_ℓ (CLASS convention: F carries ρ_dr a⁴/ρ_c0).
    has_dcdm::Bool
    lmax_dr::Int
    idc::Int
    idr::Int
    # dark-energy fluid perturbations (w ≠ −1): δ_fld, θ_fld at the very end
    has_fld::Bool
    ifld::Int
    # Horndeski scalar: two slots — img = H0·v_X, img+1 = v̇_X (coordinate-
    # time derivative, dimensionless), for the second-order scalar EOM
    has_mg::Bool
    img::Int
    # light axion, two slots at the very end: δφ/φ_start and (φ̇ perturbation)/(m φ_start)
    # while the field is followed, δ and θ once it is averaged over its swings
    has_axion::Bool
    iax::Int
    n::Int
end

function Layout(lmax_γ, lmax_ν; lmax_m=8, nq=0, nmν=0, has_dcdm=false, lmax_dr=17,
    has_fld=false, has_mg=false, has_axion=false)
    iγ = 6
    iE = iγ + (lmax_γ + 1) - 2          # there is no E_0 and no E_1
    iν = iE + (lmax_γ + 1)
    iM = iν + (lmax_ν + 1)
    n_mν = iM - 1 + nmν * nq * (lmax_m + 1)
    idc = n_mν + 1
    idr = idc + 2
    n_dc = has_dcdm ? (idr + lmax_dr) : n_mν
    ifld = n_dc + 1
    n_fld = has_fld ? (ifld + 1) : n_dc
    img = n_fld + 1
    n_mg = has_mg ? img + 1 : n_fld
    iax = n_mg + 1
    n = has_axion ? iax + 1 : n_mg
    Layout(lmax_γ, lmax_ν, lmax_m, nq, nmν, iγ, iE, iν, iM,
        has_dcdm, lmax_dr, idc, idr, has_fld, ifld, has_mg, img, has_axion, iax, n)
end

"Index of Ψ_ℓ(q_iq) for massive species `s`."
@inline _imν(L::Layout, s, iq, ℓ) =
    L.iM + ((s - 1) * L.nq + (iq - 1)) * (L.lmax_m + 1) + ℓ

"""
    PerturbationSolution

The solved hierarchy for one wavenumber `k` (1/Mpc).
"""
struct PerturbationSolution{C,R,K<:Real,S,M,B,F}
    cosmo::C
    rec::R
    k::K
    sol::S
    lmax_γ::Int
    lmax_ν::Int
    lmax_m::Int
    nq::Int
    nmν::Int
    mg::M          # HorndeskiFunctions for an MG run, nothing otherwise
    bg::B          # the BackgroundCache the mode was solved on
    fld::F         # dark-energy sector as solved: (; de, cs2, ppf), or nothing
end

_layout(p::PerturbationSolution) =
    Layout(p.lmax_γ, p.lmax_ν; lmax_m=p.lmax_m, nq=p.nq, nmν=p.nmν,
        has_dcdm=get_species(p.cosmo, DecayingCDM) !== nothing,
        # Mirror the solve: a Horndeski scalar replaces the fluid's perturbations,
        # so `solve_perturbations` drops the fld state slot when mg is attached
        # (fld = nothing). The reconstruction must match, or every index past
        # ifld (img, and the massive-ν tower) is off by one.
        has_fld=_fld_species(p.cosmo) !== nothing && p.mg === nothing,
        has_mg=p.mg !== nothing, has_axion=get_species(p.cosmo, LightAxion) !== nothing)

# Decaying-DM parameters threaded through the RHS: the decay rate and the two
# background ln-density histories (needed at every step for the source terms).
_dcdm_params(c::Cosmology) = begin
    dc = get_species(c, DecayingCDM)
    dc === nothing ? nothing :
    (Γ=dc.Γ, lnρd=dc.lnρ, lnρr=get_species(c, DecayRadiation).lnρ)
end

# The dark-energy species whose perturbations must be evolved: any non-Λ fluid.
# A cosmological constant has no perturbations (exactly — (1+w) = 0).
_fld_species(c::Cosmology) = begin
    de = get_species(c, AbstractDarkEnergy)
    de isa CosmologicalConstant ? nothing : de
end

_dwda(s::W0WaDarkEnergy, a) = -s.wa
_dwda(s::AbstractDarkEnergy, a) = ForwardDiff.derivative(x -> w(s, x), a)

# Does w(a) cross −1 anywhere the perturbations are evolved? (A canonical
# scalar field cannot — 1+w = φ̇²/ρ ≥ 0 — so quintessence always says no.)
_crosses_w_minus1(s::QuintessenceDE) = false
function _crosses_w_minus1(s::AbstractDarkEnergy)
    lo, hi = false, false
    for x in range(log(1e-9), 0.0; length=4000)
        opw = 1 + w(s, exp(x))
        opw > 1e-8 && (hi = true)
        opw < -1e-8 && (lo = true)
        lo && hi && return true
    end
    false
end

# --- Metric ------------------------------------------------------------------
#
# φ is *evolved*, not reconstructed. The tempting alternative -- eliminate φ̇
# between the energy and momentum constraints and get φ algebraically -- is
# numerically fatal outside the horizon: there Δ and 3ℋΘ/k² agree to several
# significant figures and cancel, so the answer is the difference of two large
# nearly-equal numbers.
#
# Either constraint can supply φ̇, and they are not numerically equal:
#
#   momentum:  φ̇ = -ℋψ + (3/2)(H₀²a²/k²) Θ
#   energy:    φ̇ = [ -(3/2) H₀²a² Δ - (k²-3K)φ - 3ℋ²ψ ] / (3ℋ)
#   and        ψ = φ - (9/2)(H₀²a²/k²) Σ_σ
#
# The energy form relaxes φ at the rate k²/3ℋ, which is not a rate in the problem:
# deep inside the horizon it exceeds the oscillation frequency k by k/3ℋ (a factor
# 75 at k = 0.05/Mpc today) and makes a purely oscillatory system stiff. The
# momentum form has no such term, but it does not control the energy constraint
#
#   𝓔 = (k²-3K)φ + (3/2)H₀²a² (Δ + 3ℋΘ/k²) = 0
#
# either: any initial 𝓔 decays only as 1/a while the terms in it fall as a⁻² in
# radiation domination, so the relative error grows. Damp it, as is done in numerical
# relativity, by adding a multiple of 𝓔 itself:
#
#   φ̇ = -ℋψ + (3/2)(H₀²a²/k²) Θ - c ℋ 𝓔/(k² - 3K + 3ℋ²)
#
# 𝓔 is zero for every solution of Einstein's equations, so this changes nothing but
# the fate of errors, which now decay at the rate cℋ. `energy_constraint_residual`
# reports what is left of 𝓔 in a solved mode.
#
# ψ is safe to get algebraically: the anisotropic stress Σ_σ is a small
# correction, not a cancelling one.

"""
    _massive_ν_moments(u, L, G, k, a, mν)

Integrate the momentum-resolved hierarchy back down to the three numbers the
Einstein equations actually want: δρ, (ρ̄+P̄)θ, (ρ̄+P̄)σ, all in units of ρ_c0.

    δρ      ∝ (1/a⁴) ∫dq q² ε    f₀ Ψ₀
    (ρ̄+P̄)θ ∝ (k/a⁴) ∫dq q³      f₀ Ψ₁
    (ρ̄+P̄)σ ∝ (2/3a⁴) ∫dq q⁴/ε   f₀ Ψ₂

normalised by the same ∫dq q²ε f₀ the *background* uses, so the two are consistent
by construction rather than by coincidence.
"""
@inline function _massive_ν_moments(u, L, G, k, a, mν)
    δρ = ρPθ = ρPσ = 0.0
    for (s, m) in enumerate(mν)
        d, t, σ = _massive_species_moments(u, L, _nu_grid(G, s), k, a, m, s)
        δρ += d
        ρPθ += t
        ρPσ += σ
    end
    (δρ, ρPθ, ρPσ)
end

"The same three moments for massive species number `s` alone."
@inline function _massive_species_moments(u, L, Gs, k, a, m, s)
    am = m.y1 * a
    norm = m.Ω_rel / m.F_norm / a^4
    Iδ = Iθ = Iσ = 0.0
    @inbounds for iq in 1:L.nq
        q = Gs.q[iq]
        ε = sqrt(q^2 + am^2)
        wf = Gs.w[iq] * Gs.f0[iq] * q^2
        i0 = _imν(L, s, iq, 0)
        Iδ += wf * ε * u[i0]
        Iθ += wf * q * u[i0+1]
        Iσ += wf * q^2 / ε * u[i0+2]
    end
    (norm * Iδ, norm * k * Iθ, norm * (2 / 3) * Iσ)
end

"""
    _massive_ν_mg_moments(u, du, L, G, k, a, mν)

The extra massive-neutrino moments the Horndeski scalar EOM needs on top of
[`_massive_ν_moments`](@ref): the pressure perturbation δP and the coordinate-time
(x = ln a) derivative of the shear (ρ̄+P̄)σ. All in ρ_c0 units, same normalisation.

    δP        ∝ (1/3a⁴) ∫dq q⁴/ε f₀ Ψ₀
    d/dx[(ρ̄+P̄)σ] = (2/3)[ -4·norm·Σ q⁴/ε Ψ₂ + norm·Σ q⁴(Ψ₂'/ε - a²m²Ψ₂/ε³) ]

using norm ∝ a⁻⁴ (⇒ d ln norm/dx = -4), d(1/ε)/dx = -a²m²/ε³, and Ψ₂' = dΨ₂/dx =
`du[…,2]` (the ℓ=2 hierarchy RHS, since the ODE integrates in x). The δP integral
weights q⁴/ε by Ψ₀ exactly as the shear weights it by Ψ₂ — the same kernel, the
monopole rather than the quadrupole.
"""
@inline function _massive_ν_mg_moments(u, du, L, G, k, a, mν)
    δP = 0.0
    dρPσ = 0.0
    for (s, m) in enumerate(mν)
        Gs = _nu_grid(G, s)
        am = m.y1 * a
        norm = m.Ω_rel / m.F_norm / a^4
        Iδp = 0.0
        Iσ = 0.0
        IdσA = 0.0
        @inbounds for iq in 1:L.nq
            q = Gs.q[iq]
            ε = sqrt(q^2 + am^2)
            wf = Gs.w[iq] * Gs.f0[iq]
            Ψ0 = u[_imν(L, s, iq, 0)]
            Ψ2 = u[_imν(L, s, iq, 2)]
            dΨ2 = du[_imν(L, s, iq, 2)]
            Iδp += wf * q^4 / ε * Ψ0
            Iσ += wf * q^4 / ε * Ψ2
            IdσA += wf * q^4 * (dΨ2 / ε - am^2 * Ψ2 / ε^3)
        end
        δP += norm * (1 / 3) * Iδp
        dρPσ += (2 / 3) * norm * (-4 * Iσ + IdσA)
    end
    (δP, dρPσ)
end

const _CONSTRAINT_DAMPING = 5.0

_axion_background(::Nothing, a, averaged=nothing) = nothing
# at the moment of the average both descriptions hold; `averaged` says which one the state is in
function _axion_background(s::LightAxion, a, averaged=nothing)
    am = a * s.m * 1.602176634e-19 / (Constants.ħ_SI * Constants.c_SI) * Constants.Mpc_SI
    (averaged === nothing ? !_is_field(s, a) : averaged[]) &&
        return (; field=false, am, B=s.B, f=zero(s.Ω), p=zero(s.Ω), ρ=s.Ω / a^3, h=s.Ω / a^3)
    f, p = _field(s, a)
    (; field=true, am, B=s.B, f, p, ρ=s.B * (f^2 + p^2), h=2 * s.B * p^2)           # h = ρ + P
end

"""
δρ and (ρ+P)θ of a light axion, units of ρ_c0. While the field is followed, `y` = δφ/φ_start and `q` = δφ̇/(m φ_start) are those an observer
falling with the cold dark matter sees, whose clock is ahead by T = `θ_c`/k². On large scales δφ = φ′T is a hundred times larger than what matters, and it drops out.
"""
@inline _axion_moments(y, q, θ_c, k, ℋ_, ax) = ax.field ?
    (2 * ax.B * (ax.p * q + ax.f * y - 3ℋ_ * ax.p^2 * θ_c / k^2), 2 * ax.B * ax.p * (k^2 / ax.am * y + ax.p * θ_c)) :
    (ax.ρ * y, ax.ρ * q)

"Frequency of a light axion above its mass, squared speed of its waves after the average over the swings."
_axion_speed²(k, am) = (r = k / am; (r / (1 + sqrt(1 + r^2)))^2)

"Pressure of a light axion, its derivative by ln a, and its perturbation δP, units of ρ_c0; `y` and `q` as in `_axion_moments`."
@inline function _axion_pressure(y, q, θ_c, k, ℋ_, ax)
    ax.field || return (zero(ax.ρ), zero(ax.ρ), _axion_speed²(k, ax.am) * ax.ρ * (y + 3ℋ_ * q / k^2))
    dP = -2 * ax.B * ax.p * (3 * ax.p + 2 * ax.am / ℋ_ * ax.f)
    (ax.B * (ax.p^2 - ax.f^2), dP, 2 * ax.B * (ax.p * q - ax.f * y) + ℋ_ * dP * θ_c / k^2)
end

"Perturbed expansion 3(φ + ℋT)′ - θ_c for observers who fall with the cold dark matter."
function _falling_expansion(u, k, K, a, ℋ_, H0, ψ, φ̇, b)
    (; ργ, ρν, ρb, ρc, ρdc, ρdr, ρfld, wfld, ρPmν, ax, mg) = b
    slowing = mg === nothing ?                                                                                   # ℋ² - ℋ′
              1.5 * H0^2 * a^2 * (4 / 3 * (ργ + ρν + ρdr) + ρb + ρc + ρdc + (1 + wfld) * ρfld + ρPmν + ax.h) - K : -mg[5] * ℋ_^2
    3 * (φ̇ + ℋ_ * ψ - slowing * u[2] / k^2) - u[2]
end

"""
Newtonian δ and θ of a light axion averaged over its swings. The terms with ℋ and k² remove what swings at 2m in the density, to first order in
H/m and (k/am)²; `E` is the perturbed expansion.
"""
function _axion_average(y, q, θ_c, k, ℋ_, E, ax)
    (; am, f, p) = ax
    ρ = f^2 + p^2 + 3ℋ_ / am * f * p
    δρ = 2 * (p * q + f * y) + 3ℋ_ / am * (f * q + p * y) - E / am * f * p + (k / am)^2 * f * y
    (δρ / ρ - 3ℋ_ * θ_c / k^2, k^2 / am * (p * y - f * q) / ρ + θ_c)
end

@inline function _metric(u, L, k, K, a, ℋ_, H0, ργ, ρν, ρb, ρc, G, mν,
    ρdc=0.0, ρdr=0.0, ρfld=0.0, wfld=-1.0, ppf=false, cs2f=1.0, Pmν=0.0,
    mg=nothing, ax=nothing)
    δ_γ = u[L.iγ]
    θ_γ = 3k / 4 * u[L.iγ+1]
    s2 = _curvature_streaming(K, k, 2)
    σ_γ = u[L.iγ+2] / (2s2)
    δ_ν = u[L.iν]
    θ_ν = 3k / 4 * u[L.iν+1]
    σ_ν = u[L.iν+2] / (2s2)
    φ = u[5]

    pre = 1.5 * H0^2 * a^2 / k^2
    Δ = ρc * u[1] + ρb * u[3] + ργ * δ_γ + ρν * δ_ν
    Θtot = ρc * u[2] + ρb * u[4] + (4 / 3) * ργ * θ_γ + (4 / 3) * ρν * θ_ν
    Σσ = (4 / 3) * ργ * σ_γ + (4 / 3) * ρν * σ_ν

    if L.nmν > 0
        dρ_m, ρPθ_m, ρPσ_m = _massive_ν_moments(u, L, G, k, a, mν)
        Δ += dρ_m
        Θtot += ρPθ_m
        Σσ += ρPσ_m / s2                    # Ψ₂ contains s₂ like F₂
    end

    if L.has_dcdm
        # dcdm is a plain matter fluid; the dark radiation is carried as CLASS's
        # density-weighted moments F_ℓ = (physical moment)·ρ_dr a⁴/ρ_c0, so its
        # Einstein-sum entries are δρ = F0/a⁴, (ρ+p)θ = kF1·(3/4)(4/3)/a⁴ = ...
        # δρ_dr = F0/a⁴, (ρ+p)θ_dr = k F1/a⁴, (ρ+p)σ_dr = (2/3) F2/a⁴.
        Δ += ρdc * u[L.idc] + u[L.idr] / a^4
        Θtot += ρdc * u[L.idc+1] + k * u[L.idr+1] / a^4
        Σσ += (2 / 3) * u[L.idr+2] / a^4
    end

    if ax !== nothing
        δρ_ax, ρPθ_ax = _axion_moments(u[L.iax], u[L.iax+1], u[2], k, ℋ_, ax)
        Δ += δρ_ax
        Θtot += ρPθ_ax
    end

    γp = 0.0
    if L.has_fld
        if ppf
            # PPF (Fang–Hu–Lewis 0808.3125; CLASS perturbations.c 7180-7265,
            # Newtonian branch): one evolved variable Γ = u[ifld]; δρ_fld and
            # (ρ+p)θ_fld are algebraic in Γ and the everything-else sums (which
            # is why this block sits after all other species). Units: CLASS
            # densities are H0²·(ρ/ρ_c0), hence the explicit H0² factors.
            # (ρ̃+p̃)_tot without the fld; Pmν = Σ_mν(ρ+P) passed from the caller
            ρpt = (4 / 3) * (ργ + ρν + ρdr) + ρb + ρc + ρdc + Pmν + (ax === nothing ? 0.0 : ax.h)
            θt = Θtot / ρpt
            x = (0.4 * k / ℋ_)^2 * cs2f
            Γf = x > 1e3 ? 0.0 : u[L.ifld]
            S = pre * ρfld * (1 + wfld) * θt / ℋ_
            γp = x > 1e3 ? 0.0 : ℋ_ * (S / (1 + x) - (1 + x) * Γf)
            Y = 4.5 * a^2 * H0^2 * ρpt / (k^2 * s2^2)
            ρpθf = ρfld * (1 + wfld) * θt -
                   (2 / 3) * k^2 * ℋ_ / (a^2 * H0^2) / (1 + Y) *
                   (S - γp / ℋ_ - Γf)
            δρf = -(2 / 3) * k^2 * s2^2 * Γf / (a^2 * H0^2) - 3 * ℋ_ * ρpθf / k^2
            Δ += δρf
            Θtot += ρpθf
        else
            # exact fluid in (δ, Q = (1+w)θ): no anisotropic stress,
            # (ρ+p)θ = ρ·Q directly.
            Δ += ρfld * u[L.ifld]
            Θtot += ρfld * u[L.ifld+1]
        end
    end

    if mg === nothing
        ψ = φ - 3 * pre * Σσ
        k2K = k^2 - 3K
        𝓔 = k2K * φ + pre * (k^2 * Δ + 3 * ℋ_ * Θtot)
        φ̇ = -ℋ_ * ψ + pre * Θtot - _CONSTRAINT_DAMPING * ℋ_ * 𝓔 / (k2K + 3 * ℋ_^2)
        return (φ, ψ, φ̇, θ_γ, σ_γ, δ_γ, θ_ν, σ_ν, δ_ν, γp, Δ, Θtot)
    end

    # Horndeski branch: B&S 1404.3713 eqs. 3.18-3.19, coordinate
    # time. The scalar carries its own second-order EOM (evaluated in _rhs!
    # after the hierarchy derivatives are known); here everything is
    # algebraic in the state (φ, v_X, v̇_X):
    #   ψ  from the anisotropy constraint, with the (α_M−α_T)·H·v_X shift and all
    #      matter couplings divided by M*² (B&S tildes);
    #   Φ̇  from the momentum constraint 3.18, using v_m = −aθ_m/k² so that
    #      (ρ̃+p̃)v_m = −3H0²·a·Θtot/(k²M*²). Conformal φ' = a·Φ̇.
    # Evolving Φ from the momentum rather than the Hamiltonian constraint is
    # what keeps the system stable sub-horizon; the Hamiltonian constraint is
    # then a monitored invariant, not an equation of motion.
    αB, αK, αM, M2, dlnH, hm, αT = mg
    H = ℋ_ / a
    vX = u[L.img] / H0
    vdX = u[L.img+1]
    ψ = (1 + αT) * φ + (αM - αT) * H * vX - 3 * pre * Σσ / M2
    Vm = -3 * H0^2 * a * Θtot / (k^2 * M2)
    Φ̇ = (-(2 - αB) * H * ψ + αB * H * vdX +
         (2 * dlnH + hm) * H^2 * vX - Vm) / 2
    (φ, ψ, a * Φ̇, θ_γ, σ_γ, δ_γ, θ_ν, σ_ν, δ_ν, γp, Δ, Θtot)
end

"""
    _metric_background(bg, dcdm, fld, mgf, x)

Every background number [`_metric`](@ref) needs at x = ln a, in units of ρ_c0. The
right-hand side and all the after-the-fact evaluations (line-of-sight sources, `Ψ`,
second order) go through here, so they cannot disagree about which species exist.
"""
@inline function _metric_background(bg, dcdm, fld, mgf, x, averaged=nothing)
    c = bg.cosmo
    a = exp(x)
    ℋ_ = bg.ℋ(x)
    ργ = bg.Ω.γ / a^4
    ρν = bg.Ω.ν / a^4
    ρb = bg.Ω.b / a^3
    ρc = bg.Ω.c / a^3
    ρdc = dcdm === nothing ? 0.0 : exp(dcdm.lnρd(x))
    ρdr = dcdm === nothing ? 0.0 : exp(dcdm.lnρr(x))
    ρfld = fld === nothing ? 0.0 : ρ_over_ρc0(fld.de, a)
    wfld = fld === nothing ? -1.0 : w(fld.de, a)
    ppf = fld !== nothing && fld.ppf
    cs2f = fld === nothing ? 1.0 : fld.cs2
    # background (ρ+P) of the massive neutrinos, needed by the PPF S-term and
    # by the Horndeski matter-enthalpy sum and a light axion (zero without massive neutrinos)
    ax = _axion_background(get_species(c, LightAxion), a, averaged)
    ρPmν = (ppf || mgf !== nothing || ax !== nothing) ? bg.rhoP_mν(x) : 0.0

    mg = nothing
    if mgf !== nothing && x >= mgf.x_on
        M2 = mgf.M_star2(x)
        # matter (ρ+p) sums, in ρ/ρ_c0 units; DE is the scalar itself
        rpm = (4 / 3) * (ργ + ρν + ρdr) + ρb + ρc + ρdc + ρPmν + (ax === nothing ? 0.0 : ax.h)
        # d ln H/dx = −(3/2)(ρ+p)_tot/ρ_tot takes *every* species, so the scalar's
        # own background (1+w)ρ belongs here as soon as w ≠ −1. The matter-only
        # enthalpy hm is a different quantity and must not contain it.
        de = _fld_species(c)
        rpde = de === nothing ? 0.0 : (1 + w(de, a)) * ρ_over_ρc0(de, a)
        H0 = Constants.H0_in_invMpc(c.h)
        dlnH = -1.5 * (rpm + rpde) / (ℋ_ / (a * H0))^2
        hm = 3 * H0^2 * a^2 * rpm / (ℋ_^2 * M2)
        mg = (mgf.α_B(x), mgf.α_K(x), mgf.α_M(x), M2, dlnH, hm, mgf.α_T(x))
    end
    (; a, ℋ_, ργ, ρν, ρb, ρc, ρdc, ρdr, ρfld, wfld, ppf, cs2f, ρPmν, mg, ax)
end

@inline _metric(u, L, k, K, H0, G, mν, b::NamedTuple) =
    _metric(u, L, k, K, b.a, b.ℋ_, H0, b.ργ, b.ρν, b.ρb, b.ρc, G, mν, b.ρdc, b.ρdr,
        b.ρfld, b.wfld, b.ppf, b.cs2f, b.ρPmν, b.mg, b.ax)

"""
    energy_constraint_residual(p, a)

Relative violation of the energy (00) Einstein constraint,

    3ℋ(φ̇ + ℋψ) + (k² - 3K)φ + (3/2)H₀²a²Δ = 0,

in units of the largest of its terms. The solver takes φ̇ from the momentum
constraint and only damps violations of this one at a few times the Hubble rate, so
the residual measures the accuracy of a solved mode without a reference code. General
relativity only.
"""
function energy_constraint_residual(p::PerturbationSolution, a)
    p.mg === nothing || throw(ArgumentError(
        "the GR energy constraint does not hold for a Horndeski solution"))
    c, x = p.cosmo, log(a)
    K = spatial_curvature_K(c)
    H0 = Constants.H0_in_invMpc(c.h)
    ℋ_ = p.bg.ℋ(x)
    m = _metric_evaluator(p)(p.sol(x), x)
    φ, ψ, φ̇, Δ = m[1], m[2], m[3], m[11]
    terms = (3 * ℋ_ * (φ̇ + ℋ_ * ψ), (p.k^2 - 3K) * φ, 1.5 * H0^2 * a^2 * Δ)
    sum(terms) / maximum(abs, terms)
end

"Metric evaluator for a solved mode: `(u, x) -> ` the full tuple `_metric` returns, (φ, ψ, φ̇, …)."
function _metric_evaluator(p::PerturbationSolution)
    c = p.cosmo
    L = _layout(p)
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    G = _massive_ν_grids(mν, max(L.nq, 1))
    dcdm = _dcdm_params(c)
    K = spatial_curvature_K(c)
    H0 = Constants.H0_in_invMpc(c.h)
    (u, x) -> _metric(u, L, p.k, K, H0, G, mν,
        _metric_background(p.bg, dcdm, p.fld, p.mg, x))
end

"""
Free-streaming coefficients of the total-angular-momentum multipoles of helicity m and spin s of one
mode, for u_ℓ ∝ X_ℓ/(2ℓ+1) [Pitrou, Pereira & Lesgourgues, arXiv:2005.12119, eqs 5, 6, 9 and 10]. With
s_ℓ = √(q²-Kℓ²)/k and c_ℓ = √((ℓ²-m²)(ℓ²-s²))/ℓ: `s[ℓ+1]` = s_ℓ, `dn[ℓ+1]` = c_ℓ s_ℓ/(2ℓ+1),
`up[ℓ+1]` = c_{ℓ+1} s_{ℓ+1}/(2ℓ+1) and, for the last equation, `top[ℓ+1]` = c_ℓ s_ℓ/(ℓ-μ) with
μ = max(m, s). They hold in curved space, where multipoles of the plane wave times a fixed angular
pattern, which many codes evolve for polarization and for tensors, are wrong by O(Ω_k).
"""
function _tower_coefficients(K, k, lmax, m=0, spin=0)
    μ = max(m, spin)
    s = _constant([_curvature_streaming(K, k, ℓ, m) for ℓ in 0:(lmax+1)])
    cs = [ℓ <= μ ? zero(s[1]) : sqrt((ℓ^2 - m^2) * (ℓ^2 - spin^2)) / ℓ * s[ℓ+1] for ℓ in 0:(lmax+1)]
    (; s, μ, dn=[cs[ℓ+1] / (2ℓ + 1) for ℓ in 0:lmax], up=[cs[ℓ+2] / (2ℓ + 1) for ℓ in 0:lmax],
        top=[ℓ <= μ ? zero(s[1]) : cs[ℓ+1] / (ℓ - μ) for ℓ in 0:lmax])
end

"First index (of ℓ = 0, stored or not), lowest and highest multipole of every free-streaming hierarchy in the state."
function _towers(L::Layout)
    towers = [(L.iγ, 0, L.lmax_γ), (L.iE, 2, L.lmax_γ), (L.iν, 0, L.lmax_ν)]
    for s in 1:L.nmν, iq in 1:L.nq
        push!(towers, (_imν(L, s, iq, 0), 0, L.lmax_m))
    end
    L.has_dcdm && push!(towers, (L.idr, 0, L.lmax_dr))
    towers
end

"Interior of a multipole tower: du_ℓ = rate·(dn_ℓ u_{ℓ-1} - up_ℓ u_{ℓ+1}) - damp·u_ℓ."
@inline function _tower!(du, u, i0, ℓs, tw, rate, damp)
    @inbounds @simd ivdep for ℓ in ℓs
        du[i0+ℓ] = rate * (tw.dn[ℓ+1] * u[i0+ℓ-1] - tw.up[ℓ+1] * u[i0+ℓ+1]) -
                   damp * u[i0+ℓ]
    end
end

const _LAYER_START = 0.3

"""
Absorbing layer on the upper part of a free-streaming tower. A finite hierarchy reflects
part of what streams into its top, and the reflection comes back down to the monopole after
kη ≈ 2ℓmax: with ℓmax = 50 it put 6e-4 into P(k) at k = 5/Mpc. In flat and open space nothing
that streams to high ℓ returns, and in closed space only after light has crossed half the
universe, so the layer removes it. The moments the metric needs change by less than 1e-6
against a hierarchy with ℓmax = 450.
"""
@inline function _absorb!(du, u, i0, lmax, rate)
    l0 = floor(Int, _LAYER_START * lmax)
    @inbounds @simd ivdep for ℓ in l0+1:lmax
        du[i0+ℓ] -= rate * ((ℓ - l0) / (lmax - l0))^2 * u[i0+ℓ]
    end
end

"""
Last equation of a tower (M&B eq. 65, with curvature 2005.12119 eqs 9 and 10), which lets power leave
at the top, and the absorbing layer. `drain` is cot_K(η) in the units of `rate`.
"""
@inline function _tower_top!(du, u, i0, ℓ, tw, rate, drain, damp)
    du[i0+ℓ] = rate * tw.top[ℓ+1] * u[i0+ℓ-1] - ((ℓ + 1 + tw.μ) * drain + damp) * u[i0+ℓ]
    _absorb!(du, u, i0, ℓ, rate)
end

function _rhs!(du, u, p, x)
    bg, k, K, L, G, mν, dcdm, fld, mgf, tw, te, averaged = p
    sv = tw.s
    c = bg.cosmo
    H0 = Constants.H0_in_invMpc(c.h)
    η = bg.η(x)
    κ̇ = bg.κ̇(x)
    c_s2 = bg.c_s2(x)
    b = _metric_background(bg, dcdm, fld, mgf, x, averaged)
    (; a, ℋ_, ργ, ρν, ρb, ρc, ρdc, ρdr, ρfld, wfld, cs2f, mg) = b
    use_ppf = b.ppf

    φ, ψ, φ̇, θ_γ, σ_γ, δ_γ, θ_ν, σ_ν, δ_ν, γp = _metric(u, L, k, K, H0, G, mν, b)

    δ_c, θ_c, δ_b, θ_b = u[1], u[2], u[3], u[4]
    iγ, iE, iν = L.iγ, L.iE, L.iν
    F_γ2 = u[iγ+2]
    Π = F_γ2 + u[iE+2]             # couples temperature to polarization

    R = 4 * ργ / (3 * ρb)          # photon-to-baryon momentum ratio
    inv = 1 / ℋ_                   # d/dx = (1/ℋ) d/dη
    s(ell) = @inbounds sv[ell+1]
    drain = inv * k * _curvature_cot_closure(K, k, η)

    du[1] = inv * (-θ_c + 3 * φ̇)
    du[2] = inv * (-ℋ_ * θ_c + k^2 * ψ)
    du[3] = inv * (-θ_b + 3 * φ̇)
    du[4] = inv * (-ℋ_ * θ_b + c_s2 * k^2 * δ_b + k^2 * ψ + κ̇ * R * (θ_γ - θ_b))
    du[5] = inv * φ̇
    if bg.drag !== nothing
        Rχ = bg.drag.rate(x)
        du[2] += inv * (bg.drag.c2(x) * k^2 * δ_c + Rχ * (θ_b - θ_c))
        du[4] += inv * ρc / ρb * Rχ * (θ_c - θ_b)
    end

    # ---- Photons: temperature ----------------------------------------------
    du[iγ] = inv * (-(4 / 3) * θ_γ + 4 * φ̇)
    dθ_γ = k^2 * (δ_γ / 4 - s(2)^2 * σ_γ) + k^2 * ψ + κ̇ * (θ_b - θ_γ)
    du[iγ+1] = inv * (4 / (3k)) * dθ_γ                       # F_γ1 = (4/3k) θ_γ
    du[iγ+2] = inv * ((8 / 15) * s(2) * θ_γ - (3 / 5) * k * s(3) * u[iγ+3] +
                       κ̇ * (-F_γ2 + Π / 10))
    _tower!(du, u, iγ, 3:(L.lmax_γ-1), tw, inv * k, inv * κ̇)
    _tower_top!(du, u, iγ, L.lmax_γ, tw, inv * k, drain, inv * κ̇)

    # ---- Photons: polarization ---------------------------------------------
    _tower!(du, u, iE, 2:(L.lmax_γ-1), te, inv * k, inv * κ̇)
    du[iE+2] += inv * κ̇ * 3Π / 5
    _tower_top!(du, u, iE, L.lmax_γ, te, inv * k, drain, inv * κ̇)

    # ---- Massless neutrinos: the same hierarchy, but free-streaming (κ̇ = 0) --
    du[iν] = inv * (-(4 / 3) * θ_ν + 4 * φ̇)
    du[iν+1] = inv * (4 / (3k)) * (k^2 * (δ_ν / 4 - s(2)^2 * σ_ν) + k^2 * ψ)
    du[iν+2] = inv * ((8 / 15) * s(2) * θ_ν - (3 / 5) * k * s(3) * u[iν+3])
    _tower!(du, u, iν, 3:(L.lmax_ν-1), tw, inv * k, 0.0)
    _tower_top!(du, u, iν, L.lmax_ν, tw, inv * k, drain, 0.0)

    # ---- Massive neutrinos: one hierarchy per momentum bin -------------------
    # The factor q/ε is the particle's *velocity*. When q ≫ am̃ it is 1 and these
    # reduce exactly to the massless equations above; when q ≪ am̃ it tends to 0,
    # the free-streaming term shuts off, and the neutrinos start to cluster like
    # matter. Nothing switches over by hand -- the transition is in q/ε, and it
    # happens at a different time for each momentum bin. That spread is the whole
    # reason a fluid approximation fails here.
    if L.nmν > 0
        for (jν, m) in enumerate(mν)
            Gs = _nu_grid(G, jν)
            am = m.y1 * a
            @inbounds for iq in 1:L.nq
                q = Gs.q[iq]
                ε = sqrt(q^2 + am^2)
                dlnf0 = Gs.dlnf0[iq]
                qkε = q * k / ε

                i0 = _imν(L, jν, iq, 0)
                du[i0] = inv * (-qkε * u[i0+1] - φ̇ * dlnf0)
                du[i0+1] = inv * (qkε / 3 * (u[i0] - 2 * s(2) * u[i0+2]) -
                                  (ε * k / (3q)) * ψ * dlnf0)
                _tower!(du, u, i0, 2:(L.lmax_m-1), tw, inv * qkε, 0.0)
                _tower_top!(du, u, i0, L.lmax_m, tw, inv * qkε, drain, 0.0)
            end
        end
    end

    # ---- Decaying DM and its dark radiation ---------------------------------
    # Transcribed from CLASS 3.3.4 perturbations.c (~9305-9355), Newtonian gauge
    # (metric_continuity = −3φ', metric_euler = k²ψ, metric_shear = 0). The dr
    # moments are density-weighted, F_ℓ = (physical)·ρ_dr a⁴/ρ_c0, so the decay
    # source enters linearly through f' = aΓρ_dcdm a⁴ (per conformal time).
    if L.has_dcdm && dcdm !== nothing
        idc, idr = L.idc, L.idr
        aΓ = a * dcdm.Γ
        f = ρdr * a^4
        fp = aΓ * ρdc * a^4                       # df/dη = aΓ ρ_dcdm a⁴

        du[idc] = inv * (-u[idc+1] + 3 * φ̇ - aΓ * ψ)
        du[idc+1] = inv * (-ℋ_ * u[idc+1] + k^2 * ψ)

        du[idr] = inv * (-k * u[idr+1] + 4 * φ̇ * f + fp * (u[idc] + ψ))
        du[idr+1] = inv * (k / 3 * u[idr] - (2 / 3) * k * s(2)^2 * u[idr+2] +
                           (4 / (3k)) * k^2 * ψ * f + (fp / k) * u[idc+1])
        du[idr+2] = inv * ((8 / 15) * (3 / 4) * k * u[idr+1] -
                           (3 / 5) * k * (s(3) / s(2)) * u[idr+3])
        du[idr+3] = inv * (k / 7 * (3 * s(3) * s(2) * u[idr+2] -
                                    4 * s(4) * u[idr+4]))
        _tower!(du, u, idr, 4:(L.lmax_dr-1), tw, inv * k, 0.0)
        _tower_top!(du, u, idr, L.lmax_dr, tw, inv * k, drain, 0.0)
    end

    # ---- Dark-energy fluid ---------------------------------------------------
    # The CLASS fld equations (perturbations.c 9358-9390; verified against
    # Ma-Bertschinger + the rest-frame cs² relation, and against 1004.5509 eqs
    # 3.5-3.6) rewritten in the regular variables (δ, Q ≡ (1+w)θ). The (δ,θ)
    # form is singular at w = −1 through cs²k²δ/(1+w) — fatal for quintessence,
    # which *starts* frozen at exactly w = −1. In (δ,Q) the algebra is identical
    # for w ≠ −1 (a linear change of variables) and every term is regular at
    # w = −1: the lone w′θ = w′Q/(1+w) piece vanishes identically for a frozen
    # field (w pinned at −1 ⇒ w′ = 0), so it is set to zero there.
    if L.has_fld && fld !== nothing
        ifld = L.ifld
        if use_ppf
            # PPF: only Γ is evolved (γp = Γ′ computed in _metric); the second
            # slot is unused in this scheme.
            du[ifld] = inv * γp
            du[ifld+1] = 0.0
        else
            wp = _dwda(fld.de, a) * a * ℋ_            # dw/dη
            δf = u[ifld]
            Qf = u[ifld+1]                             # Q = (1+w)θ
            opw = 1 + wfld
            W = abs(opw) > 1e-10 ? wp * Qf / opw : 0.0 # w′θ, frozen ⇒ 0
            du[ifld] = inv * (-Qf + 3 * opw * φ̇ -
                              3 * ℋ_ * (cs2f - wfld) * δf -
                              9 * ℋ_^2 * (cs2f - wfld) * Qf / k^2 - 3 * ℋ_ * W / k^2)
            du[ifld+1] = inv * (-(1 - 3 * cs2f) * ℋ_ * Qf +
                                k^2 * cs2f * δf + opw * k^2 * ψ + W)
        end
    end

    # ---- Light axion ---------------------------------------------------------
    # Klein-Gordon for an observer who falls with the cold dark matter. After the average, a
    # pressureless fluid whose waves beat at √(m² + k²/a²) - m, the exact frequency of the field above m.
    if b.ax !== nothing
        iax = L.iax
        (; field, am, f, p) = b.ax
        y, q = u[iax], u[iax+1]
        if field
            du[iax] = inv * am * q
            du[iax+1] = inv * (-3ℋ_ * q - (k^2 / am + am) * y + p * _falling_expansion(u, k, K, a, ℋ_, H0, ψ, φ̇, b))
        else
            cs2 = _axion_speed²(k, am)
            du[iax] = inv * (-q + 3φ̇ - 3ℋ_ * cs2 * y - 9ℋ_^2 * cs2 * q / k^2)
            du[iax+1] = inv * (-(1 - 3cs2) * ℋ_ * q + k^2 * (cs2 * y + ψ))
        end
    end

    # ---- Horndeski scalar: second-order EOM for v_X -------------------------
    # Reduced from B&S 1404.3713 eqs. 3.20+3.21 by algebraic elimination of Φ̈
    # (combo = eq321 − (3α_B H/2)·eq320) with computer algebra. Checked there: the
    # v̈ coefficient is H²D_kin, the coupled high-k dispersion is c_s²k² of B&S
    # 3.13 exactly, and the energy constraint is conserved. Coordinate time
    # throughout; sits after the hierarchy blocks because the Ψ̇-derived
    # source needs the total-shear derivative, i.e. the ℓ = 2 du entries.
    if L.has_mg
        if mg === nothing
            du[L.img] = 0.0
            du[L.img+1] = 0.0
        else
            αB, αK, αM, M2, dlnH, hm, αT = mg
            H = ℋ_ / a
            Hsq = H^2
            Hd = dlnH * Hsq
            vX = u[L.img] / H0
            vdX = u[L.img+1]
            kk = (k / a)^2
            rm = hm * Hsq                              # (ρ̃+p̃)_m, absolute
            E2 = (ℋ_ / (a * H0))^2
            # Σρ_m over all matter, ρ/ρ_c0 units
            rr = ργ + ρν + ρb + ρc + ρdc + ρdr +
                 (L.nmν > 0 ? bg.rhoP_mν(x) - bg.P_mν(x) : 0.0) + (b.ax === nothing ? 0.0 : b.ax.ρ)
            rhom = 3 * H0^2 * rr / M2                  # ρ̃_m, absolute
            # p̃̇_m: background matter pressure is radiation only (baryons are
            # pressureless in the background, matching E(a)), p ∝ a⁻⁴, plus
            # the tilde leak: p̃̇ = ṗ/M*² − α_M H p̃
            ptd = -(4 + αM) * H * H0^2 * (ργ + ρν) / M2
            αBd = H * mgf.α_Bx(x)                      # coordinate-time α̇
            αKd = H * mgf.α_Kx(x)
            αMd = H * mgf.α_Mx(x)
            αTd = H * mgf.α_Tx(x)
            cT2 = 1 + αT                                # speed of gravitational waves, squared
            αMT = αM - αT

            # sources: Pπ = p̃_mπ_m (the GR-matched −3·pre·Σσ shear sum), its
            # coordinate-time derivative via the ℓ=2 hierarchy entries, the
            # total pressure perturbation, and the momentum flux. The γ/ν/b/c
            # sums (flat space); massive neutrinos add their own moments below.
            Σσv = (4 / 3) * (ργ * σ_γ + ρν * σ_ν)
            dΣσ_dx = (4 / 3) * (ργ * (du[L.iγ+2] / 2 - 4σ_γ) +
                                ρν * (du[L.iν+2] / 2 - 4σ_ν))
            dpm = 3 * H0^2 * ((ργ * δ_γ + ρν * δ_ν) / 3 + c_s2 * ρb * u[3]) / M2
            Θt = ρc * u[2] + ρb * u[4] + (4 / 3) * (ργ * θ_γ + ρν * θ_ν)
            if L.nmν > 0
                # massive ν: density-weighted shear/momentum add to the sums, the
                # pressure perturbation adds to δP, and the shear derivative adds
                # to dΣσ/dx. p̃̇_m already-per-species tilde term goes into ptd.
                δρmν, ρPθmν, ρPσmν = _massive_ν_moments(u, L, G, k, a, mν)
                δPmν, dρPσmν = _massive_ν_mg_moments(u, du, L, G, k, a, mν)
                Σσv += ρPσmν
                dΣσ_dx += dρPσmν
                dpm += 3 * H0^2 * δPmν / M2
                Θt += ρPθmν
                # background p̃̇_ν = 3H₀²H(dP_ν/dx − α_M P_ν)/M*². Both
                # pressure functions are cached because they depend only on a.
                Pν = bg.P_mν(x)
                dPν_dx = bg.dP_mν_dx(x)
                ptd += 3 * H0^2 * H * (dPν_dx - αM * Pν) / M2
            end
            if L.has_dcdm && dcdm !== nothing
                # decaying CDM (pressureless matter) + its dark radiation (w=1/3,
                # density-weighted moments F_ℓ = physical·ρ_dr a⁴/ρ_c0). Same sums:
                idc, idr = L.idc, L.idr
                Θt += ρdc * u[idc+1] + k * u[idr+1] / a^4
                Σσv += (2 / 3) * u[idr+2] / a^4
                dΣσ_dx += (2 / 3) * (du[idr+2] - 4 * u[idr+2]) / a^4
                dpm += 3 * H0^2 * (u[idr] / a^4) / 3 / M2      # δP_dr = δρ_dr/3
                # background p̃̇_dr: P_dr = ρ_dr/3 is NOT ∝ a⁻⁴ — the decay source
                # aΓρ_dcdm feeds ρ_dr, so use the true background derivative.
                Pdr = ρdr / 3
                dPdr_dx = (-4ρdr + a * dcdm.Γ / ℋ_ * ρdc) / 3
                ptd += 3 * H0^2 * H * (dPdr_dx - αM * Pdr) / M2
            end
            if b.ax !== nothing
                y, q = u[L.iax], u[L.iax+1]
                Pax, dPax, δPax = _axion_pressure(y, q, u[2], k, ℋ_, b.ax)
                Θt += _axion_moments(y, q, u[2], k, ℋ_, b.ax)[2]
                dpm += 3 * H0^2 * δPax / M2
                ptd += 3 * H0^2 * H * (dPax - αM * Pax) / M2
            end
            Pπ = -4.5 * H0^2 * a^2 * Σσv / (k^2 * M2)
            Pπd = -4.5 * H0^2 * a^2 * H / (k^2 * M2) *
                  ((2 - αM) * Σσv + dΣσ_dx)
            Vm = -3 * H0^2 * a * Θt / (k^2 * M2)

            cA = (3αB^2 + 2αK) * Hsq / 2               # = H² D_kin
            cB = H * (3αB^3 * cT2 * Hsq + 2αB * H * (6αBd + αK * cT2 * H) +
                      6αB^2 * ((3 + 2αM - αT) * Hsq + 2Hd) +
                      4 * (αKd * H + αK * ((3 + 2αM - αT) * Hsq + 2Hd))) / 4
            drift = 2 * (αMd - αTd) * H + (4αMT + 2αMT^2) * Hsq + 2Hd + (6αM - 4αT) * Hd + cT2 * rm
            cC0 = (4αKd * αMT * H^3 + 3αB^3 * αMT * cT2 * Hsq^2 +
                   6 * (αBd * H - 2Hd - rm) * rm +
                   (3αB^2 + 2αK) * Hsq * drift +
                   2αB * (6αBd * αMT * H^3 + αK * αMT * cT2 * Hsq^2 +
                          3 * (-αM * Hsq * rhom + H * ptd + αM * Hsq * rm +
                               Hd * rm))) / 4
            cCkk = αBd * H + 2αMT * Hsq - 2Hd + αB * (cT2 * Hsq + Hd) - rm
            cPp = H * (3αB^3 * cT2 * Hsq + 2αB * H * (6αBd + αK * cT2 * H) +
                       6αB^2 * ((2 + αMT) * Hsq + 2Hd) +
                       4 * (αKd * H + αK * ((2 + αMT) * Hsq + 2Hd))) / 4
            cPh0 = cT2 * cPp + cA * αTd
            cPhkk = -(αB * cT2 + 2αMT) * H
            cdp = 3αB * H / 2
            cVm = (-6αBd * H - (3αB^2 + 2αK) * cT2 * Hsq + 12Hd - 6αB * Hd +
                   6rm) / 4

            v̈X = -(cB * vdX + (cC0 + cCkk * kk) * vX +
                   (cPh0 + cPhkk * kk) * φ + cPp * Pπ + cA * Pπd +
                   cdp * dpm + cVm * Vm) / cA
            du[L.img] = H0 * vdX / H
            du[L.img+1] = v̈X / H
        end
    end

    nothing
end

# --- Jacobian ----------------------------------------------------------------
#
# The hierarchy is linear in the perturbations: du = A(x)·u. So the columns of the
# Jacobian are right-hand sides evaluated on unit vectors, exact to roundoff, and
# columns that share no row can be read off a single evaluation. Only the sparsity
# pattern has to be stated, and stating too much is harmless: each tower couples
# ℓ to ℓ±1, scattering couples a few low photon moments, and the metric couples the
# moments that gravitate (ℓ ≤ 2) to the equations gravity enters (ℓ ≤ 1).

function _hierarchy_pattern(L::Layout)
    rows, cols = Int[], Int[]
    block(rs, cs) = for r in rs, c in cs
        push!(rows, r); push!(cols, c)
    end
    towers = _towers(L)
    for (i0, lmin, lmax) in towers, ℓ in lmin:lmax
        block((i0 + ℓ,), i0 .+ (max(ℓ - 1, lmin):min(ℓ + 1, lmax)))
    end
    scat = [4, L.iγ, L.iγ + 1, L.iγ + 2, L.iE + 2]
    block(scat, scat)

    gravitating = collect(1:5)          # columns the metric reads
    responding = collect(1:5)           # rows the metric drives
    filter!(t -> t[2] == 0, towers)     # polarization does not gravitate
    for (i0, _, _) in towers
        append!(gravitating, i0:(i0+2))
        append!(responding, i0:(i0+1))
    end
    if L.has_dcdm
        append!(gravitating, (L.idc, L.idc + 1))
        append!(responding, (L.idc, L.idc + 1, L.idr + 2))
    end
    if L.has_fld
        append!(gravitating, (L.ifld, L.ifld + 1))
        append!(responding, (L.ifld, L.ifld + 1))
    end
    if L.has_axion
        append!(gravitating, (L.iax, L.iax + 1))
        append!(responding, (L.iax, L.iax + 1))
    end
    if L.has_mg
        append!(gravitating, (L.img, L.img + 1))
        append!(responding, (L.img, L.img + 1))
        # the scalar's source contains the time derivative of the shear, hence
        # everything the ℓ = 2 equations read
        for (i0, _, _) in towers
            block((L.img + 1,), i0:(i0+3))
        end
        block((L.img + 1,), (L.iE + 2,))         # drives ℓ = 2 of the photons
    end
    block(responding, gravitating)
    sparse(vcat(rows, 1:L.n), vcat(cols, 1:L.n), 1.0, L.n, L.n)
end

"Greedy grouping of columns that have no row in common."
function _column_groups(J::SparseMatrixCSC)
    n = size(J, 2)
    rv = rowvals(J)
    order = sort(1:n; by=j -> -length(nzrange(J, j)))
    groups = Vector{Int}[]
    used = BitVector[]
    for j in order
        rs = view(rv, nzrange(J, j))
        g = findfirst(b -> !any(r -> b[r], rs), used)
        if g === nothing
            push!(groups, Int[]); push!(used, falses(n))
            g = length(groups)
        end
        push!(groups[g], j)
        used[g][rs] .= true
    end
    groups
end

const _JACOBIAN_PLANS = Dict{Any,Tuple{SparseMatrixCSC{Float64,Int},Vector{Vector{Int}}}}()
const _JACOBIAN_LOCK = ReentrantLock()

"In-place exact Jacobian of the linear system `rhs!` for the hierarchy laid out as `L`."
function _hierarchy_jacobian(L, rhs!::F=_rhs!) where {F}
    J0, groups = lock(_JACOBIAN_LOCK) do
        get!(_JACOBIAN_PLANS, L) do
            J = _hierarchy_pattern(L)
            (J, _column_groups(J))
        end
    end
    v = zeros(L.n)
    function jac!(J, _, p, x)
        dv = zeros(eltype(J), L.n)
        rv = rowvals(J0)
        fill!(J, 0.0)
        for g in groups
            fill!(v, 0.0)
            for j in g
                v[j] = 1.0
            end
            rhs!(dv, v, p, x)
            for j in g, i in nzrange(J0, j)
                J[rv[i], j] = dv[rv[i]]
            end
        end
        nothing
    end
end

# --- Initial conditions -----------------------------------------------------

"""
    _isocurvature_ic!(u, c, bg, k, L, x0, mν, mode)

Fill the state vector `u` with one of the four regular isocurvature modes, each
normalised to a unit initial entropy perturbation:

  - `:cdi` — CDM density isocurvature (S_c = δ_c − ¾δ_γ = 1),
  - `:bi`  — baryon density isocurvature,
  - `:nid` — neutrino density isocurvature,
  - `:niv` — neutrino velocity isocurvature.

The amplitudes are the Bucher–Moodley–Turok (astro-ph/9904231) leading-order
super-horizon solutions, valid at leading order in kη and ωη with ω ≡ a ρ_m/√ρ_r
(so ω = H₀ Ω_m/√Ω_r, the parameter that governs a(η) through the
radiation-to-matter transition). They are written first in the synchronous gauge
— exactly as in CLASS `perturbations.c` — and then rotated to the conformal
Newtonian gauge that Cosmic integrates in, via the shift α = (h'+6η')/2k², whose
value follows from the two Einstein constraints:

    α = [η_syn + (3/2)(ℋ²/k²s₂²)(δ_tot + 3ℋ θ_tot/k²)] / ℋ

with δ_tot, θ_tot the total (radiation+matter) density and velocity. Each species
then transforms as δ → δ − (1+w)·3ℋα and θ → θ + k²α; the shear and the ℓ=3
neutrino moment are gauge invariant. The massive-neutrino tower is reshaped from
the massless answer by the caller, identically to the adiabatic case.
"""
function _isocurvature_ic!(u, c::Cosmology, bg::BackgroundCache, k, L::Layout, x0,
    mν, mode::Symbol)
    (any(s -> s isa DecayingCDM, c.species) || any(_is_warm, mν)) && throw(ArgumentError(
        "isocurvature initial conditions are derived for stable cold dark matter only"))
    η = bg.η(x0)
    a = exp(x0)
    ℋ = bg.ℋ(x0)
    K = spatial_curvature_K(c)
    s2sq = 1 - 3K / k^2
    s2 = _curvature_streaming(K, k, 2)

    _ρ(S) = (sp = get_species(c, S); sp === nothing ? 0.0 : ρ_over_ρc0(sp, a))
    ργ = _ρ(Photons)
    ρν = _ρ(MasslessNeutrinos) + sum(ρ_over_ρc0(m, a) for m in mν; init=0.0)
    ρr = ργ + ρν
    ρb = _ρ(Baryons)
    ρcdm = _ρ(ColdDarkMatter)
    ρm = ρb + ρcdm
    H0 = Constants.H0_in_invMpc(c.h)

    fnu = ρν / ρr
    fg = ργ / ρr
    fb = ρm > 0 ? ρb / ρm : 0.0
    fcdm = ρm > 0 ? ρcdm / ρm : 0.0
    rmr = ρm / ρr                       # ρ_m/ρ_r at the start time
    om = a * H0 * ρm / sqrt(ρr)         # ω parameter (1/Mpc)

    kt2 = (k * η)^2
    kt3 = (k * η)^3
    ot = om * η

    δcdm = δb = δg = δur = θg = θb = θur = shear_ur = eta = 0.0
    l3_ur = 0.0
    if mode === :cdi || mode === :bi
        f = mode === :cdi ? fcdm : fb
        δg = f * om * η * (-2 / 3 + ot / 4)
        θg = -f * om * kt2 / 12
        δur = δg
        θur = θg
        θb = θg
        shear_ur = -f * kt2 * η * om / 6 / (2fnu + 15)
        eta = -f * om * η * (1 / 6 - ot / 16)
        if mode === :cdi
            δcdm = 1.0 + 0.75 * δg
            δb = 0.75 * δg
        else
            δb = 1.0 + 0.75 * δg
            δcdm = 0.75 * δg
        end
    elseif mode === :nid
        δg = (fnu / fg) * (-1 + kt2 / 6)
        θg = -(fnu / fg) * k^2 * η * (0.25 - (fb / fg) * (3 / 16) * ot)
        δb = (fnu / fg) / 8 * kt2
        θb = θg
        δcdm = -(fnu * fb / fg / 80) * kt2 * ot
        δur = 1 - kt2 / 6
        θur = k^2 * η / 4
        shear_ur = kt2 / (4fnu + 15) / 2
        eta = -(fnu / (4fnu + 15) / 6) * kt2
    elseif mode === :niv
        δg = k * η * (fnu / fg) * (1 - (3 / 16) * fb * (2 + fg) / fg * ot)
        θg = (fnu / fg) * 0.75 * k *
             (-1 + 0.75 * (fb / fg) * ot + (3 / 16) * ot^2 * fb / fg^2 * (fg - 3fb) + kt2 / 6)
        δb = 0.75 * δg
        θb = θg
        δcdm = -(9 / 64) * fnu * fb / fg * k * η * ot
        δur = -k * η * (1 + (3 / 16) * fb * fnu / fg * ot)
        θur = 0.75 * k * (1 - (1 / 6) * kt2 * (4fnu + 9) / (4fnu + 5))
        # σ' = 4θ/15 + 4η'/5 = k/(4f_ν+5); CLASS 3.3.4 has 1/(4f_ν+15) here
        shear_ur = k * η / (4fnu + 5) * (1 + 3 * ot * fnu / (4fnu + 15))
        eta = fnu * k * η *
              (-1 / (4fnu + 5) + (-(3 / 64) * fb / fg + (15 / 4) / (4fnu + 15) / (4fnu + 5)) * ot)
    else
        error("unknown isocurvature mode: $mode (expected :cdi, :bi, :nid, or :niv)")
    end

    # synchronous -> conformal Newtonian gauge
    delta_tot = (fg * δg + fnu * δur + rmr * (fb * δb + fcdm * δcdm)) / (1 + rmr)
    velocity_tot = ((4 / 3) * (fg * θg + fnu * θur) + rmr * fb * θb) / (1 + rmr)
    α = (eta + 1.5 * ℋ^2 / k^2 / s2sq * (delta_tot + 3 * ℋ / k^2 * velocity_tot)) / ℋ
    φ = eta - ℋ * α

    δg -= 4ℋ * α
    θg += k^2 * α
    δb -= 3ℋ * α
    θb += k^2 * α
    δcdm -= 3ℋ * α
    θcdm = k^2 * α
    δur -= 4ℋ * α
    θur += k^2 * α

    u[1] = δcdm
    u[2] = θcdm
    u[3] = δb
    u[4] = θb
    u[5] = φ
    u[L.iγ] = δg
    u[L.iγ+1] = (4 / (3k)) * θg
    u[L.iν] = δur
    u[L.iν+1] = (4 / (3k)) * θur
    u[L.iν+2] = 2 * s2 * shear_ur
    L.lmax_ν >= 3 && (u[L.iν+3] = l3_ur)
    return u
end

"""
    initial_conditions(c, bg, k, L, x0; ic = :adiabatic)

Adiabatic growing mode, deep in radiation domination and far outside the horizon,
normalised to a primordial curvature perturbation ℛ = 1. Since the system is
linear, the primordial spectrum is applied afterwards rather than here.

Derived in `docs/src/perturbation_equations.md`. With f_ν = ρ_ν/(ρ_γ+ρ_ν):

    ψ = 1/(3/2 + 2f_ν/5),  φ = (1 + 2f_ν/5) ψ
    δ_γ = δ_ν = -2ψ,       δ_c = δ_b = -(3/2)ψ
    θ (all species) = (1/2) k² η ψ
    σ_ν = (1/15) k² η² ψ
"""
function initial_conditions(c::Cosmology, bg::BackgroundCache, k, L::Layout, x0,
    G, mν; ic::Symbol=:adiabatic, fld_ppf::Bool=false, mg::Union{Nothing,HorndeskiFunctions}=nothing)
    η = bg.η(x0)
    a = exp(x0)

    Ωγ = Ω_γ(c)
    # At the start every neutrino is ultra-relativistic, massive ones included, so
    # they all count toward the radiation fraction that sets f_ν.
    Ων = _Ω_or_zero(c, MasslessNeutrinos) +
         sum(m.Ω_rel for m in mν; init=0.0)
    f_ν = Ων / (Ωγ + Ων)

    # every parameter the right-hand side depends on decides the number type
    mg_probe = mg === nothing ? 1.0 :
               one(mg.α_B(x0) * mg.α_K(x0) * mg.α_M(x0) * mg.M_star2(x0))
    u = zeros(typeof(bg.κ̇(x0) * bg.ℋ(x0) * k * f_ν * mg_probe), L.n)
    K = spatial_curvature_K(c)
    if ic !== :adiabatic
        _isocurvature_ic!(u, c, bg, k, L, x0, mν, ic)
    elseif iszero(K)
        ψ = 1 / (1.5 + 0.4 * f_ν)
        φ = (1 + 0.4 * f_ν) * ψ
        θ = 0.5 * k^2 * η * ψ
        δ_ν = -2ψ
        σ_ν = (1 / 15) * k^2 * η^2 * ψ

        u[1] = -1.5ψ; u[2] = θ
        u[3] = -1.5ψ; u[4] = θ
        u[5] = φ
        u[L.iγ] = -2ψ
        u[L.iγ+1] = (4 / (3k)) * θ
        u[L.iν] = δ_ν
        u[L.iν+1] = (4 / (3k)) * θ
        u[L.iν+2] = 2 * σ_ν
    else
        # regular adiabatic mode with curvature in the radiation era, from a series in η of the equations of this file,
        # normalised to ℛ = 1; the shear does not feel K to leading order
        s2, s3 = _curvature_streaming(K, k, 2), _curvature_streaming(K, k, 3)
        f, k2, η2 = f_ν, k^2, η^2
        n1 = 15 + 4f
        n2 = 63 * (25 + 2f) * n1
        φ = (10 + 4f) / n1 + η2 * (12 * (525 + 235f + 14f^2) * K - (525 + 580f + 56f^2) * k2) / n2
        δγ = -20 / n1 + η2 * (48 * (525 + 235f + 14f^2) * K - 2 * (3675 + 1370f + 112f^2) * k2) / n2
        θm = 5k2 * η / n1
        θγ = θm + 1.5k2 * η * η2 * (80 * (35 + f) * K - 75 * (7 + 2f) * k2) / n2
        θν = θm + 0.5k2 * η * η2 * (12 * (875 + 34f) * K - (2275 + 506f) * k2) / n2
        σν = 2k2 * η2 / 3n1 + k2 * η2^2 * (6 * (265 + 14f) * K - (295 + 56f) * k2) / 3n2
        u[1] = 0.75δγ; u[2] = θm
        u[3] = 0.75δγ; u[4] = θγ
        u[5] = φ
        u[L.iγ] = δγ
        u[L.iγ+1] = 4θγ / 3k
        u[L.iν] = δγ
        u[L.iν+1] = 4θν / 3k
        u[L.iν+2] = 2s2 * σν
        L.lmax_ν >= 3 && (u[L.iν+3] = 4 * s2 * s3 * (k * η)^3 / 21n1)
    end

    δ_ν = u[L.iν]
    θ_ν = 3k * u[L.iν+1] / 4
    σ_ν = u[L.iν+2] / (2 * _curvature_streaming(K, k, 2))

    # Massive neutrinos start relativistic and adiabatic, so their distribution
    # perturbation is the massless answer reshaped by the Fermi-Dirac weight:
    #   Ψ_ℓ = -(coefficient) · dln f₀/dln q
    for (s, m) in enumerate(mν)
        Gs = _nu_grid(G, s)
        am = m.y1 * a
        for iq in 1:L.nq
            q = Gs.q[iq]
            ε = sqrt(q^2 + am^2)
            dlnf0 = Gs.dlnf0[iq]
            u[_imν(L, s, iq, 0)] = -0.25 * δ_ν * dlnf0
            u[_imν(L, s, iq, 1)] = -(ε / (3 * q * k)) * θ_ν * dlnf0
            u[_imν(L, s, iq, 2)] = -0.5 *
                _curvature_streaming(K, k, 2) * σ_ν * dlnf0
            if L.lmax_m >= 3
                u[_imν(L, s, iq, 3)] = -0.25 * u[L.iν+3] * dlnf0
            end
        end
    end

    # Decaying DM starts as ordinary cold matter (Γ/ℋ ≪ 1 this early, for any Γ
    # expressed in km/s/Mpc), so it tracks the cdm slots; its dark radiation
    # tracks the massless neutrinos, rescaled to the density-weighted moments by
    # f_dr = ρ_dr a⁴ — a minuscule number this early, and the sourced attractor
    # takes over immediately regardless.
    if L.has_dcdm
        dc = _dcdm_params(c)
        f = exp(dc.lnρr(x0)) * a^4
        u[L.idc] = u[1]
        u[L.idc+1] = u[2]
        u[L.idr] = u[L.iν] * f
        u[L.idr+1] = u[L.iν+1] * f
        u[L.idr+2] = u[L.iν+2] * f / _curvature_streaming(K, k, 2)
    end

    if L.has_fld && !fld_ppf
        # adiabatic relation δ_i/(1+w_i) common to all species; DE is utterly
        # subdominant this early, so the attractor erases any O((kη)²) detail.
        # Velocity slot carries Q = (1+w)θ. (PPF instead starts Γ = 0, i.e. the
        # slots stay at their zero default — same as CLASS.)
        de = _fld_species(c)
        wi = w(de, a)
        u[L.ifld] = (1 + wi) * 3 / 4 * u[L.iγ]           # no entropy of its own, whatever the CDM has
        u[L.ifld+1] = (1 + wi) * u[2]
    end

    if L.has_axion
        ax = _axion_background(get_species(c, LightAxion), a)
        # the field runs on the same clock as the rest, so its own two variables start at zero
        ax.field || ((u[L.iax], u[L.iax+1]) = (3 / 4 * u[L.iγ], u[2]))
    end

    u
end

# --- Driver -----------------------------------------------------------------

function _check_hierarchy(ic, lmax_γ, lmax_ν)
    ic in (:adiabatic, :cdi, :bi, :nid, :niv) ||
        throw(ArgumentError("unknown initial condition $ic: use :adiabatic, :cdi, :bi, :nid or :niv"))
    min(lmax_γ, lmax_ν) >= 4 || throw(ArgumentError("lmax_γ and lmax_ν must be at least 4"))
end

"""
    solve_perturbations(c, bg, k; lmax_γ = 25, lmax_ν = 50)

Integrate the Boltzmann hierarchy for one mode `k` (1/Mpc).

A truncated hierarchy reflects power off its top, back into the low multipoles that source
the metric: with ℓ_max_γ = 12, a common textbook choice, that is a 2% error in P(k) at
k = 1/Mpc. Here the upper part of each hierarchy absorbs what reaches it, and the solution
does not depend on ℓ_max to 1e-6. P(k) agrees with CAMB to 0.003% for 0.001 < k < 5.

The start time is chosen per mode so that the mode is comfortably outside the
horizon (kη ≈ 1e-2) and deep in radiation domination -- both are what make the
adiabatic initial conditions valid. A fixed early start for every k would waste
effort on large scales and be outright wrong for small ones.

Before recombination the system is stiff: κ̇ exceeds k and ℋ by orders of
magnitude, which is exactly what "tight coupling" means. Boltzmann codes usually
swap in an analytic tight-coupling expansion at that point for speed; we instead
pay for an implicit solver, which is slower but has no extra approximation to
get wrong.

Pass `mg = stable_basis_solve(c, spec)` to evolve linear Horndeski gravity
alongside the matter hierarchy: the scalar's velocity potential
v_X gets its own second-order equation of motion (Bellini & Sawicki
1404.3713, reduced), and the modified Einstein constraints feed the altered
metric potentials φ, ψ back into every species. Omit it (the default) and
the GR code path is untouched, bit for bit. Massive neutrinos and decaying CDM are supported: their density, pressure,
momentum and (time-derivative of) anisotropic-stress moments — plus, for decaying
CDM, the dark radiation's decay-sourced background pressure derivative — enter the
scalar EOM. The B&S 3.17 Hamiltonian constraint, which the system does not evolve,
stays satisfied along the solution to the *same* level as the massless GR limit
under the same model (≈1e-5 relative for a physically-motivated spec; the residual
is set by the model's activation transient, not by the massive-ν or dcdm sources).
The MG branch is flat space only and still errors on a dark-energy fluid.
"""
function solve_perturbations(c::Cosmology, bg::BackgroundCache, k::Real;
    lmax_γ=25, lmax_ν=50, lmax_m=28, nq=nothing,
    a_end=1.0, reltol=1e-8, abstol=1e-10, ic::Symbol=:adiabatic, cs2_de=1.0,
    de_scheme::Symbol=:auto, mg::Union{Nothing,HorndeskiFunctions}=nothing,
    stiff_ratio=10.0, a_start=1e-8, saveat=nothing)

    _check_range("k", k, 0, Inf; open=true, hint="in 1/Mpc")
    _check_hierarchy(ic, lmax_γ, lmax_ν)
    _check_cache(c, bg)
    K = spatial_curvature_K(c)
    if _value(K) > 0 && !(_value(k)^2 > 3 * _value(K))
        throw(ArgumentError("scalar perturbation in closed space requires k² > 3K (got k = $k, √(3K) = $(sqrt(3 * _value(K))))"))
    end
    if mg !== nothing
        K == 0 || throw(ArgumentError(
            "Horndeski perturbations are implemented for flat space only"))
    end
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    nmν = length(mν)
    # Each species carries its own phase-space distribution. Sharing the first
    # species' grid silently changes every later hierarchy when ξ or f₀ differs.
    nq === nothing && (nq = _momentum_nodes(c, mν, k))
    G = _massive_ν_grids(mν, nq)
    dcdm = _dcdm_params(c)
    de = _fld_species(c)
    # With a Horndeski scalar attached, a background dark-energy fluid (e.g. a
    # w0wa expansion history) sets H(a) only -- its perturbations are replaced by
    # the scalar's, so the fluid/PPF sector is switched off here (the designer
    # approach: fixed background, modified perturbations).
    fld = if de === nothing || mg !== nothing
        nothing
    else
        de_scheme in (:auto, :ppf, :fluid) || throw(ArgumentError(
            "de_scheme must be :auto, :ppf, or :fluid, got :$de_scheme"))
        ppf = if de_scheme === :ppf
            true
        elseif de_scheme === :fluid
            false
        else
            # :auto — the exact (δ,Q) fluid unless w(a) crosses −1 somewhere,
            # where the single-fluid description itself breaks down and the
            # PPF construction takes over (CLASS behaviour).
            _crosses_w_minus1(de)
        end
        (; de, cs2=float(cs2_de), ppf)
    end
    axion = get_species(c, LightAxion)
    axion !== nothing && bg.drag !== nothing && throw(ArgumentError("a light axion together with dark matter that scatters is not supported"))
    # the scalar of gravity swings with the pressure of the axion, and the average over the swings does not know that
    axion !== nothing && mg !== nothing && mg.x_on < axion.x_fluid < log(a_end) && throw(ArgumentError(
        "this axion swings fast while gravity is modified already (a = $(round(exp(axion.x_fluid); sigdigits=2))): only axions that do so before, or not until today, are supported"))
    L = Layout(lmax_γ, lmax_ν; lmax_m, nq, nmν, has_dcdm=dcdm !== nothing,
        has_fld=fld !== nothing, has_mg=mg !== nothing, has_axion=axion !== nothing)
    k = float(k)

    # The initial conditions demand *both* that the mode is outside the horizon
    # (kη ≪ 1) and that we are deep in radiation domination -- the adiabatic
    # growing mode is derived under both assumptions. So take whichever condition
    # bites first.
    #
    # Keying on the horizon alone is wrong for small k: a mode with k = 1e-4 does
    # not reach kη = 1e-2 until a ≈ 2e-4, which is already past equality, and RD
    # initial conditions imposed there are simply false.
    #
    # "Deep in radiation domination" is quantitative: the initial conditions drop the
    # matter correction, of relative size a/a_eq, and nothing later repairs it. At
    # a = 1e-5 that is 3%, at the default `a_start` 3e-5.
    x_horizon = log(1e-10)
    for x in range(log(1e-10), log(a_start); length=400)
        k * bg.η(x) > 1e-2 && break
        x_horizon = x
    end
    x0 = min(x_horizon, log(a_start))
    # a light axion is still at rest then, or the start is so early that it does not matter
    axion === nothing || (x0 = min(x0, _axion_epoch(_value(axion.m) * 1.602176634e-19 / (Constants.ħ_SI * Constants.c_SI) * Constants.Mpc_SI, 0.03,
        a -> _value(H_Mpc(c, a))^2)))
    x0 = max(x0, log(1e-10))

    u0 = initial_conditions(c, bg, k, L, x0, G, mν; ic,
        fld_ppf=fld !== nothing && fld.ppf, mg)
    tw = _tower_coefficients(K, k, max(lmax_γ, lmax_ν, lmax_m, L.lmax_dr))
    te = _tower_coefficients(K, k, lmax_γ, 0, 2)
    averaged = Ref(axion !== nothing && x0 >= axion.x_fluid)
    par = (bg, k, K, L, G, mν, dcdm, fld, mg, tw, te, averaged)
    prob = ODEProblem(ODEFunction(_rhs!; jac=_hierarchy_jacobian(L)), u0,
        (x0, log(a_end)), par)
    cb = nothing
    stops = Float64[]
    if axion !== nothing && x0 < axion.x_fluid < log(a_end)
        stops = [axion.x_fluid]
        H0c = Constants.H0_in_invMpc(c.h)
        function average!(integ)
            # the moment moves with the parameters: for derivatives the state goes there and back
            δx = axion.shift
            shift!(sign) = δx isa AbstractFloat || (du = similar(integ.u); _rhs!(du, integ.u, par, integ.t); integ.u .+= (sign * δx) .* du)
            shift!(1)
            b = _metric_background(bg, dcdm, fld, mg, integ.t + δx, averaged)
            m = _metric(integ.u, L, k, K, H0c, G, mν, b)
            E = _falling_expansion(integ.u, k, K, b.a, b.ℋ_, H0c, m[2], m[3], b)
            integ.u[L.iax], integ.u[L.iax+1] = _axion_average(integ.u[L.iax], integ.u[L.iax+1], integ.u[2], k, b.ℋ_, E, b.ax)
            averaged[] = true
            shift!(-1)
        end
        cb = DiscreteCallback((u, t, integ) -> t == axion.x_fluid, average!; save_positions=(true, true))
    end
    if mg !== nothing && mg.x_on > x0
        push!(stops, mg.x_on)
        # Adiabatic activation: before x_on the scalar is frozen at zero; the
        # physical adiabatic mode is the shared time shift, on which every
        # velocity potential is equal and its rate is pure time dilation:
        #     v_X = v_m = −a θ_c/k²,       v̇_X = −ψ
        # (the second follows from the CDM Euler equation: v̇_c = −ψ exactly).
        # Sub-horizon modes relax to the attractor dynamically either way;
        # without this the modes still super-horizon at x_on keep an
        # O(unity-of-the-effect) scalar isocurvature transient that shows up
        # in the low-k P(k) and ℓ ≲ 100 ISW ratios against hi_class.
        H0c = Constants.H0_in_invMpc(c.h)
        fired = Ref(false)
        cond = (u, t, integ) -> !fired[] && t >= mg.x_on
        function activate!(integ)
            fired[] = true
            a = exp(integ.t)
            u = integ.u
            # GR potential at the switch, from every species' anisotropic stress
            ψ = _metric(u, L, k, K, H0c, G, mν,
                _metric_background(bg, dcdm, nothing, nothing, integ.t, averaged))[2]
            u[L.img] = -H0c * a * u[2] / k^2
            u[L.img+1] = -ψ
        end
        cb = CallbackSet(cb, DiscreteCallback(cond, activate!; save_positions=(false, false)))
    end
    # Two integrators for one and the same system. While Thomson scattering is
    # faster than everything else the problem is stiff and needs the implicit one.
    # Once κ̇ is within `stiff_ratio` of k and ℋ the system is only oscillatory, and
    # a high-order explicit method is much cheaper at the same tolerance. No equation
    # changes at the switch, so the ratio affects the cost and not the answer.
    # (The braided Horndeski scalar has its own fast scale: stay implicit there.)
    stiff(integ) = bg.κ̇(integ.t) > stiff_ratio * max(k, bg.ℋ(integ.t))
    implicit = KenCarp4(linsolve=ChainSolver(L))
    alg = mg === nothing ?
          CompositeAlgorithm((implicit, DP8()), integ -> stiff(integ) ? 1 : 2) :
          implicit
    # The full dense history of one mode is ~100 MB. With a mode per thread, writing it
    # out costs more than the arithmetic, so callers that know where they will look say so.
    keep = saveat === nothing ? (;) : (; saveat, dense=false, save_everystep=false)
    internalnorm = _mode_norm(bg, k, K, mg === nothing ? stiff_ratio : 0.0)
    sol = cb === nothing ? solve(prob, alg; reltol, abstol, maxiters=10^7, internalnorm, keep...) :
          solve(prob, alg; reltol, abstol, maxiters=10^7, internalnorm, callback=cb,
        tstops=stops, keep...)
    _finished(sol, "perturbations at k = $k")

    PerturbationSolution(c, bg.rec, k, sol, lmax_γ, lmax_ν, lmax_m, nq, nmν, mg, bg, fld)
end

"""
Error norm for the hierarchy at wavenumber `k`, see [`_step_norm`](@ref). The implicit method is
in use while κ̇ > `stiff_ratio` max(k, ℋ).
"""
function _mode_norm(bg, k, K, stiff_ratio)
    grid = range(-14.0, 0.0; length=600)
    i = findlast(x -> bg.κ̇(x) > stiff_ratio * max(k, bg.ℋ(x)), grid)
    until = i === nothing ? -Inf : grid[i] + 0.1
    xs = (-14.0, -7.0, -5.0, -1.0, 0.0)
    drag = bg.drag === nothing ? () : map(x -> 1 + bg.drag.rate(x) / bg.ℋ(x), xs)
    _step_norm(k, 1 + K / k^2, bg.ℋ.(xs)..., bg.κ̇.(xs)..., bg.Ω.b, bg.Ω.c, bg.Ω.γ, drag...; until)
end

"Convenience: build the background cache and solve in one call."
function solve_perturbations(c::Cosmology, rec::RecombinationSolution, k::Real; kws...)
    solve_perturbations(c, BackgroundCache(c, rec), k; kws...)
end

"""
Run `f()` with single-threaded BLAS and restore the setting. The mode loops already use
every thread, one per mode, and their matrices are a few hundred rows: letting BLAS start
its own threads inside them only makes the two compete.
"""
function _with_serial_blas(f)
    n = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        f()
    finally
        BLAS.set_num_threads(n)
    end
end

# --- Accessors --------------------------------------------------------------

"The state at scale factor `a`. Outside the solved interval the interpolant would continue as a polynomial."
_state(p, a) = (_check_solved(p, log(_value(a)), log(_value(a))); p.sol(log(a)))
function _check_solved(p, x_lo, x_hi)
    lo, hi = _value(first(p.sol.t)), _value(last(p.sol.t))
    x_lo >= lo - 1e-9 && x_hi <= hi + 1e-9 || throw(ArgumentError(
        "the mode was solved from a = $(exp(lo)) to $(exp(hi)), and a = $(exp(x_lo < lo - 1e-9 ? x_lo : x_hi)) is asked for"))
end

δ_cdm(p::PerturbationSolution, a) = _state(p, a)[1]
θ_cdm(p::PerturbationSolution, a) = _state(p, a)[2]
δ_baryon(p::PerturbationSolution, a) = _state(p, a)[3]
θ_baryon(p::PerturbationSolution, a) = _state(p, a)[4]
δ_photon(p::PerturbationSolution, a) = _state(p, a)[_layout(p).iγ]
δ_neutrino(p::PerturbationSolution, a) = _state(p, a)[_layout(p).iν]

"""
    Φ(p, a)

Spatial curvature perturbation. Constant outside the horizon in both radiation
and matter domination, and famously drops by a factor 9/10 across the transition
between them.
"""
Φ(p::PerturbationSolution, a) = _state(p, a)[5]

"""
    Ψ(p, a)

Newtonian potential. Equal to Φ up to the anisotropic stress, which is carried by
free-streaming neutrinos and, after decoupling, photons.
"""
Ψ(p::PerturbationSolution, a) = _metric_evaluator(p)(_state(p, a), log(a))[2]

"Photon temperature multipole Θ_ℓ = F_γℓ/4."
function Θ(p::PerturbationSolution, ℓ::Int, a)
    0 <= ℓ <= p.lmax_γ || throw(ArgumentError("the photon hierarchy of this mode has ℓ = 0 to $(p.lmax_γ), not $ℓ"))
    _state(p, a)[_layout(p).iγ+ℓ] / 4
end

"""
    δ_matter(p, a)

Total matter density contrast in the **conformal Newtonian gauge**, ρ-weighted over
CDM, baryons and any decaying or warm dark matter. Baryons are ~16% of the matter and do not trace CDM inside the
sound horizon, so this is not δ_cdm.

For the matter power spectrum you almost certainly want
[`δ_matter_comoving`](@ref) instead -- see the warning there.
"""
function δ_matter(p::PerturbationSolution, a)
    c = p.cosmo
    u = _state(p, a)
    ρδ, ρ = _cold_matter(p, u, a)
    ρδ / ρ
end

"(δρ, ρ, ρ+P, (ρ+P)θ) summed over the massive species that satisfy `which`, units of ρ_c0."
function _massive_matter(p::PerturbationSolution, u, a, which)
    L = _layout(p)
    δρ = ρ = ρP = ρPθ = 0.0
    for (s, m) in enumerate(get_all_species(p.cosmo, MassiveNeutrinos))
        which(m) || continue
        d, t, _ = _massive_species_moments(u, L, MassiveNuGrid(L.nq; dist=m.dist), p.k, a, m, s)
        ρs = ρ_over_ρc0(m, a)
        δρ += d
        ρPθ += t
        ρ += ρs
        ρP += ρs + P_over_ρc0(m, a)
    end
    (δρ, ρ, ρP, ρPθ)
end

"""
(Σρδ, Σρ, Σ(ρ+P)θ, -Σρ′/ℋ, Σ(ρ+P)) in the Newtonian gauge over the dark matter and baryons: CDM, baryons
and, when present, decaying CDM and warm dark matter -- everything but the neutrinos.
Units of ρ_c0. The fourth, 3(ρ+P) and what decays, shifts δρ between gauges.
"""
function _cold_matter(p::PerturbationSolution, u, a)
    c = p.cosmo
    ρb, ρc = Ω_b(c) / a^3, Ω_c(c) / a^3
    ρδ, ρ, ρθ = ρc * u[1] + ρb * u[3], ρc + ρb, ρc * u[2] + ρb * u[4]
    loss = 3ρ
    P_field = 0.0                     # of a light axion that does not swing yet
    dcdm = _dcdm_params(c)
    if dcdm !== nothing
        ρd, idc = exp(dcdm.lnρd(log(a))), _layout(p).idc
        ρδ += ρd * u[idc]
        ρθ += ρd * u[idc+1]
        ρ += ρd
        loss += (3 + a * dcdm.Γ / ℋ(c, a)) * ρd
    end
    axion = get_species(c, LightAxion)
    if axion !== nothing && _is_matter(axion)
        ax = _axion_background(axion, a)
        δρ, ρPθ = _axion_moments(u[_layout(p).iax], u[_layout(p).iax+1], u[2], p.k, ℋ(c, a), ax)
        ρP = ax.field ? 2 * ax.B * ax.p^2 : ax.ρ
        ρδ, ρ, ρθ, loss, P_field = ρδ + δρ, ρ + ax.ρ, ρθ + ρPθ, loss + 3ρP, ρP - ax.ρ
    end
    δρw, ρw, ρPw, ρPθw = _massive_matter(p, u, a, _is_warm)
    (ρδ + δρw, ρ + ρw, ρθ + ρPθw, loss + 3ρPw, ρ + P_field + ρPw)
end

"""
    δ_matter_comoving(p, a)

Total matter density contrast in the **comoving (synchronous) gauge**,

    δ_sync = δ_Newtonian + 3ℋ θ_c / k²

This -- not the Newtonian-gauge δ -- is what "the matter power spectrum" means by
convention. Neutrinos are not included: this is the `pk_cb` of CLASS and `delta_nonu`
of CAMB. [`δ_matter_total_comoving`](@ref) is their total-matter `pk` / `delta_tot`.

The distinction is not academic. A density contrast is gauge dependent, and the
two definitions agree only well inside the horizon, where the correction term
3ℋθ/k² is negligible. As k approaches ℋ they diverge badly: at k = 5e-4 /Mpc the
Newtonian-gauge P(k) is **70% larger** than the comoving one. Using the wrong one
looks fine at k ≳ 0.01 and is quietly, badly wrong on the largest scales -- the
ones surveys are increasingly trying to measure.

The synchronous gauge is defined by CDM being at rest, which is why the correction
is built from θ_c specifically. Dark matter that scatters is pushed and no free observer moves with it; this is then the density
in its rest frame.
"""
function δ_matter_comoving(p::PerturbationSolution, a)
    c = p.cosmo
    u = _state(p, a)
    ρδ, ρ, _, loss = _cold_matter(p, u, a)
    (ρδ + loss * ℋ(c, a) * u[2] / p.k^2) / ρ
end

"""
    δ_matter_total_comoving(p, a)

Total-matter density contrast in the comoving (synchronous) gauge, summing cold
dark matter, baryons **and** massive neutrinos, weighted by their physical
densities at `a`. For a massless-ν cosmology this is identical to
[`δ_matter_comoving`](@ref); the two diverge only when Σm_ν > 0, where the
free-streaming neutrinos suppress the total-matter spectrum by a few percent
below the cold (cdm+baryon) one on small scales.

The synchronous correction -ρ′θ_c/k² takes the background density of every component, so it
reduces to the cold expression when there are no massive neutrinos. Use [`δ_matter_comoving`](@ref) (cold) for the halo mass
function and σ(R); this total version is what the HMcode two-halo term wants.
"""
function δ_matter_total_comoving(p::PerturbationSolution, a)
    c = p.cosmo
    u = _state(p, a)
    ρδ, ρ, _, loss = _cold_matter(p, u, a)
    δρ_ν, ρ_ν, ρP_ν = _massive_matter(p, u, a, !_is_warm)
    (ρδ + δρ_ν + (loss + 3ρP_ν) * ℋ(c, a) * u[2] / p.k^2) / (ρ + ρ_ν)
end
