"""
Background (homogeneous, isotropic) cosmology.

A `Cosmology` is a bag of [`Species`](@ref) plus the handful of numbers that
are not species-specific (h, T_cmb, helium fraction, primordial spectrum). The
expansion rate is a sum over the bag, and every distance and time measure is
built from that one function.
"""

using QuadGK: quadgk
using OrdinaryDiffEq: ODEProblem, solve, Tsit5, Vern9

"""
    Cosmology

Container for a background model. Build one with [`cosmology`](@ref) rather
than calling this constructor directly.

Fields beyond the species list:
- `h`      : H0 = 100h km/s/Mpc
- `Tcmb`   : CMB temperature today, K
- `Yp`     : primordial helium mass fraction (needed by recombination)
- `A_s`,`n_s`,`k_pivot` : primordial curvature power spectrum,
  P_R(k) = A_s (k/k_pivot)^(n_s - 1)
"""
struct Cosmology{T<:Real,B,P,S<:Tuple}
    h::T
    Tcmb::T
    Yp::T
    A_s::T
    n_s::T
    k_pivot::T
    bbn_result::B
    primordial::P
    species::S
end

# Backward-compatible positional constructors used by older examples and user
# code. An explicitly supplied Yp does not determine the trace nuclide
# abundances, so the absence of a BBN solution is `nothing`; `primordial` is the
# optional override of the power-law primordial spectrum (see `primordial_power`)
# and defaults to `nothing` (use A_s/n_s/k_pivot).
Cosmology(h, Tcmb, Yp, A_s, n_s, k_pivot, species::Tuple) =
    Cosmology(h, Tcmb, Yp, A_s, n_s, k_pivot, nothing, nothing, species)
Cosmology(h, Tcmb, Yp, A_s, n_s, k_pivot, bbn_result, species::Tuple) =
    Cosmology(h, Tcmb, Yp, A_s, n_s, k_pivot, bbn_result, nothing, species)

# --- Species lookup ---------------------------------------------------------

"""
    get_species(c, Type)

Return the first species of the given type, or `nothing`. Used by the
thermodynamics and perturbation layers, which need e.g. the baryons
specifically rather than just the total density.
"""
function get_species(c::Cosmology, ::Type{S}) where {S<:Species}
    for s in c.species
        s isa S && return s
    end
    return nothing
end

"All species of a given type (there can be several massive neutrinos)."
get_all_species(c::Cosmology, ::Type{S}) where {S<:Species} =
    filter(s -> s isa S, collect(c.species))

_Ω_or_zero(c, S) = (s = get_species(c, S); s === nothing ? 0.0 : s.Ω)

Ω_b(c::Cosmology) = _Ω_or_zero(c, Baryons)
Ω_c(c::Cosmology) = _Ω_or_zero(c, ColdDarkMatter)
Ω_γ(c::Cosmology) = _Ω_or_zero(c, Photons)
Ω_k(c::Cosmology) = _Ω_or_zero(c, Curvature)
Ω_m(c::Cosmology) = ρ_matter(c, 1.0)

"Density of all dark matter and baryons at scale factor `a`, in units of today's critical density."
_ρ_cb(c::Cosmology, a) = sum(ρ_over_ρc0(s, a) for s in c.species
    if s isa Union{Baryons,ColdDarkMatter,DecayingCDM} || (s isa LightAxion && _is_matter(s)) ||
       (s isa MassiveNeutrinos && _is_warm(s)); init=0.0)

"Density today of all dark matter and baryons: `Ω_m` without the neutrinos."
Ω_cb(c::Cosmology) = _ρ_cb(c, 1.0)

"""
ω_cb = a³ρ_cb h² evaluated at recombination. Equal to `Ω_cb·h²` unless dark matter decays
in between, in which case today's density understates what was there.
"""
_ω_cb_rec(c::Cosmology; a=1 / 1101) = _ρ_cb(c, a) * a^3 * c.h^2

"Dark-energy density today, whatever the flavour."
Ω_de(c::Cosmology) = sum(Ω0(s) for s in c.species if s isa AbstractDarkEnergy; init=0.0)

"Total neutrino density today, massless plus massive. Warm dark matter is not counted, see `Ω_cb`."
function Ω_ν(c::Cosmology)
    tot = 0.0
    for s in c.species
        (s isa MasslessNeutrinos || (s isa MassiveNeutrinos && !_is_warm(s))) && (tot += Ω0(s))
    end
    tot
end

"Radiation density today (the relativistic share 3P of every species)."
Ω_r(c::Cosmology) = ρ_radiation(c, 1.0)

# --- Expansion rate ---------------------------------------------------------

"""
    E(c, a)

Dimensionless expansion rate H(a)/H0, from summing every species:

    E(a)² = Σ_s ρ_s(a)/ρ_c0
"""
function E(c::Cosmology, a)
    tot = zero(a)
    for s in c.species
        tot += ρ_over_ρc0(s, a)
    end
    sqrt(tot)
end

"H(a)/H0 as a function of redshift instead of scale factor."
E_z(c::Cosmology, z) = E(c, scale_factor(z))

"Hubble rate at redshift z, in km/s/Mpc."
H(c::Cosmology, z) = 100 * c.h * E_z(c, z)

"Hubble rate in 1/Mpc (the internal unit), as a function of scale factor."
H_Mpc(c::Cosmology, a) = Constants.H0_in_invMpc(c.h) * E(c, a)

"Conformal Hubble rate ℋ = a H, in 1/Mpc."
ℋ(c::Cosmology, a) = a * H_Mpc(c, a)

scale_factor(z) = 1 / (1 + z)
redshift(a) = 1 / a - 1

"Hubble distance c/H0 in Mpc."
hubble_distance(c::Cosmology) = Constants.hubble_distance_Mpc(c.h)

"Hubble time 1/H0 in Gyr."
hubble_time(c::Cosmology) = Constants.hubble_time_Gyr(c.h)

# --- Distances --------------------------------------------------------------
#
# All distance integrals are done in `a` rather than `z`. The integrand
#   da / (a² E(a))
# is smooth and finite as a → 0 (a²E → √Ω_r there), whereas the z-integrand
# blows up at high z. This matters: the comoving distance to last scattering
# is one of the numbers the CMB layer leans on hardest.

_comoving_integrand(c, a) = 1 / (a^2 * E(c, a))

"""
    comoving_distance(c, z₁, z₂ = nothing)

Line-of-sight comoving distance in Mpc. With one redshift, the distance from
us to `z₁`; with two, the distance between them.
"""
comoving_distance(c::Cosmology, z::Real; rtol=1e-10) = comoving_distance(c, 0.0, z; rtol)

function comoving_distance(c::Cosmology, z₁::Real, z₂::Real; rtol=1e-10)
    # a short interval would be lost in the rounding of 1/(1+z)
    abs(z₂ - z₁) < 0.01 * (1 + z₁) &&
        return hubble_distance(c) * _integral(z -> 1 / E(c, scale_factor(z)), z₁, z₂; rtol)
    hubble_distance(c) *
    _integral(a -> _comoving_integrand(c, a), scale_factor(z₂), scale_factor(z₁); rtol)
end

"""
    transverse_comoving_distance(c, z)

Comoving distance transverse to the line of sight, D_M. This is where spatial
curvature finally shows up: for Ω_k ≠ 0 a comoving separation subtends a
different angle than it would in flat space, so

    D_M = D_H/√Ω_k  · sinh(√Ω_k · D_C/D_H)     (open,   Ω_k > 0)
    D_M = D_C                                   (flat,   Ω_k = 0)
    D_M = D_H/√|Ω_k| · sin (√|Ω_k| · D_C/D_H)   (closed, Ω_k < 0)

Angular-diameter and luminosity distances are built on D_M, not D_C, which is
the piece the old code was missing.
"""
transverse_comoving_distance(c::Cosmology, z::Real; kws...) =
    _transverse_from_radial(c, comoving_distance(c, z; kws...))

"""
    transverse_comoving_distance(c, zs::AbstractVector)

D_M at many redshifts from one pass over them in order, for catalogues.
"""
function transverse_comoving_distance(c::Cosmology, zs::AbstractVector{<:Real})
    nodes, weights = gauss(4)
    χ = zero(1 / E(c, 1.0))
    D = Vector{typeof(hubble_distance(c) * χ * one(eltype(zs)))}(undef, length(zs))
    from = 0.0
    for i in sortperm(zs)
        to = log1p(zs[i])
        panels = ceil(Int, 20 * abs(to - from))
        h = (to - from) / max(panels, 1)
        for p in 1:panels, (x, w) in zip(nodes, weights)
            a = exp(-(from + h * (p - (1 - x) / 2)))
            χ += h / 2 * w / (a * E(c, a))
        end
        from = to
        D[i] = _transverse_from_radial(c, hubble_distance(c) * χ)
    end
    D
end

"Transverse comoving distance subtended at radial comoving distance `D_C`."
_transverse_from_radial(c::Cosmology, D_C) = _sinK(-Ω_k(c) / hubble_distance(c)^2, D_C)

"""
    angular_diameter_distance(c, z)

D_A = D_M/(1+z), in Mpc. Physical size = D_A × angle subtended.
"""
angular_diameter_distance(c::Cosmology, z::Real; kws...) =
    transverse_comoving_distance(c, z; kws...) / (1 + z)

"""
    angular_diameter_distance(c, z₁, z₂)

Angular-diameter distance between two redshifts, the quantity gravitational
lensing needs. Note this is *not* D_A(z₂) - D_A(z₁): the radial separation is
projected through the spatial curvature, which holds for every χ.
"""
function angular_diameter_distance(c::Cosmology, z₁::Real, z₂::Real; kws...)
    # Work from the radial separation, not from the two D_M values. The addition
    # law written with square roots, D_M2·√(1+Ω_k D_M1²/D_H²) - ..., stands for
    # sin(χ₂-χ₁) = sinχ₂cosχ₁ - sinχ₁cosχ₂ with cos χ replaced by +√(1-sin²χ),
    # which has the wrong sign beyond the equator (χ > π/2) of a closed universe.
    _transverse_from_radial(c, comoving_distance(c, z₁, z₂; kws...)) / (1 + z₂)
end

"""
    luminosity_distance(c, z)

D_L = (1+z) D_M, in Mpc. Flux = L / (4π D_L²).
"""
luminosity_distance(c::Cosmology, z::Real; kws...) =
    (1 + z) * transverse_comoving_distance(c, z; kws...)

"""
    distance_modulus(c, z)

μ = 5 log₁₀(D_L / 10 pc), the quantity supernova cosmology is done in.
"""
distance_modulus(c::Cosmology, z::Real; kws...) =
    5 * log10(luminosity_distance(c, z; kws...) * 1e5)  # D_L in Mpc -> units of 10pc

"""
    comoving_volume(c, z)

All-sky comoving volume out to `z`, in Mpc³: V = 4π ∫₀^{D_C} S_K(r)² dr with S_K
the sin/sinh projection. With s = √|Ω_k|/D_H and y = 2sD_C the integral is

    V = π/s³ · (sinh y - y)   (open),      V = π/s³ · (y - sin y)   (closed).

It is written in the radial distance because the usual form in terms of D_M needs
an arcsine, whose principal branch is wrong past the equator of a closed universe.
"""
function comoving_volume(c::Cosmology, z::Real; kws...)
    Ωk = Ω_k(c)
    D_C = comoving_distance(c, z; kws...)
    x = 4Ωk * (D_C / hubble_distance(c))^2       # y², negative in a closed universe
    # the closed forms cancel to nothing at small y; the series is smooth through Ω_k = 0
    abs(x) < 1e-2 && return 4π / 3 * D_C^3 * evalpoly(x, ntuple(n -> 6 / factorial(2n + 1), 6))
    y = sqrt(abs(x))
    4π / 3 * D_C^3 * 6 * (x > 0 ? sinh(y) - y : y - sin(y)) / y^3
end

# --- Times ------------------------------------------------------------------

"""
    age(c, z)

Age of the universe in Gyr at redshift `z`: t = ∫₀^a da/(a H(a)).
"""
function age(c::Cosmology, z::Real=0.0; rtol=1e-10)
    a_end = scale_factor(z)
    integral = _integral(a -> 1 / (a * E(c, a)), 0.0, a_end; rtol)
    hubble_time(c) * integral   # Gyr
end

"""
    lookback_time(c, z)

Time elapsed between redshift `z` and today, in Gyr.
"""
function lookback_time(c::Cosmology, z::Real; rtol=1e-10)
    integral = _integral(a -> 1 / (a * E(c, a)), scale_factor(z), 1.0; rtol)
    hubble_time(c) * integral
end

"""
    conformal_time(c, a)

Conformal time η = ∫₀^a da'/(a'² H(a')), in Mpc. This is the time variable the
Boltzmann hierarchy is integrated in, and it doubles as the comoving particle
horizon.
"""
function conformal_time(c::Cosmology, a::Real; rtol=1e-10)
    hubble_distance(c) * _integral(x -> _comoving_integrand(c, x), 0.0, a; rtol)
end

"Comoving distance to the horizon today, η₀, in Mpc."
conformal_time_today(c::Cosmology; kws...) = conformal_time(c, 1.0; kws...)

# --- Characteristic epochs --------------------------------------------------

"""
    ρ_matter(c, a), ρ_radiation(c, a)

Non-relativistic and relativistic energy densities, in units of ρ_c0.

For a species with density ρ and pressure P, CLASS separates the relativistic
share as 3P and the non-relativistic share as ρ−3P. This is exact in both limits
and remains continuous through the massive-neutrino transition. Decaying CDM
and its daughter radiation are assigned to their physical sectors.
"""
function ρ_matter(c::Cosmology, a)
    total = sum(ρ_over_ρc0(s, a) for s in c.species
        if s isa Union{Baryons,ColdDarkMatter,DecayingCDM} || (s isa LightAxion && _is_matter(s)); init=0.0)
    for s in c.species
        s isa MassiveNeutrinos &&
            (total += ρ_over_ρc0(s, a) - 3P_over_ρc0(s, a))
    end
    total
end

function ρ_radiation(c::Cosmology, a)
    total = sum(ρ_over_ρc0(s, a) for s in c.species
        if s isa Photons || s isa MasslessNeutrinos || s isa DecayRadiation; init=0.0)
    for s in c.species
        s isa MassiveNeutrinos && (total += 3P_over_ρc0(s, a))
    end
    total
end

"""
    z_equality(c)

Redshift of matter-radiation equality, from root-solving ρ_m(a) = ρ_r(a).
"""
function z_equality(c::Cosmology)
    f(loga) = (a = exp(loga); log(ρ_matter(c, a) / ρ_radiation(c, a)))
    loga_eq = _root(f, (log(1e-10), log(1.0)))
    redshift(exp(loga_eq))
end

"""
    scale_factor_of_time(c, t_Gyr)

Invert t(a) to get a(t). Replaces the old ODE-based `scale_fact`, which
integrated da/dt from a = 1e-8 and inherited whatever error that seeding
introduced; root-solving the age integral is both faster and exact.
"""
function scale_factor_of_time(c::Cosmology, t_Gyr::Real)
    t_Gyr <= 0 && return 0.0
    f(loga) = age(c, redshift(exp(loga))) - t_Gyr
    # Bracket generously: a ∈ [1e-12, 1e3] covers radiation era to far future.
    loga = _root(f, (log(1e-12), log(1e3)))
    exp(loga)
end

# --- Constructor ------------------------------------------------------------

# Solve the quintessence background: the Klein–Gordon equation for a canonical
# field φ (reduced Planck units) in potential A·Ṽ(φ) (Ṽ in units of ρ_c0),
# with the amplitude A shot by bisection so the field's density today closes
# the budget at Ω_target. In e-folds N with π ≡ φ̇/H0 the system is explicit —
#   dφ/dN = π/E,   dπ/dN = −3π − 3AṼ'(φ)/E,   E² = ρ_static(a) + π²/6 + AṼ(φ)
# — so no self-consistency iteration is needed. IC: frozen field (π = 0, the
# early-time attractor under Hubble friction).
function _solve_scf_history(V, dV, φ0, ρ_static, Ω_target; x_ini=log(1e-9), npts=2000)
    ρscf_today(lnA) = begin
        A = exp(lnA)
        function rhs!(du, u, p, x)
            φ, π = u
            E2 = ρ_static(exp(x)) + π^2 / 6 + A * V(φ)
            E = sqrt(max(E2, 1e-300))
            du[1] = π / E
            du[2] = -3π - 3A * dV(φ) / E
        end
        u0 = [φ0, 0.0] .* one(A * ρ_static(1.0))
        sol = solve(ODEProblem(rhs!, u0, (x_ini, 0.0)), Tsit5(); reltol=1e-10, abstol=1e-12,
            internalnorm=_step_norm(A, u0[1], V(φ0), dV(φ0), ρ_static.((1e-9, 1e-3, 1.0))...))
        φ1, π1 = sol(0.0)
        (π1^2 / 6 + A * V(φ1), sol, A)
    end
    # bracket the amplitude: frozen field ⇒ ρ_today ≈ A·V(φ0), so seed there
    lnA = log(Ω_target / max(V(φ0), 1e-30))
    lo, hi = lnA - 15, lnA + 15
    (ρlo, _, _) = ρscf_today(lo)
    (ρhi, _, _) = ρscf_today(hi)
    (ρlo < Ω_target < ρhi) || error(
        "quintessence shooting failed to bracket Ω_DE = $(round(Ω_target,digits=4)): " *
        "ρ(A_lo)=$(round(ρlo,sigdigits=3)), ρ(A_hi)=$(round(ρhi,sigdigits=3)). " *
        "Check V_scf/φ0_scf (V in units of ρ_c0, φ in reduced Planck masses).")
    local sol, A
    for _ in 1:60
        mid = 0.5 * (lo + hi)
        ρm, sol, A = ρscf_today(mid)
        (abs(ρm / Ω_target - 1) < 1e-10) && break
        ρm < Ω_target ? (lo = mid) : (hi = mid)
    end
    if _derivative_order(ρ_static(1.0) * Ω_target * V(φ0)) > 0
        lnA = _implicit(x -> log(ρscf_today(x)[1] / Ω_target), _value(log(A)))
        _, sol, A = ρscf_today(lnA)
    end
    xs = range(x_ini, 0.0; length=npts)
    lnρ = zeros(eltype(sol.u[1]), length(xs))
    wv, φs, speed = similar(lnρ), similar(lnρ), similar(lnρ)
    for (i, x) in enumerate(xs)
        φ, π = sol(x)
        φs[i], speed[i] = φ, π
        kin = π^2 / 6
        pot = A * V(φ)
        lnρ[i] = log(kin + pot)
        wv[i] = (kin - pot) / (kin + pot)
    end
    QuintessenceDE(exp(lnρ[end]), _smooth_table(xs, lnρ), _smooth_table(xs, wv),
        (φ=_smooth_table(xs, φs), speed=_smooth_table(xs, speed), dV=φ -> A * dV(φ)))
end

"ln a at which the mass (1/Mpc) of a field is `r` times H; `ρ` is the density of the universe in units of ρ_c0. Inf if that does not happen until a = 10."
function _axion_epoch(μ, r, ρ)
    f(x) = log(μ / r) - log(ρ(exp(x))) / 2
    hi = log(10.0)
    _value(f(hi)) < 0 ? Inf : _value(f(log(1e-14))) > 0 ? -Inf : _root(f, (log(1e-14), hi))
end

const _AXION_FLUID = Ref(100.0)      # m/H from which on a light axion is averaged over its swings; the error is of order (H/m)²

# The field of a light axion, started at rest, with its amplitude chosen for the density Ω today. In units of its first value and with p = φ̇/(m φ_start)
#   df/dx = (m/H) p,   dp/dx = -3p - (m/H) f,   ρ/ρ_c0 = B (f² + p²)
function _solve_axion_history(m, Ω, ρ_rest, h)
    _check_range("m_axion", m, 0, 1e-15; open=true, hint="in eV; a heavier one is cold dark matter on all scales here, add it to Ω_c")
    μ = m * 1.602176634e-19 / (Constants.ħ_SI * Constants.c_SI) * Constants.Mpc_SI / Constants.H0_in_invMpc(h)      # m/H0
    as_matter(a) = ρ_rest(a) + Ω / a^3
    switch = _axion_epoch(μ, _AXION_FLUID[], as_matter)
    x_fluid = float(_value(switch))
    still = _axion_epoch(μ, 1e-3, ρ_rest)
    x0 = min(log(1e-10), isfinite(still) ? _value(still) : log(1e-10), x_fluid - 12)
    x1 = min(x_fluid, log(10.0))
    swing_rhs(v, B, x) = (r = μ / sqrt(ρ_rest(exp(x)) + B * (v[1]^2 + v[2]^2)); [r * v[2], -3v[2] - r * v[1]])
    function run(lnB)
        B = exp(lnB)
        T = typeof(B * μ * one(ρ_rest(1.0)))
        _finished(solve(ODEProblem(swing_rhs, [one(T), zero(T)], (x0, x1), B), Vern9(); reltol=1e-11, abstol=1e-13, maxiters=10^6,
                internalnorm=_step_norm(B, μ, ρ_rest.((1e-9, 1e-3, 1.0))...)), "light axion")
    end
    function today(lnB)
        sol, B = run(lnB), exp(lnB)
        v = sol(min(x1, 0.0))
        x_fluid > 0 && return B * sum(abs2, v)
        # averaged over a swing, ρ = B (f² + p² + 3 H f p/m), at a moment that moves with the parameters
        x = switch
        f, p = v .+ (x - x1) .* swing_rhs(v, B, x1)
        B * (f^2 + p^2 + 3 * sqrt(ρ_rest(exp(x)) + B * (f^2 + p^2)) / μ * f * p) * exp(3x)
    end
    # the field keeps its density until H ≈ m and falls like matter afterwards
    swing = _axion_epoch(μ, 1.0, as_matter)
    guess = log(_value(Ω)) - 3 * min(isfinite(swing) ? _value(swing) : 0.0, 0.0)
    lnB = _root(y -> log(today(y) / Ω), (guess - 8, guess + 8); method=A42())
    sol = run(lnB)
    # forty points for every radian of the fastest swings
    xs = range(x0, x1; length=ceil(Int, (x1 - x0) * max(1000, 40 * min(_AXION_FLUID[], exp(1.0) * _value(μ)))))
    v = sol.(xs)
    T = promote_type(typeof(float(m)), typeof(float(Ω)), typeof(exp(lnB)))
    LightAxion{T,typeof(_smooth_table(xs, first.(v))),typeof(_smooth_table(xs, last.(v)))}(m, Ω, exp(lnB), x_fluid, isfinite(x_fluid) ? switch - x_fluid : 0.0,
        _smooth_table(xs, first.(v)), _smooth_table(xs, last.(v)))
end

# Solve the decaying-DM background: coupled ln-densities of the decaying matter
# and its dark-radiation product, self-consistent in H (which contains them) and
# in the dark-energy closure (fixed point — converges in a few passes because DE
# barely feeds back on the early expansion). Γ in 1/Mpc; Ω_ini is the density
# parameter the dcdm *would* have today with Γ = 0.
function _solve_dcdm_history(Γ, Ω_ini, ρ_static, de_shape, h; x_ini=log(1e-12),
    maxpass=50, closure_tol=1e-10)
    H0 = Constants.H0_in_invMpc(h)
    Ω_static0 = ρ_static(1.0)
    Ω_DE = (1.0 - Ω_static0 - Ω_ini) * one(de_shape(1e-3) * Γ)            # first guess: as if no decay
    local sol, Ωd0, Ωr0, rhs!
    converged = false
    for _ in 1:maxpass
        rhs! = let Ω_DE = Ω_DE
            function (du, u, p, x)
                ρd, ρr = exp(u[1]), exp(u[2])
                g = Γ / (H0 * sqrt(ρ_static(exp(x)) + ρd + ρr + Ω_DE * de_shape(exp(x))))    # aΓ/ℋ = Γ/H
                du[1] = -3 - g
                du[2] = -4 + g * exp(u[1] - u[2])
            end
        end
        a_i = exp(x_ini)
        ρd_i = Ω_ini / a_i^3
        # early attractor for the product: dρr/dx + 4ρr = gρd with ρd ∝ a⁻³ in RD
        # (g ∝ a²) gives ρr = gρd/3
        g_i = Γ / (H0 * sqrt(ρ_static(a_i) + ρd_i))
        ρr_i = max(g_i * ρd_i / 3, 1e-300)
        sol = solve(ODEProblem(rhs!, [log(ρd_i), log(ρr_i)] .* one(Ω_DE), (x_ini, 0.0)),
            Tsit5(); reltol=1e-10, abstol=1e-12,
            internalnorm=_step_norm(1 + Γ / H0, H0, Ω_ini, ρ_static.((1e-9, 1e-3, 1.0))...))
        Ωd0 = exp(sol(0.0)[1])
        Ωr0 = exp(sol(0.0)[2])
        Ω_next = 1.0 - Ω_static0 - Ωd0 - Ωr0
        converged = _magnitude(Ω_next - Ω_DE) < closure_tol
        Ω_DE = Ω_next
        converged && break
    end
    converged || error("decaying-dark-matter background: the dark-energy closure " *
                       "did not converge in $maxpass passes")
    # Later than today the same equations go on. Earlier than x_ini nothing has decayed: ρd ∝ a⁻³, and with H ∝ a⁻²
    # the product has ρr ∝ a⁻¹.
    past, xi = sol, x_ini
    future = _finished(solve(ODEProblem(rhs!, past(0.0), (0.0, log(1e3))), Tsit5(); reltol=1e-10, abstol=1e-12,
            internalnorm=_step_norm(1 + Γ / H0, H0, Ω_ini, ρ_static.((1e-9, 1e-3, 1.0))...)), "decaying dark matter")
    history(x) = x > 0 ? future(min(x, log(1e3))) : past(max(x, xi))
    lnρd = x -> history(x)[1] - 3 * min(x - xi, 0.0)
    lnρr = x -> history(x)[2] - min(x - xi, 0.0)
    (; lnρd, lnρr, Ω_dcdm0=Ωd0, Ω_dr0=Ωr0)
end

# radiation beyond the neutrinos, in units of N_eff
_extra_Neff(ΔN::Real, Ωγ, h) = float(ΔN)

"Refuse a parameter that is not a finite number between `lo` and `hi`, ends included unless `open`."
function _check_range(name, x, lo, hi; open=false, hint="")
    v = _value(x)
    isfinite(v) && (open ? lo < v < hi : lo <= v <= hi) && return
    bounds = isinf(lo) ? "finite" : isinf(hi) ? (open ? "positive" : "zero or positive") : "between $lo and $hi"
    throw(ArgumentError("$name = $v must be $bounds" * (isempty(hint) ? "" : ": $hint")))
end

"""
    cosmology(; h, Ω_b, Ω_c, Ω_k, Tcmb, N_eff, m_ν, w0, wa, ...)

Build a `Cosmology`. Defaults are Planck 2018 TT,TE,EE+lowE+lensing+BAO.

Dark energy closes the budget: Ω_de = 1 - Ω_k - Σ(everything else), evaluated
*today* so that massive neutrinos (which are matter now but were radiation
once) are counted correctly.

Neutrinos: `m_ν` is a vector of masses in eV. Species with mass are given the
full phase-space treatment; the remainder of `N_eff` is carried by massless
species. The default `m_ν = [0.06, 0.0, 0.0]` is the minimal normal hierarchy.
Pass `m_ν = Float64[]` for the (unphysical, but common in older codes) case of
three massless neutrinos. Vectors shorter than three are zero-padded under the
standard active-neutrino convention. Set `N_ν_slots` explicitly for a different
number of slots. `ξ_ν` sets mass-slot degeneracies; `ξ_νe` separately sets the
electron-flavour degeneracy entering BBN weak rates. When every slot has the
same ξ, `ξ_νe` is inferred from it.

`neutrinos` is a solved decoupling, of [`neutrino_decoupling`](@ref) or [`asymmetric_neutrino_decoupling`](@ref). Its spectra then give the density of the neutrinos at every time, their
perturbations, and the weak rates of BBN. The lightest mass of `m_ν` belongs to ν₁, or to ν₃ if the two heavier ones are the close pair.

`ΔN_eff` adds radiation that never interacts, on top of the neutrinos: a number, or the
gravitational-wave background returned by [`sigw_spectrum`](@ref). Like `N_eff` it enters
the expansion, BBN and the CMB. `τ_n` is the neutron lifetime in seconds used for BBN.

Warm dark matter: `m_wdm` (keV) and `Ω_wdm` give a thermal relic. `T_wdm` sets its temperature
in units of that of the neutrinos instead of deriving it from the abundance, and `wdm_dist`
its momentum distribution; see [`warm_dark_matter`](@ref).

Light axions: `m_axion` (eV) and `Ω_axion` give a scalar field that swings in its potential and is cold on large scales only, see [`LightAxion`](@ref). Above about 1e-18 eV an
axion is cold dark matter on every scale of the CMB and of galaxies: add it to `Ω_c`.

Dark energy: `w0`/`wa` select CPL. For anything more exotic, pass `w_func`,
an arbitrary function of `a`.

# Examples
```julia
c = cosmology()                              # Planck 2018 ΛCDM
c = cosmology(Ω_k = 0.01)                    # open
c = cosmology(w0 = -0.9, wa = -0.3)          # CPL dark energy
c = cosmology(m_ν = [0.1, 0.1, 0.1])         # degenerate 0.3 eV neutrinos
c = cosmology(w_func = a -> -1 + 0.1*(1-a)^2)  # arbitrary w(a)
```
"""
function cosmology(;
    h=0.6766,
    Ω_b=0.04897,
    Ω_c=0.2607,
    Ω_k=0.0,
    Tcmb=2.7255,
    N_eff=3.044,
    ΔN_eff=0.0,
    m_ν=[0.06, 0.0, 0.0],
    ξ_ν=nothing,
    ξ_νe=nothing,
    ν_dist=nothing,
    neutrinos=nothing,
    N_ν_slots=nothing,
    m_wdm=nothing,
    Ω_wdm=0.0,
    T_wdm=nothing,
    wdm_dist=FermiDirac(0.0),
    Γ_dcdm=0.0,
    Ω_dcdm_ini=0.0,
    Ω_axion=0.0,
    m_axion=nothing,
    V_scf=nothing,
    dV_scf=nothing,
    φ0_scf=1.0,
    Yp=:bbn,
    τ_n=878.4,
    w0=-1.0,
    wa=0.0,
    w_func=nothing,
    A_s=2.105e-9,
    n_s=0.9665,
    k_pivot=0.05,
    primordial=nothing,
)
    # Yp = :bbn solves the nuclear network for the helium fraction instead of taking
    # it as an input. It is not really a free parameter -- given ω_b and N_eff, Big
    # Bang nucleosynthesis fixes it -- and treating it as one lets a cosmology quietly
    # carry a helium abundance inconsistent with its own baryon density.
    # N_eff = :derived computes it rather than quoting 3.044 -- see `neff()`.
    N_eff === :derived && (N_eff = N_eff_sm())
    Yp === :bbn || Yp isa Real || throw(ArgumentError("Yp must be a number or :bbn, not $Yp"))
    N_eff isa Real || throw(ArgumentError("N_eff must be a number or :derived, not $N_eff"))
    _check_range("h", h, 0, 10; open=true, hint="it is H₀ in units of 100 km/s/Mpc")
    _check_range("Tcmb", Tcmb, 0, 100; open=true, hint="it is in kelvin")
    _check_range("Ω_b", Ω_b, 0, Inf; open=true)
    _check_range("A_s", A_s, 0, 1; open=true)
    _check_range("k_pivot", k_pivot, 0, Inf; open=true)
    _check_range("τ_n", τ_n, 0, Inf; open=true)
    Yp isa Real && _check_range("Yp", Yp, 0, 1)
    m_wdm === nothing || _check_range("m_wdm", m_wdm, 0, Inf; open=true)
    foreach(m -> _check_range("m_ν", m, 0, Inf; hint="masses are in eV"), m_ν)
    for (name, x) in (("Ω_c", Ω_c), ("N_eff", N_eff), ("Ω_wdm", Ω_wdm), ("Ω_dcdm_ini", Ω_dcdm_ini), ("Γ_dcdm", Γ_dcdm))
        _check_range(name, x, 0, Inf)
    end
    for (name, x) in (("Ω_k", Ω_k), ("n_s", n_s), ("w0", w0), ("wa", wa))
        _check_range(name, x, -Inf, Inf)
    end
    for (name, x) in (("ξ_ν", ξ_ν), ("ξ_νe", ξ_νe), ("φ0_scf", φ0_scf)), v in something(x, ())
        _check_range(name, v, -Inf, Inf)
    end
    T_wdm === nothing || _check_range("T_wdm", T_wdm, 0, Inf; open=true, hint="it is T_w/T_ν")
    ΔN_eff isa Real && _check_range("ΔN_eff", ΔN_eff, -Inf, Inf)      # it may also be a spectrum of gravitational waves

    Ωγ = Constants.Ω_γ(Tcmb, h)
    photons = Photons(Ωγ)

    if neutrinos !== nothing
        all(isnothing, (ξ_ν, ξ_νe, ν_dist, N_ν_slots)) && N_eff == 3.044 && length(m_ν) <= 3 || throw(ArgumentError(
            "`neutrinos` holds the spectra, the asymmetry and the energy of the three neutrinos: leave ξ_ν, ξ_νe, ν_dist, N_ν_slots and N_eff out; radiation on top is ΔN_eff"))
        ν_dist = _mass_state_spectra(neutrinos, m_ν)
    end

    # Split N_eff between massive and massless species. Each of the N_ν slots
    # carries N_eff/N_ν worth of density; slots with m > 0 get the phase-space
    # treatment, the rest stay massless.
    masses = collect(float.(m_ν))
    ξ_input = ξ_ν === nothing || ξ_ν isa Number ? Float64[] : collect(float.(ξ_ν))
    N_slots = if N_ν_slots === nothing
        max(3, length(masses), length(ξ_input))
    else
        n = Int(N_ν_slots)
        n >= 1 || throw(ArgumentError("N_ν_slots must be a positive integer"))
        n >= length(masses) || throw(ArgumentError(
            "N_ν_slots=$n is smaller than the $(length(masses))-entry m_ν vector"))
        n >= length(ξ_input) || throw(ArgumentError(
            "N_ν_slots=$n is smaller than the $(length(ξ_input))-entry ξ_ν vector"))
        n
    end
    append!(masses, zeros(N_slots - length(masses)))
    share = N_eff / N_slots

    # A scalar degeneracy applies to every slot. A vector is slot-by-slot and is
    # zero-padded together with a short mass vector. Keeping the complete slot
    # list is important: BBN may only identify it with an electron-neutrino
    # chemical potential when flavour equilibration makes all entries equal.
    ξs = ξ_ν === nothing ? zeros(N_slots) :
         ξ_ν isa Number ? fill(float(ξ_ν), N_slots) : ξ_input
    append!(ξs, zeros(N_slots - length(ξs)))

    # Optional per-slot phase-space distributions, e.g. a solved neutrino
    # quantum-kinetic spectrum from `qke_distribution`. A single distribution
    # applies to every massive slot; a vector is slot-by-slot. A supplied
    # distribution already carries the physical non-instantaneous decoupling
    # enhancement in its own phase space (and is defined on the standard T_ν,0
    # momentum grid), so that slot is built at N_eff_share = 1: its density is the
    # spectrum's own prediction rather than a share of the N_eff input. Of a massless slot
    # only the energy density matters.
    ν_dists = if ν_dist === nothing
        fill(nothing, N_slots)
    elseif ν_dist isa NeutrinoDistribution
        fill(ν_dist, N_slots)
    else
        ds = collect(ν_dist)
        length(ds) <= N_slots || throw(ArgumentError(
            "ν_dist has $(length(ds)) entries but there are only $N_slots ν slots"))
        vcat(Vector{Any}(ds), fill(nothing, N_slots - length(ds)))
    end

    # A Fermi-Dirac spectrum given as a distribution has its degeneracy too, and the weak rates of BBN need it.
    for i in 1:N_slots
        ν_dists[i] isa FermiDirac || continue
        ξ_ν === nothing || ξs[i] == ν_dists[i].ξ || throw(ArgumentError(
            "ξ_ν = $(ξs[i]) and ν_dist = FermiDirac($(ν_dists[i].ξ)) contradict each other for neutrino $i"))
    end
    any(d isa TabulatedNu && !iszero(ξ) for (d, ξ) in zip(ν_dists, ξs)) && throw(ArgumentError(
        "a tabulated ν_dist has its own asymmetry, if any: give ξ_ν only for neutrinos without one, and ξ_νe for BBN"))
    ξs = [d isa FermiDirac ? d.ξ : ξ for (d, ξ) in zip(ν_dists, ξs)]

    ν_species = Species[]
    N_massless_eff = _extra_Neff(ΔN_eff, Ωγ, h)
    for (i, m) in enumerate(masses)
        ξ = ξs[i]
        di = ν_dists[i]
        di === nothing && iszero(share) && continue          # no neutrinos, of any mass
        if m > 0
            if di === nothing
                push!(ν_species, massive_neutrino(m, Tcmb, h; N_eff_share=share, ξ))
            else
                push!(ν_species, massive_neutrino(m, Tcmb, h; N_eff_share=1.0, dist=di))
            end
        else
            # a degenerate slot, or one with its own spectrum, has its own radiation density
            N_massless_eff += di === nothing ? share * degenerate_Neff_factor(ξ) : nu_ρ_integral(0.0, di) / F_massless
        end
    end
    N_massless_eff >= 0 || throw(ArgumentError(
        "ΔN_eff = $ΔN_eff leaves a negative density of massless neutrinos; use N_eff for a smaller number of neutrinos"))
    # Retain the slot degeneracies even when every slot is massive. The zero-
    # density aggregate is harmless dynamically and gives BBN the metadata it
    # needs to distinguish a common flavour-equilibrated ξ from an ambiguous
    # unequal mass-basis vector.
    push!(ν_species, massless_neutrinos(
        N_massless_eff, Ωγ; ξ_slots=[ξ for (d, ξ) in zip(ν_dists, ξs) if !(d === nothing && iszero(share))], ξ_νe))

    baryons = Baryons(Ω_b)
    cdm = ColdDarkMatter(Ω_c)

    # Optional thermal warm-dark-matter relic. It rides the massive-neutrino
    # phase-space machinery (full momentum-resolved hierarchy), so it lands in
    # the ν_species list; its Ω today is Ω_wdm by construction.
    for (name, Ω) in (("Ω_wdm", Ω_wdm), ("Ω_dcdm_ini", Ω_dcdm_ini), ("Ω_axion", Ω_axion))
        iszero(_value(Ω)) && !iszero(Ω) && throw(ArgumentError(
            "no derivative with respect to $name at zero, where the species is absent; " *
            "take it at a small positive value"))
    end
    if Ω_wdm > 0
        m_wdm === nothing && throw(ArgumentError(
            "Ω_wdm > 0 needs m_wdm (the relic mass in keV)"))
        push!(ν_species, warm_dark_matter(m_wdm, Ω_wdm, Tcmb, h; T_ratio=T_wdm, dist=wdm_dist))
    end
    if Ω_axion > 0
        m_axion === nothing && throw(ArgumentError("Ω_axion > 0 needs m_axion (the mass in eV)"))
    end

    # Decaying matter, a light axion and a scalar field each have a history without a closed form, which depends on the density
    # of everything else. Dark energy closes the budget today. With more than one of them they are solved in turn until they agree.
    Ω_dcdm_ini > 0 && !(Γ_dcdm > 0) && throw(ArgumentError("Ω_dcdm_ini > 0 needs Γ_dcdm > 0 (km/s/Mpc); for stable DM use Ω_c"))
    if V_scf !== nothing
        dV_scf === nothing && throw(ArgumentError("V_scf needs dV_scf (the potential derivative dṼ/dφ)"))
        (w0 == -1.0 && wa == 0.0 && w_func === nothing) || throw(ArgumentError("V_scf is exclusive with w0/wa/w_func — the field determines w(a)"))
    end
    static = (Photons(Ωγ), Baryons(Ω_b), ColdDarkMatter(Ω_c), ν_species..., (Ω_k != 0 ? (Curvature(Ω_k),) : ())...)
    ρ_static(a) = sum(ρ_over_ρc0(s, a) for s in static)
    dark_energy(Ω) = w_func !== nothing ? GeneralDarkEnergy(Ω, w_func) :
                     w0 == -1.0 && wa == 0.0 ? CosmologicalConstant(Ω) : W0WaDarkEnergy(float.(promote(Ω, w0, wa))...)
    Γmpc = Γ_dcdm * Constants.km_SI / Constants.c_SI      # km/s/Mpc → 1/Mpc
    Ω_fixed = Ωγ + Ω_b + Ω_c + Ω_k + sum(Ω0(s) for s in ν_species; init=0.0) + Ω_axion
    dcdm_hist, axion, de = nothing, nothing, nothing
    coupled = count((Ω_dcdm_ini > 0, Ω_axion > 0, V_scf !== nothing)) > 1
    for pass in 1:60
        before = (dcdm_hist, axion, de)
        ρ_axion(a) = Ω_axion == 0 ? 0.0 : before[2] === nothing ? Ω_axion / a^3 : ρ_over_ρc0(before[2], a)
        if Ω_dcdm_ini > 0
            de_shape = V_scf === nothing ? a -> ρ_over_ρc0(dark_energy(1.0), a) :
                       before[3] === nothing ? a -> 1.0 : a -> ρ_over_ρc0(before[3], a) / ρ_over_ρc0(before[3], 1.0)
            dcdm_hist = _solve_dcdm_history(Γmpc, float(Ω_dcdm_ini), a -> ρ_static(a) + ρ_axion(a), de_shape, h)
        end
        decaying = dcdm_hist
        ρ_decay(a) = decaying === nothing ? 0.0 : (x = log(a); exp(decaying.lnρd(x)) + exp(decaying.lnρr(x)))
        Ω_DE = 1.0 - Ω_fixed - (dcdm_hist === nothing ? 0.0 : dcdm_hist.Ω_dcdm0 + dcdm_hist.Ω_dr0)
        de = V_scf === nothing ? dark_energy(Ω_DE) : _solve_scf_history(V_scf, dV_scf, φ0_scf, a -> ρ_static(a) + ρ_decay(a) + ρ_axion(a), Ω_DE)
        if Ω_axion > 0
            field = de
            axion = _solve_axion_history(m_axion, Ω_axion, a -> ρ_static(a) + ρ_decay(a) + ρ_over_ρc0(field, a), h)
        end
        coupled || break
        if pass > 1
            # what each of them is at a few moments, derivatives included
            change = maximum((1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.0)) do a
                H² = ρ_static(a)
                now, then = (sum(s === nothing ? 0.0 : ρ_over_ρc0(s, a) for s in (x[2], x[3])) +
                             (x[1] === nothing ? 0.0 : exp(x[1].lnρd(log(a))) + exp(x[1].lnρr(log(a)))) for x in ((dcdm_hist, axion, de), before))
                _magnitude((now - then) / H²)
            end
            change < 1e-9 && break
        end
        pass == 60 && error("decaying matter, axion and field did not settle on a common expansion")
    end
    Ω_DE = Ω0(de)

    all_species = Species[photons, baryons, cdm]
    append!(all_species, ν_species)
    if dcdm_hist !== nothing
        push!(all_species, DecayingCDM(Γmpc, dcdm_hist.lnρd))
        push!(all_species, DecayRadiation(dcdm_hist.lnρr))
    end
    axion === nothing || push!(all_species, axion)
    Ω_k != 0 && push!(all_species, Curvature(Ω_k))
    push!(all_species, de)

    bbn_result = nothing
    if Yp === :bbn
        hv = promote(float(h), float(Tcmb), 0.245, float(A_s),
            float(n_s), float(k_pivot))
        seed = Cosmology(hv..., nothing, Tuple(all_species))
        N_eff_bbn = _N_eff_of(seed)
        ξweak = neutrinos === nothing ? _electron_neutrino_xi(seed) : 0.0
        if neutrinos !== nothing
            # the weak rates see the solved spectra, with their asymmetry
            bbn_result = bbn(seed; τ_n, qke_history=neutrinos, ξ_νe=0.0)
        elseif w_func === nothing && V_scf === nothing && iszero(ξweak) &&
            Ω_dcdm_ini <= 0
            # Cacheable exact composition: matter, curvature and the complete
            # CPL density history all enter the nuclear Friedmann rate. A
            # decaying component instead follows its solved parent/daughter
            # histories through bbn(seed), even when its decay is very slow.
            bbn_result = _cached_standard_bbn(Ω_b * h^2,
                (Ω_b + Ω_c) * h^2,
                N_eff_bbn, τ_n; ω_k=Ω_k * h^2, ω_de=Ω_DE * h^2, w0, wa, Tcmb)
        else
            # Arbitrary w(a), scalar-field histories, and nonzero electron-
            # neutrino chemical potentials are evaluated from the full model.
            bbn_result = bbn(seed; τ_n)
        end
        Yp = bbn_result.Y_p
    end

    Cosmology(
        promote(float(h), float(Tcmb), float(Yp), float(A_s), float(n_s), float(k_pivot))...,
        bbn_result,
        primordial,
        Tuple(all_species),
    )
end

function Base.show(io::IO, c::Cosmology)
    println(io, "Cosmology(h = $(c.h), T_cmb = $(c.Tcmb) K)")
    println(io, "  Ω_b  = $(round(Ω_b(c),  sigdigits=5))")
    println(io, "  Ω_c  = $(round(Ω_c(c),  sigdigits=5))")
    println(io, "  Ω_γ  = $(round(Ω_γ(c),  sigdigits=5))")
    println(io, "  Ω_ν  = $(round(Ω_ν(c),  sigdigits=5))")
    println(io, "  Ω_k  = $(round(Ω_k(c),  sigdigits=5))")
    println(io, "  Ω_de = $(round(Ω_de(c), sigdigits=5))")
    print(io, "  species: ", join(string.(nameof.(typeof.(c.species))), ", "))
end

"Whether `a` and `b` have the same expansion and helium. Their primordial spectra may differ."
function _same_universe(a::Cosmology, b::Cosmology)
    a === b && return true
    same(x, y) = isapprox(_value(x), _value(y); rtol=1e-9)
    same(a.h, b.h) && same(a.Tcmb, b.Tcmb) && same(a.Yp, b.Yp) && same(Ω_b(a), Ω_b(b)) &&
        all(x -> same(E(a, x), E(b, x)), (1e-6, 1e-3, 0.1, 0.5))
end
