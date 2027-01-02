"""
Tensor perturbations and their CMB temperature/E/B-mode spectra.

The evolution equations are the total-angular-momentum hierarchies Θ_ℓ, E_ℓ, B_ℓ (ℓ ≥ 2) of Hu, Seljak, White &
Zaldarriaga (astro-ph/9709066), which hold in flat, open and closed space. The gravitational wave is a
dynamical metric degree of freedom,

    h'' + 2 (a'/a) h' + (k² + 2K) h = 8πGa² πᵀ,

and the source πᵀ is computed from the evolving photon, massless-neutrino, and
momentum-resolved massive-neutrino distributions.  Thus particle anisotropic
stress feeds back into the metric rather than being appended after the solve.

The state holds t_ℓ = -√(2/3) Θ_ℓ/(2ℓ+1), e_ℓ = 3E_ℓ/(2ℓ+1) and b_ℓ = 3B_ℓ/(2ℓ+1).
No tight-coupling or massless-neutrino approximation is used.  The early
photon system is stiff and is integrated implicitly, as in the scalar solver.
"""

struct TensorLayout
    lmax_γ::Int
    lmax_ν::Int
    lmax_m::Int
    nq::Int
    nmν::Int
    iF::Int         # index of ℓ = 0, also where the tower starts at `lmin`
    iG::Int
    iB::Int
    iN::Int
    iM::Int
    ih::Int
    ihdot::Int
    n::Int
    m::Int          # helicity: 2, or 1 in vectors.jl
    lmin::Int
    iD::Int         # radiation from decaying dark matter, weighted with ρ a⁴; 0 if there is none
end

function TensorLayout(lmax_γ, lmax_ν; lmax_m=8, nq=0, nmν=0, m=2, daughters=false)
    lmax_γ >= 4 || throw(ArgumentError("tensor photon hierarchy needs lmax_γ ≥ 4"))
    lmax_ν >= 4 || throw(ArgumentError("tensor neutrino hierarchy needs lmax_ν ≥ 4"))
    lmax_m >= 4 || throw(ArgumentError("tensor massive-neutrino hierarchy needs lmax_m ≥ 4"))
    lmin = m
    ih, ihdot = 1, 2
    iF = 3 - lmin
    iG = iF + lmax_γ + 1 - lmin
    iB = iG + lmax_γ + 1 - lmin
    iN = iB + lmax_γ + 1 - lmin
    iM = iN + lmax_ν + 1 - lmin
    iD = iM + nmν * nq * (lmax_m + 1 - lmin)
    n = iD + lmin - 1 + (daughters ? lmax_ν + 1 - lmin : 0)
    TensorLayout(lmax_γ, lmax_ν, lmax_m, nq, nmν,
        iF, iG, iB, iN, iM, ih, ihdot, n, m, lmin, daughters ? iD : 0)
end

@inline _itν(L::TensorLayout, s, iq, ℓ) =
    L.iM + ((s - 1) * L.nq + (iq - 1)) * (L.lmax_m + 1 - L.lmin) + ℓ

function _towers(L::TensorLayout)
    towers = [(L.iF, L.lmin, L.lmax_γ), (L.iG, 2, L.lmax_γ), (L.iB, 2, L.lmax_γ), (L.iN, L.lmin, L.lmax_ν)]
    for s in 1:L.nmν, iq in 1:L.nq
        push!(towers, (_itν(L, s, iq, 0), L.lmin, L.lmax_m))
    end
    L.iD > 0 && push!(towers, (L.iD, L.lmin, L.lmax_ν))
    towers
end

# Scattering couples the quadrupoles of the photons, and the metric exchanges stress with every quadrupole that
# gravitates. The rotation of E into B by free streaming is left out: it is slow where the
# implicit method runs, so its Newton iteration takes care of it. In vector modes the baryons also exchange momentum
# with the dipole of the photons, and `ihdot` holds their velocity.
_hierarchy_pattern(L::TensorLayout) = begin
    rows, cols = [L.ih, L.ihdot], [L.ihdot, L.ih]
    couple(i, j) = (push!(rows, i); push!(cols, j))
    vector = L.m == 1
    for (i0, lmin, lmax) in _towers(L)
        for ℓ in lmin:lmax, m in max(ℓ - 1, lmin):min(ℓ + 1, lmax)
            couple(i0 + ℓ, i0 + m)
        end
        couple(i0 + 2, vector ? L.ih : L.ihdot)
        couple(vector ? L.ih : L.ihdot, i0 + 2)
    end
    couple(L.iF + 2, L.iG + 2)
    couple(L.iG + 2, L.iF + 2)
    if vector
        couple(L.iF + 1, L.ihdot)
        couple(L.ihdot, L.iF + 1)
    end
    sparse(vcat(rows, 1:L.n), vcat(cols, 1:L.n), 1.0, L.n, L.n)
end

struct TensorPerturbationSolution{C,R,K<:Real,S}
    cosmo::C
    rec::R
    k::K
    sol::S
    x_start::Float64
    lmax_γ::Int
    lmax_ν::Int
    lmax_m::Int
    nq::Int
    nmν::Int
end

_tensor_layout(p::TensorPerturbationSolution) = TensorLayout(
    p.lmax_γ, p.lmax_ν; lmax_m=p.lmax_m, nq=p.nq, nmν=p.nmν, daughters=_dcdm_params(p.cosmo) !== nothing)

"(Θ₂ - √6 E₂)/10 in the convention of astro-ph/9709066, which sources temperature and polarization."
@inline _tensor_P(u, L) = -(3u[L.iF+2] / 2 + u[L.iG+2]) / sqrt(6)

function _tensor_massive_source(u, L, G, mν, a, H0)
    source = 0.0
    for (jν, m) in enumerate(mν)
        Gs = _nu_grid(G, jν)
        am = m.y1 * a
        integral = 0.0
        @inbounds for iq in 1:L.nq
            q = Gs.q[iq]
            ε = sqrt(q^2 + am^2)
            integral += Gs.w[iq] * Gs.f0[iq] * q^4 / ε * u[_itν(L, jν, iq, 2)]
        end
        norm = m.Ω_rel / m.F_norm / a^4
        source += -4sqrt(6) * H0^2 * a^2 * norm * integral
    end
    source
end

"Free streaming turns E into B and back; `q` is √(k²+(1+m)K). The closure is that of 2005.12119, eq. 10."
@inline function _rotate_polarization!(du, u, L::TensorLayout, q)
    @inbounds @simd ivdep for ℓ in 2:L.lmax_γ-1
        turn = 2L.m * q / (ℓ * (ℓ + 1))
        du[L.iG+ℓ] -= turn * u[L.iB+ℓ]
        du[L.iB+ℓ] += turn * u[L.iG+ℓ]
    end
    ℓ = L.lmax_γ
    du[L.iG+ℓ] += L.m * q / ℓ * u[L.iB+ℓ]
    du[L.iB+ℓ] -= L.m * q / ℓ * u[L.iG+ℓ]
    nothing
end

function _tensor_rhs!(du, u, p, x; rotate=true)
    bg, k, K, L, G, mν, mgf, tw, te = p
    c = bg.cosmo
    a = exp(x)
    Hconf = bg.ℋ(x)
    κ = bg.κ̇(x)
    H0 = Constants.H0_in_invMpc(c.h)
    hdot = u[L.ihdot]
    P = _tensor_P(u, L)
    drain = k * _curvature_cot_closure(K, k, bg.η(x))

    # Interior and closure of one free-streaming hierarchy.
    hierarchy!(i0, lmax, tw, rate, damp) = begin
        _tower!(du, u, i0, 2:lmax-1, tw, rate, damp)
        _tower_top!(du, u, i0, lmax, tw, rate, drain, damp)
    end
    hierarchy!(L.iF, L.lmax_γ, tw, k, κ)
    hierarchy!(L.iG, L.lmax_γ, te, k, κ)
    hierarchy!(L.iB, L.lmax_γ, te, k, κ)
    hierarchy!(L.iN, L.lmax_ν, tw, k, zero(k))
    rotate && _rotate_polarization!(du, u, L, k * _curvature_streaming(K, k, 0, 2))
    du[L.iF+2] += sqrt(6) / 15 * (hdot - κ * P)
    du[L.iG+2] -= 3sqrt(6) / 5 * κ * P
    du[L.iN+2] += sqrt(6) / 15 * hdot

    # Massive neutrinos, momentum by momentum.
    for (jν, m) in enumerate(mν), iq in 1:L.nq
        Gs = _nu_grid(G, jν)
        q = Gs.q[iq]
        i0 = _itν(L, jν, iq, 0)
        hierarchy!(i0, L.lmax_m, tw, k * q / sqrt(q^2 + (m.y1 * a)^2), zero(k))
        du[i0+2] -= sqrt(6) / 60 * hdot * Gs.dlnf0[iq]
    end

    ργ, ρν = bg.Ω.γ / a^4, bg.Ω.ν / a^4
    gw_source = -4sqrt(6) * H0^2 * a^2 * (ργ * u[L.iF+2] + ρν * u[L.iN+2])
    L.nmν > 0 && (gw_source += _tensor_massive_source(u, L, G, mν, a, H0))
    if L.iD > 0
        hierarchy!(L.iD, L.lmax_ν, tw, k, zero(k))
        du[L.iD+2] += sqrt(6) / 15 * hdot * exp(_dcdm_params(c).lnρr(x)) * a^4
        gw_source += -4sqrt(6) * H0^2 * a^2 * u[L.iD+2] / a^4
    end

    du[L.ih] = hdot
    # Horndeski: the run of the Planck mass adds Hubble friction and rescales the matter source, and the waves
    # have their own speed, h'' + (2+α_M)ℋh' + (1+α_T)k²h = source/M*² (B&S 1404.3713 tensor sector).
    αM_t, αT_t, M2_t = mgf === nothing ? (0.0, 0.0, 1.0) : (_planck_mass_run(mgf, x), mgf.α_T(x), mgf.M_star2(x))
    du[L.ihdot] = -(2 + αM_t) * Hconf * hdot - (1 + αT_t) * (k^2 + 2K) * u[L.ih] +
                  gw_source / M2_t

    # The integration variable is ln(a), not conformal time.
    du ./= Hconf
    nothing
end

function _tensor_initial_conditions(c, bg, k, K, L, G, mν, x0, mg=nothing)
    η = bg.η(x0)
    Ωγ = Ω_γ(c)
    Ωfs = _Ω_or_zero(c, MasslessNeutrinos) + sum(m.Ω_rel for m in mν; init=0.0)
    Ωr = Ωγ + Ωfs

    # CLASS/Hu-White normalization: h0=1/sqrt(6), with the tensor primordial
    # spectrum A_t=r A_s applied only when forming C_l.  The O((kη)^2) term is
    # the regular solution including free-streaming anisotropic stress.
    h0 = 1 / sqrt(6)
    if !iszero(K)
        q2 = k^2 + 3K
        q2 > 0 || throw(ArgumentError(
            "tensor super-curvature modes q²=k²+3K≤0 require separate initial data"))
        h0 *= sqrt(k^2 * (k^2 - K) / ((k^2 + 3K) * (k^2 + 2K)))
        _value(K) < 0 && (h0 *= sqrt(tanh(pi * sqrt(q2 / -K) / 2)))
    end
    cT2, M2 = mg === nothing ? (1.0, 1.0) : (1 + mg.α_T(x0), mg.M_star2(x0))
    h2 = -h0 * cT2 * (k^2 + 2K) * η^2 / (6 + (8 / 5) * Ωfs / Ωr / M2)
    u = zeros(typeof(bg.κ̇(x0) * bg.ℋ(x0) * h2), L.n)
    u[L.ih] = h0 + h2
    u[L.ihdot] = 2h2 / η
    u[L.iN+2] = sqrt(6) / 15 * h2

    for (jν, _) in enumerate(mν), iq in 1:L.nq
        Gs = _nu_grid(G, jν)
        u[_itν(L, jν, iq, 2)] = -sqrt(6) / 60 * h2 * Gs.dlnf0[iq]
    end
    u
end

"ln a at which a mode is still far outside the horizon, kη < 0.01, and a ≤ 1e-5."
function _tensor_start(bg::BackgroundCache, k)
    x_horizon = log(1e-9)
    for x in range(log(1e-9), log(1e-2); length=600)
        k * bg.η(x) > 1e-2 && break
        x_horizon = x
    end
    clamp(min(x_horizon, log(1e-5)), log(1e-10), 0.0)
end

"""
    solve_tensor_perturbations(c, bg, k; ...)

Evolve one primordial gravitational-wave mode and the particle hierarchies that
source and are sourced by it, in flat or curved space.  No flat radial projection is
performed by this function.
"""
function solve_tensor_perturbations(c::Cosmology, bg::BackgroundCache, k::Real;
    lmax_γ=35, lmax_ν=20, lmax_m=12, nq=20,
    a_end=1.0, reltol=1e-8, abstol=1e-11, mg::Union{Nothing,HorndeskiFunctions}=nothing,
    saveat=nothing, stiff_ratio=30.0)

    K = spatial_curvature_K(c)
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    G = _massive_ν_grids(mν, nq)
    L = TensorLayout(lmax_γ, lmax_ν; lmax_m, nq, nmν=length(mν), daughters=_dcdm_params(c) !== nothing)
    _check_range("k", k, 0, Inf; open=true, hint="in 1/Mpc")
    _check_cache(c, bg)
    k = float(k)

    x0 = min(_tensor_start(bg, k), log(a_end))
    tw = _tower_coefficients(K, k, max(lmax_γ, lmax_ν, lmax_m), 2)
    u0 = _tensor_initial_conditions(c, bg, k, K, L, G, mν, x0, mg)
    te = _tower_coefficients(K, k, lmax_γ, 2, 2)
    jac = _hierarchy_jacobian(L, (du, u, p, x) -> _tensor_rhs!(du, u, p, x; rotate=false))
    prob = ODEProblem(ODEFunction(_tensor_rhs!; jac), u0, (x0, log(a_end)), (bg, k, K, L, G, mν, mg, tw, te))
    # Same split as for the scalars: implicit while Thomson scattering is fast, explicit
    # once the system only oscillates.
    stiff(integ) = bg.κ̇(integ.t) > stiff_ratio * max(k, bg.ℋ(integ.t))
    alg = CompositeAlgorithm((KenCarp4(linsolve=ChainSolver(L, 2)), DP8()), integ -> stiff(integ) ? 1 : 2)
    keep = saveat === nothing ? (;) : (; saveat, dense=false, save_everystep=false)
    sol = solve(prob, alg; reltol, abstol, maxiters=10^7, internalnorm=_mode_norm(bg, k, K, stiff_ratio), keep...)
    _finished(sol, "tensor perturbations at k = $k")
    TensorPerturbationSolution(c, bg.rec, k, sol, x0,
        lmax_γ, lmax_ν, lmax_m, nq, length(mν))
end

solve_tensor_perturbations(c::Cosmology, rec::RecombinationSolution, k::Real; kws...) =
    solve_tensor_perturbations(c, BackgroundCache(c, rec), k; kws...)

tensor_h(p::TensorPerturbationSolution, a) = _state(p, a)[_tensor_layout(p).ih]
tensor_hdot(p::TensorPerturbationSolution, a) = _state(p, a)[_tensor_layout(p).ihdot]

struct TensorSourceFunction{K<:Real,T<:Real}
    k::K
    η::Vector{T}
    S_T::Vector{T}
    S_P::Vector{T}
end

function tensor_source_function(bg::BackgroundCache, p::TensorPerturbationSolution; nη=3000,
    xs=range(p.x_start, 0.0; length=nη))
    _check_solved(p, first(xs), last(xs))
    L = _tensor_layout(p)
    ηs_raw = [bg.η(x) * one(bg.κ̇(x)) for x in xs]
    T = promote_type(eltype(p.sol.u[1]), eltype(ηs_raw), typeof(p.k))
    ηs = convert(Vector{T}, ηs_raw)
    ST, SP = zero(ηs), zero(ηs)
    for (i, x) in enumerate(xs)
        u = p.sol(x)
        z = redshift(exp(x))
        eτ = exp(-optical_depth(p.rec, z))
        g = bg.κ̇(x) * eτ
        P = _tensor_P(u, L)
        ST[i] = -u[L.ihdot] * eτ + g * P
        # Historical CMBFAST/CAMB sign convention, also used by CLASS.
        SP[i] = sqrt(6) * g * P
    end
    TensorSourceFunction(p.k, collect(ηs), ST, SP)
end

struct TensorBesselTable
    ℓs::Vector{Int}
    dx::Float64
    j::Matrix{Float64}
    jp::Matrix{Float64}
    jpp::Matrix{Float64}
end

function TensorBesselTable(ℓs::Vector{Int}, xmax; dx=0.08)
    nx = ceil(Int, xmax / dx) + 2
    jt, jpt, jppt = ntuple(_ -> zeros(length(ℓs), nx), 3)
    jppt[:, 1] .= (ℓs .== 2) .* 2 / 15          # the origin, where everything else vanishes
    _each_bessel(maximum(ℓs) + 1, nx, dx) do n, x, j
        for (i, ℓ) in enumerate(ℓs)
            jp = ℓ * j[ℓ+1] / x - j[ℓ+2]
            jt[i, n] = j[ℓ+1]
            jpt[i, n] = jp
            jppt[i, n] = -2jp / x - (1 - ℓ * (ℓ + 1) / x^2) * j[ℓ+1]
        end
    end
    TensorBesselTable(ℓs, dx, jt, jpt, jppt)
end

"""
    _project_tensor(S, B, η0; far=true)

T, E and B transfer functions of one flat mode at the multipoles of `B`. With j″ from Bessel's
equation the radial functions of Hu & White (1997) are

    T = √[3(ℓ+2)!/8(ℓ-2)!] j/x²,   E = [2x j′ + (ℓ(ℓ+1) + 2 - 2x²) j] / 4x²,   B = (j′ + 2j/x)/2.

`far = false` leaves out x ≥ 1, the part that reads the table and that a GPU can do.
"""
function _project_tensor(S, B, η0; far=true)
    R = typeof(S.S_T[1] * S.k * η0)
    nℓ, nx, dx = length(B.ℓs), size(B.j, 2), B.dx
    tT, tE, tB = zeros(R, nℓ), zeros(R, nℓ), zeros(R, nℓ)
    LL = [float(ℓ * (ℓ + 1)) for ℓ in B.ℓs]
    sorted = issorted(B.ℓs)
    w = _trapezoid_weights(S.η)
    near = zeros(typeof(S.k * η0), 20)
    @inbounds for i in eachindex(S.η)
        x = S.k * (η0 - S.η[i])
        x < 0 && continue
        sT, sP = w[i] * S.S_T[i], w[i] * S.S_P[i]
        if x < 1e-3
            # j₂ = x²/15 at the origin, where every ℓ > 2 vanishes
            for l in 1:nℓ
                B.ℓs[l] == 2 && (tT[l] += sT / 15; tE[l] += sP / 5; tB[l] += 2sP * x / 15)
            end
            continue
        end
        top = sorted ? searchsortedlast(B.ℓs, _bessel_reach(_value(x))) : nℓ
        cT, e0, e1, eL = sT / x^2, sP * (1 / x^2 - 1) / 2, sP / 2x, sP / 4x^2
        b0, b1 = sP / x, sP / 2
        if x < 1
            # the operators divide by x², so no interpolation here
            _spherical_bessels!(near, x)
            for l in 1:nℓ
                ℓ = B.ℓs[l]
                ℓ + 2 > length(near) && continue
                j = near[ℓ+1]
                jp = ℓ / x * j - near[ℓ+2]
                tT[l] += cT * j
                tE[l] += (e0 + LL[l] * eL) * j + e1 * jp
                tB[l] += b0 * j + b1 * jp
            end
            continue
        end
        far || continue
        t = x / dx
        n = floor(Int, t) + 1
        n >= nx && continue
        w0, w1, d0, d1 = _hermite(t - (n - 1))
        d0, d1 = dx * d0, dx * d1
        @simd ivdep for l in 1:top
            j = w0 * B.j[l, n] + w1 * B.j[l, n+1] + d0 * B.jp[l, n] + d1 * B.jp[l, n+1]
            jp = w0 * B.jp[l, n] + w1 * B.jp[l, n+1] + d0 * B.jpp[l, n] + d1 * B.jpp[l, n+1]
            tT[l] += cT * j
            tE[l] += (e0 + LL[l] * eL) * j + e1 * jp
            tB[l] += b0 * j + b1 * jp
        end
    end
    tT .*= _tensor_T_prefactor.(B.ℓs)
    tT, tE, tB
end
_tensor_T_prefactor(ℓ) = sqrt(3 / 8 * (ℓ + 2) * (ℓ + 1) * ℓ * (ℓ - 1))

"The x ≥ 1 part of `_project_tensor` for all modes at once, on a KernelAbstractions backend."
_project_tensor_far(backend, args...) = throw(ArgumentError(
    "load KernelAbstractions and a GPU package to use backend = $backend"))

"Exact curved-FRW tensor temperature/E/B radial functions for all requested l."
function _curved_tensor_radials(K, k, q, elllist, distance)
    T, E, Bm = ntuple(_ -> zeros(typeof(K * k * distance), length(elllist)), 3)
    if distance <= 0 || q * distance < 1e-8
        for (i, ell) in enumerate(elllist)
            if ell == 2
                T[i], E[i], Bm[i] = 0.2, 0.2, 0.0
            end
        end
        return T, E, Bm
    end

    Phi, dPhi, d2Phi = _hyperspherical_bessels(K, q, maximum(elllist), distance)
    cscgen = 1 / (k * _sinK(K, distance))
    cotgen = _cotK(K, distance) / k
    k2 = k^2
    sminus = sqrt(1 - K / k2)
    splus = sqrt(1 + 2K / k2)
    sb = sqrt(1 + 3K / k2)

    for (i, ell) in enumerate(elllist)
        # A closed mode with beta<=ell has no such angular multipole.
        if _closed(K) && ell >= round(Int, _mode_number(K, q))
            continue
        end
        phi = Phi[ell+1]; dphi = dPhi[ell+1]; d2phi = d2Phi[ell+1]
        T[i] = sqrt(3 / 8 * (ell + 2) * (ell + 1) * ell * (ell - 1)) /
            (splus * sminus) * cscgen^2 * phi
        E[i] = (d2phi / k2 + 4cotgen * dphi / k -
            (1 + 4K / k2 - 2cotgen^2) * phi) / (4splus * sminus)
        Bm[i] = sb / (2sminus * splus) * (dphi / k + 2cotgen * phi)
    end
    T, E, Bm
end

"Project one curved tensor source without any flat-Bessel substitution."
function _project_tensor_curved(S, ℓs, K, k, q, η0)
    R = typeof(K * k * η0 * S.S_T[1])
    TT, EE, BB = zeros(R, length(ℓs)), zeros(R, length(ℓs)), zeros(R, length(ℓs))
    s₋, s₊, sb = sqrt(1 - K / k^2), sqrt(1 + 2K / k^2), sqrt(1 + 3K / k^2)
    χ = [max(η0 - η, 1e-5 / q) for η in S.η]
    w = _trapezoid_weights(S.η)
    # The operators of `_curved_tensor_radials`, with Φ″ from the radial equation.
    t, e0, e2, e1, b0, b1 = ntuple(_ -> zeros(R, length(χ)), 6)
    cot = [_cotK(K, x) for x in χ]
    for i in eachindex(χ)
        csc2 = 1 / (k * _sinK(K, χ[i]))^2
        t[i] = w[i] * S.S_T[i] * csc2 / (s₊ * s₋)
        P = w[i] * S.S_P[i] / (2s₊ * s₋)
        e0[i] = P / 2 * ((K - q^2) / k^2 - 1 - 4K / k^2 + 2 * (cot[i] / k)^2)
        e2[i] = P / 2 * csc2
        e1[i] = P * cot[i] / k^2
        b0[i] = P * sb * 2cot[i] / k
        b1[i] = P * sb / k
    end
    _sweep_radials!(K, q, ℓs, χ) do j, ℓ, r, nodes, Φ, Φ₋
        x = y = z = zero(R)
        @inbounds @simd for m in eachindex(nodes)
            i = nodes[m]
            dΦ = r * Φ₋[m] - (ℓ + 1) * cot[i] * Φ[m]
            x += t[i] * Φ[m]
            y += (e0[i] + ℓ * (ℓ + 1) * e2[i]) * Φ[m] + e1[i] * dΦ
            z += b0[i] * Φ[m] + b1[i] * dΦ
        end
        TT[j] = x * sqrt(3 / 8 * (ℓ + 2) * (ℓ + 1) * ℓ * (ℓ - 1))
        EE[j], BB[j] = y, z
    end
    TT, EE, BB
end

struct TensorCMBSpectra{T<:Real}
    ℓ::Vector{Int}
    TT::Vector{T}
    EE::Vector{T}
    BB::Vector{T}
    TE::Vector{T}
end

function D_ℓ(s::TensorCMBSpectra, which::Symbol=:BB)
    C = which === :TT ? s.TT : which === :EE ? s.EE : which === :BB ? s.BB :
        which === :TE ? s.TE : throw(ArgumentError("tensor spectrum must be :TT, :EE, :BB, or :TE"))
    [ℓ * (ℓ + 1) * C[i] / (2π) for (i, ℓ) in enumerate(s.ℓ)]
end

const _TENSOR_PHASE_STEP = 1.2

"""
ln a of the time nodes of the tensor line of sight: steps of 0.003 in ln a, shortened late to
`_TENSOR_PHASE_STEP`/kmax in conformal time. The gravitational wave and the radial function each
turn with phase kη, so their product is sampled as long as kΔη stays below π.
"""
function _tensor_time_grid(bg, kmax, refine)
    x = range(log(_SOURCE_A_MIN), 0.0; length=8001)
    rate = [hypot(1 / 0.003, kmax / _TENSOR_PHASE_STEP / _value(bg.ℋ(t))) for t in x]
    n = cumsum(vcat(0.0, (rate[2:end] .+ rate[1:end-1]) .* step(x) ./ 2))
    # invert n(x), whose derivative is `rate`, by cubic Hermite interpolation
    xs = map(range(0.0, n[end]; length=ceil(Int, refine * n[end]))) do m
        i = clamp(searchsortedlast(n, m), 1, length(n) - 1)
        w0, w1, d0, d1 = _hermite((m - n[i]) / (n[i+1] - n[i]))
        w0 * x[i] + w1 * x[i+1] + (n[i+1] - n[i]) * (d0 / rate[i] + d1 / rate[i+1])
    end
    xs[1], xs[end] = log(_SOURCE_A_MIN), 0.0
    xs
end

"The primordial power of gravitational waves, as a function of k."
function _tensor_primordial(c, r, n_t)
    if r === nothing && c.primordial isa InflatonSpectrum
        n_t === nothing || throw(ArgumentError("the potential fixes the tilt n_t as well: give r together with n_t to replace both"))
        return k -> tensor_power(c.primordial, k)
    end
    r = something(r, 0.01)
    r >= 0 || throw(ArgumentError("tensor-to-scalar ratio r must be nonnegative"))
    A, tilt = r * primordial_power(c, c.k_pivot), something(n_t, -r / 8)
    k -> A * (k / c.k_pivot)^tilt
end

"""
    tensor_cmb_spectra(c, rec; r, n_t, ...)

Primordial tensor CMB spectra. `backend` moves the projection to a GPU, as in
[`cmb_spectra`](@ref), for flat space. `r` is the tensor-to-scalar ratio at `k_pivot`, and
the tilt is ``n_t = -r/8``, the relation of a single field, unless given. Without `r`, a cosmology whose scalar spectrum comes from
[`inflaton_spectrum`](@ref) uses the gravitational waves of the same potential, and any other has r = 0.01. `mg` is modified gravity from [`stable_basis_solve`](@ref). The returned spectra are raw C_l in μK² and include primordial
tensor TT, EE, BB, and TE (not lensing-generated scalar BB).
"""
function tensor_cmb_spectra(c::Cosmology, rec::RecombinationSolution;
    r=nothing, n_t=nothing, lmax=300, nk=nothing, kmax=nothing, ℓs=nothing,
    lmax_γ=35, lmax_ν=20, lmax_m=12, nq=10, refine_η=1.0, backend=nothing,
    mg::Union{Nothing,HorndeskiFunctions}=nothing)

    power_t = _tensor_primordial(c, r, n_t)
    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    # The E and B radial functions do not decay at large x (E → -j/2, B → j′/2), so EE and BB
    # collect power from k far above ℓ/η₀, up to where h′ at recombination has died.
    kmax === nothing && (kmax = max(8lmax / _value(η0), 0.1))
    kmax = _value(kmax)              # the grids carry no derivatives
    K = spatial_curvature_K(c)
    backend === nothing || iszero(K) || throw(ArgumentError("the GPU projection is for flat space only"))
    ks, qs, dk = _mode_grid(K, 3, η0, nk, kmax)
    ℓlist = _multipoles(ℓs, lmax)
    _check_reach(kmax, η0, ℓlist)
    B = iszero(K) ? TensorBesselTable(ℓlist, 1.02 * kmax * _value(η0)) : nothing
    ΔT = zeros(typeof(η0 * bg.κ̇(0.0) * K * _mg_one(mg)), length(ℓlist), length(ks))
    ΔE, ΔB = similar(ΔT), similar(ΔT)
    xs = _tensor_time_grid(bg, kmax, refine_η)
    sources = backend === nothing ? nothing : ntuple(_ -> similar(ΔT, length(xs), length(ks)), 2)
    _with_serial_blas() do
        Threads.@threads :greedy for j in reverse(eachindex(ks))
            p = solve_tensor_perturbations(c, bg, ks[j]; lmax_γ, lmax_ν, lmax_m, nq, mg, saveat=xs)
            S = tensor_source_function(bg, p; xs)
            if backend !== nothing
                sources[1][:, j] .= S.S_T
                sources[2][:, j] .= S.S_P
            end
            tT, tE, tB = iszero(K) ? _project_tensor(S, B, η0; far=backend === nothing) :
                         _project_tensor_curved(S, ℓlist, K, ks[j], qs[j], η0)
            ΔT[:, j] .= tT
            ΔE[:, j] .= tE
            ΔB[:, j] .= tB
        end
    end
    if backend !== nothing
        η = [bg.η(x) * one(bg.κ̇(x)) for x in xs]
        for (Δ, far) in zip((ΔT, ΔE, ΔB), _project_tensor_far(backend, η, sources..., B, ks, η0))
            Δ .+= far
        end
    end

    w = [4π * power_t(k) / k for k in ks] .* dk .* (c.Tcmb * 1e6)^2
    TT, EE, BB, TE = _k_integral(w, ΔT, ΔT), _k_integral(w, ΔE, ΔE), _k_integral(w, ΔB, ΔB), _k_integral(w, ΔT, ΔE)
    TensorCMBSpectra(ℓlist, TT, EE, BB, TE)
end
