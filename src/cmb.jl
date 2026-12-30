"""
CMB angular power spectra by line-of-sight integration.

The direct approach -- evolve the photon hierarchy up to ℓ = 2000 and read off the
multipoles today -- is hopeless: it needs thousands of coupled equations per mode.
Seljak & Zaldarriaga (1996) observed that the ℓ-dependence can be factored out of
the dynamics entirely. Everything that *sources* anisotropy happens at
recombination and is confined to ℓ ≤ 2; the projection of that source onto today's
sky is pure geometry, carried by a spherical Bessel function:

    Θ_ℓ(k) = ∫₀^{η₀} dη  S(k, η)  j_ℓ(k(η₀ - η))

So we evolve only a short hierarchy, build the source S once, and project. The cost
drops by orders of magnitude, which is what made CMB parameter estimation possible.

The source function has four pieces, each a distinct physical effect:

    S = g·(Θ₀ + ψ + Π/4)              intrinsic temperature + Sachs-Wolfe
      + e^{-τ}·(φ' + ψ')              integrated Sachs-Wolfe
      - (1/k)·d(g·v_b)/dη             Doppler, from the baryon velocity
      + (3/4k²)·d²(g·Π)/dη²           polarization quadrupole

with the visibility g = κ̇e^{-τ} confining the first, third and fourth to the last
scattering surface. The second is not: e^{-τ} is order unity all the way to us, so
any late-time evolution of the potentials contributes -- which in a Λ universe they
do, and that is the late ISW effect.
"""

using SpecialFunctions: sphericalbesselj
using Interpolations: cubic_spline_interpolation, linear_interpolation, Line
using QuadGK: quadgk

const _SOURCE_A_MIN = 1e-5      # sources are tabulated from here to today

"""
    SourceFunction

The line-of-sight sources for one mode k, tabulated on a conformal-time grid.
`S_T` is the temperature source, `S_E` the polarization source (which is just the
visibility-weighted quadrupole, g·Π).
"""
struct SourceFunction
    k::Float64
    η::Vector{Float64}
    S_T::Vector{Float64}
    S_E::Vector{Float64}
    S_L::Vector{Float64}   # lensing-potential source -W(χ)(φ+ψ); empty if unused
end

SourceFunction(k, η, S_T, S_E) = SourceFunction(k, η, S_T, S_E, Float64[])

"""
    source_function(c, bg, p; nη = 4000)

Build S_T and S_E for the solved mode `p`.

The derivatives d(g v_b)/dη and d²(g Π)/dη² are taken numerically on the grid.
That is safe here because g v_b and g Π are smooth and *compactly supported* --
the visibility function kills them away from last scattering -- so there is no
cancellation to amplify and no tail to lose.
"""
function source_function(c::Cosmology, bg::BackgroundCache, p::PerturbationSolution;
    a_min=_SOURCE_A_MIN, nη=4000, sw=1.0, isw=1.0, dop=1.0, pol=1.0, Wlens=nothing)

    k = p.k
    L = _layout(p)
    rec = p.rec

    # Grid uniform in ln a. The visibility is ~20 Mpc wide in η and sits at
    # η ≈ 280 Mpc, and this grid resolves it with tens of points.
    xs = range(log(a_min), 0.0; length=nη)
    ηs = [bg.η(x) for x in xs]
    η0 = bg.η(0.0)

    gs = zeros(nη)       # visibility g = κ̇ e^{-τ}
    e_τ = zeros(nη)      # e^{-τ}
    gvb = zeros(nη)      # g · v_b
    gΠ = zeros(nη)      # g · Π
    ST0 = zeros(nη)      # the non-derivative part of S_T
    φψ = zeros(nη)       # φ + ψ, for the ISW term
    metric = _metric_evaluator(p)
    u = zeros(L.n)

    for (i, x) in enumerate(xs)
        a = exp(x)
        z = redshift(a)
        p.sol(u, x)

        κ̇ = bg.κ̇(x)
        τ = optical_depth(rec, z)
        eτ = exp(-τ)
        g = κ̇ * eτ

        Θ0 = u[L.iγ] / 4
        Θ2 = u[L.iγ+2] / 4
        ΘP0 = u[L.iG] / 4
        ΘP2 = u[L.iG+2] / 4
        Π = Θ2 + ΘP0 + ΘP2

        v_b = u[4] / k                      # v_b = θ_b / k

        φ, ψ, _ = metric(u, x)
        φψ[i] = φ + ψ
        # ψ' follows from φ' and the (slowly varying) anisotropic stress; taking
        # it numerically below is simpler and accurate enough for the ISW term,
        # which is a smooth, small contribution.

        gs[i] = g
        e_τ[i] = eτ
        gvb[i] = g * v_b
        gΠ[i] = g * Π
        ST0[i] = g * (Θ0 + ψ + Π / 4)
    end

    d_gvb = _ddη(gvb, ηs)
    d2_gΠ = _ddη(_ddη(gΠ, ηs), ηs)
    d_φψ = _ddη(φψ, ηs)

    S_T = similar(ηs)
    for i in eachindex(ηs)
        # Each term is a distinct physical effect, and each carries a weight so
        # it can be switched off and its contribution seen in isolation:
        #
        #   sw   g·(Θ₀ + ψ + Π/4)      intrinsic temperature + Sachs-Wolfe
        #   isw  e^{-τ}·(φ' + ψ')      integrated Sachs-Wolfe
        #   dop  (1/k)·d(g·v_b)/dη     Doppler, from the baryon velocity
        #   pol  (3/4k²)·d²(g·Π)/dη²   polarization quadrupole
        #
        # The Doppler sign is +, given v_b = θ_b/k. Callin (2006) writes a minus,
        # but with the opposite velocity convention. It matters enormously and
        # fails quietly: with the sign flipped the acoustic *peaks* still land in
        # the right places (they are set by the geometry, not the interference),
        # while the troughs -- which the Doppler term fills, being π/2 out of
        # phase with the density -- come out up to 4x too deep. The spectrum looks
        # plausible and is wrong.
        S_T[i] = sw * ST0[i] + isw * e_τ[i] * d_φψ[i] +
                 dop * d_gvb[i] / k + pol * 3 * d2_gΠ[i] / (4k^2)
    end
    # The E-mode source is just g·Π. Its ℓ-dependent geometric prefactor belongs
    # at projection time, not here.
    S_E = gΠ

    S_L = Wlens === nothing ? Float64[] :
          [-Wlens(ηs[i]) * φψ[i] for i in 1:nη]

    SourceFunction(k, collect(ηs), S_T, S_E, S_L)
end

"Central-difference derivative of `y` with respect to a non-uniform grid `x`."
function _ddη(y, x)
    n = length(y)
    d = similar(y)
    @inbounds for i in 2:(n-1)
        h1 = x[i] - x[i-1]
        h2 = x[i+1] - x[i]
        d[i] = (y[i+1] - y[i-1]) / (h1 + h2)
    end
    d[1] = (y[2] - y[1]) / (x[2] - x[1])
    d[n] = (y[n] - y[n-1]) / (x[n] - x[n-1])
    d
end

# --- Projection --------------------------------------------------------------

"""
    BesselTable

Precomputed j_ℓ(x) and j_ℓ′(x) on a uniform x grid, one row per ℓ.

The projection integral evaluates j_ℓ at every (ℓ, k, η) triple, which for a real
spectrum is order 1e9 calls -- far too many to compute from scratch. The table is read
by cubic Hermite interpolation, whose error is dx⁴/384 ≈ 1e-6 at the default spacing.
(Linear interpolation on the same nodes is off by dx²/8 ≈ 3e-3 at every extremum, always
towards zero, and lowered C_ℓ by 0.3%.)
"""
struct BesselTable
    ℓs::Vector{Int}
    xmax::Float64
    dx::Float64
    tab::Matrix{Float64}    # j_ℓ  at [iℓ, ix]
    dtab::Matrix{Float64}   # dx·j_ℓ′ at [iℓ, ix]
end

function BesselTable(ℓs::AbstractVector{<:Integer}, xmax; dx=0.15)
    nx = ceil(Int, xmax / dx) + 2
    tab = zeros(length(ℓs), nx)
    dtab = zeros(length(ℓs), nx)
    Threads.@threads for i in eachindex(ℓs)
        ℓ = ℓs[i]
        tab[i, 1] = ℓ == 0 ? 1.0 : 0.0
        dtab[i, 1] = ℓ == 1 ? dx / 3 : 0.0
        for j in 2:nx
            x = (j - 1) * dx
            tab[i, j] = sphericalbesselj(ℓ, x)
            dtab[i, j] = dx * (ℓ / x * tab[i, j] - sphericalbesselj(ℓ + 1, x))
        end
    end
    BesselTable(collect(Int, ℓs), xmax, dx, tab, dtab)
end

"Cubic Hermite weights for (f₀, f₁, h f₀′, h f₁′) at fraction `t` of a cell."
@inline _hermite(t) = ((1 + 2t) * (1 - t)^2, t^2 * (3 - 2t), t * (1 - t)^2, -t^2 * (1 - t))

@inline function (B::BesselTable)(iℓ::Int, x::Float64)
    x < 0 && return 0.0
    t = x / B.dx
    j = floor(Int, t) + 1
    j >= size(B.tab, 2) && return 0.0
    w0, w1, d0, d1 = _hermite(t - (j - 1))
    @inbounds w0 * B.tab[iℓ, j] + w1 * B.tab[iℓ, j+1] +
              d0 * B.dtab[iℓ, j] + d1 * B.dtab[iℓ, j+1]
end

# The three flat projections, all of the form Θ_ℓ(k) = ∫ dη S(η) R_ℓ(k(η₀-η)):
#
#   temperature   S_T,  R = j_ℓ(x)
#   E modes       g·Π,  R = (3/4)·√[(ℓ+2)!/(ℓ-2)!] · j_ℓ(x)/x²
#   lensing       S_L,  R = j_ℓ(x)
#
# The 1/x² is why E-modes are sourced only by the *quadrupole* and vanish for a pure
# monopole -- Thomson scattering polarizes only when the incident radiation is
# anisotropic at ℓ = 2.

_E_prefactor(ℓ) = ℓ < 2 ? 0.0 : 0.75 * sqrt(float((ℓ + 2) * (ℓ + 1) * ℓ * (ℓ - 1)))

"Trapezoid weights of a non-uniform grid."
function _trapezoid_weights(x)
    w = zeros(length(x))
    for i in 1:(length(x)-1)
        h = (x[i+1] - x[i]) / 2
        w[i] += h
        w[i+1] += h
    end
    w
end

"""
Source tables for all solved modes, `[iη, ik]`, plus the rule that reads them at the
projection wavenumbers: mode `j` is Σ_m weight[m, j]·S[:, index[m, j]].
"""
struct ProjectionSources
    η::Vector{Float64}
    T::Matrix{Float64}
    E::Matrix{Float64}
    L::Matrix{Float64}          # no columns unless lensing is requested
    index::Matrix{Int32}
    weight::Matrix{Float64}
end

"Lagrange weights that read samples at `xs` off at `x`, through the nearest four nodes."
function _lagrange4(xs, x)
    n = length(xs)
    i0 = clamp(searchsortedlast(xs, x) - 1, 1, n - 3)
    idx = ntuple(m -> i0 + m - 1, 4)
    w = ntuple(4) do m
        prod(q == m ? 1.0 : (x - xs[idx[q]]) / (xs[idx[m]] - xs[idx[q]]) for q in 1:4)
    end
    idx, w
end

function _reading_rule(ks_solve, ks)
    ks_solve == ks && return reshape(Int32.(eachindex(ks)), 1, :), ones(1, length(ks))
    index = zeros(Int32, 4, length(ks))
    weight = zeros(4, length(ks))
    for (j, k) in enumerate(ks)
        idx, w = _lagrange4(ks_solve, k)
        index[:, j] .= idx
        weight[:, j] .= w
    end
    index, weight
end

"""
    _project_flat(backend, src, B, ks, η0) -> (ΘT, ΘE, ΘL)

Project every source onto every multipole, `[iℓ, ik]`. `backend = nothing` runs on the
CPU threads. The KernelAbstractions extension adds a method for GPU backends that does
the same sums.
"""
function _project_flat(::Nothing, src::ProjectionSources, B::BesselTable, ks, η0)
    nℓ, nη, nk = length(B.ℓs), length(src.η), length(ks)
    lens = size(src.L, 2) > 0
    ΘT, ΘE = zeros(nℓ, nk), zeros(nℓ, nk)
    ΘL = zeros(lens ? nℓ : 0, lens ? nk : 0)
    wη = _trapezoid_weights(src.η)
    pE = _E_prefactor.(B.ℓs)
    nx = size(B.tab, 2)
    Threads.@threads for j in 1:nk
        k = ks[j]
        tT, tE, tL = zeros(nℓ), zeros(nℓ), zeros(nℓ)
        @inbounds for i in 1:nη
            x = k * (η0 - src.η[i])
            x < 0 && continue
            t = x / B.dx
            n = floor(Int, t) + 1
            n >= nx && continue
            sT = sE = sL = 0.0
            for m in axes(src.index, 1)
                q, w = src.index[m, j], src.weight[m, j]
                sT += w * src.T[i, q]
                sE += w * src.E[i, q]
                lens && (sL += w * src.L[i, q])
            end
            sT *= wη[i]
            sE = x < 1e-6 ? 0.0 : sE * wη[i] / x^2
            sL *= wη[i]
            w0, w1, d0, d1 = _hermite(t - (n - 1))
            @simd ivdep for l in 1:nℓ
                jl = w0 * B.tab[l, n] + w1 * B.tab[l, n+1] +
                     d0 * B.dtab[l, n] + d1 * B.dtab[l, n+1]
                tT[l] += sT * jl
                tE[l] += sE * jl
                tL[l] += sL * jl
            end
        end
        ΘT[:, j] .= tT
        ΘE[:, j] .= pE .* tE
        lens && (ΘL[:, j] .= tL)
    end
    ΘT, ΘE, ΘL
end

# Lowest wavenumber in units of 1/η₀. The quadrupole still collects 0.25% of its power from
# below kη₀ = 0.7.
const _K_MIN_ETA0 = 0.1

"""
Wavenumbers for the projection integrals. Θ_ℓ(k) oscillates with period 2π/η₀ ≈ 4.4e-4
/Mpc at every k, and an under-sampled grid aliases: it returns a plausible spectrum with
peaks in the wrong place. The default is linear at 1/12 of that period, going over to
logarithmic where that is finer. An integer `nk` gives 10% log and 90% linear points
split at k = 0.02 /Mpc.
"""
function _projection_k_grid(η0, kmax, nk)
    kmin = _K_MIN_ETA0 / η0
    if nk === nothing
        Δk, Δlnk = 2π / η0 / 12, 0.01
        k_split = min(Δk / Δlnk, kmax / 2)
        lo = exp.(range(log(kmin), log(k_split); length=ceil(Int, log(k_split / kmin) / Δlnk) + 1))
        return vcat(lo, range(k_split, kmax; length=ceil(Int, (kmax - k_split) / Δk) + 1)[2:end])
    end
    k_split = min(0.02, kmax / 2)
    n_lo = min(max(80, nk ÷ 10), nk - 2)
    Δk = (kmax - k_split) / (nk - n_lo)
    if Δk > 2π / η0 / 6
        @warn "cmb_spectra: nk is too small to resolve the oscillation of Θ_ℓ(k); omit it to use the automatic grid" Δk Δk_automatic = 2π / η0 / 12 nk maxlog = 1
    end
    vcat(exp.(range(log(kmin), log(k_split); length=n_lo)),
        range(k_split, kmax; length=nk - n_lo + 1)[2:end])
end

"""
    _solve_k_grid(bg, rec, kmax; n = nothing, k_cmb = kmax)

Wavenumbers at which the hierarchy is solved when the projection interpolates the sources.
The line-of-sight sources oscillate in k with two periods, and the spacing follows both:

* 2π/r_s ≈ 0.04 /Mpc, the acoustic oscillations at recombination;
* 2π/(η_reio - η_*) ≈ 0.0014 /Mpc, the quadrupole that free-streams from recombination
  to reionization. It is the whole source of the E-mode bump at ℓ < 30, which comes from
  k ≲ 100/η₀. A grid that knows only the first period gets that bump wrong by a factor of
  several while everything above ℓ = 30 looks fine.

Below the finer spacing the grid is logarithmic. Above `k_cmb` only the lensing potential
is needed. It is smooth there, and the grid is logarithmic again. `n` rescales the density
to a given number of modes.
"""
function _solve_k_grid(bg, rec, kmax; n=nothing, k_cmb=kmax)
    kmin = _K_MIN_ETA0 / bg.η(0.0)
    Δ_fine = 2π / bg.η(-log(7.0)) / 12
    Δ_acoustic = 2π / sound_horizon(rec.cosmo, z_star(rec)) / 20
    k_t = 150 / bg.η(0.0)
    density(lk) = begin
        k = exp(lk)
        k > 1.05k_cmb && return 1 / 0.075
        s = (1 + tanh((k - k_t) / (k_t / 4))) / 2
        1 / min(0.075, (Δ_fine + s * (Δ_acoustic - Δ_fine)) / k)
    end
    lk = range(log(kmin), log(kmax); length=20_000)
    N = _cumulative(density.(lk), step(lk))
    m = n === nothing ? ceil(Int, N[end]) + 1 : Int(n)
    m >= 4 || throw(ArgumentError("nk_solve must be at least 4"))
    targets = range(0.0, N[end]; length=m)
    ks = [exp(_interp_sorted(N, lk, t)) for t in targets]
    ks[1], ks[end] = kmin, kmax
    ks
end

function _interp_sorted(xs, ys, x)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    ys[i] + (x - xs[i]) / (xs[i+1] - xs[i]) * (ys[i+1] - ys[i])
end

"Solve the modes `ks_solve`, build their sources, and project them at `ks`."
function _flat_transfers(c, bg, ks_solve, ks, B; lmax_γ, lmax_ν, ic, mg=nothing,
    nη=4000, sw=1.0, isw=1.0, dop=1.0, pol=1.0, Wlens=nothing, backend=nothing)
    n = length(ks_solve)
    lens = Wlens !== nothing
    T, E = zeros(nη, n), zeros(nη, n)
    L = zeros(nη, lens ? n : 0)
    xs = range(log(_SOURCE_A_MIN), 0.0; length=nη)
    η = [bg.η(x) for x in xs]
    # High-k modes cost most and sit at the end of the grid, so hand modes out one by one.
    _with_serial_blas() do
        Threads.@threads :greedy for j in n:-1:1
            p = solve_perturbations(c, bg, ks_solve[j]; lmax_γ, lmax_ν, ic, mg, saveat=xs)
            S = source_function(c, bg, p; nη, sw, isw, dop, pol, Wlens)
            T[:, j] .= S.S_T
            E[:, j] .= S.S_E
            lens && (L[:, j] .= S.S_L)
        end
    end
    index, weight = _reading_rule(ks_solve, ks)
    _project_flat(backend, ProjectionSources(η, T, E, L, index, weight), B, ks, bg.η(0.0))
end

"Unintegrated scalar sources required by the non-flat radial operators."
function _curved_scalar_source(c, bg, p; a_min=1e-5, nη=4000, Wlens=nothing)
    k = p.k
    L = _layout(p)
    xs = range(log(a_min), 0.0; length=nη)
    etas = [bg.η(x) for x in xs]
    S0 = zeros(nη); S1 = similar(S0); S2 = similar(S0); SP = similar(S0)
    SL = Wlens === nothing ? Float64[] : zeros(nη)
    gtheta_b = zeros(nη)
    metric = _metric_evaluator(p)
    for (i, x) in enumerate(xs)
        a = exp(x)
        u = p.sol(x)
        z = redshift(a)
        etau = exp(-optical_depth(p.rec, z))
        g = bg.κ̇(x) * etau
        phi, psi, phidot = metric(u, x)
        Wlens === nothing || (SL[i] = -Wlens(etas[i]) * (phi + psi))
        P = (u[L.iγ+2] + u[L.iG] + u[L.iG+2]) / 8
        # Exact integration-by-parts form of the Newtonian-gauge temperature
        # source.  The direct form
        #   (e^-τ phi' + g Theta0, e^-τ k psi + g theta_b/k, g P)
        # is algebraically equivalent, but its high-k T0/T1 cancellation is
        # numerically ill-conditioned.  This is the stable form used in CLASS
        # perturbations.c; the boundary term vanishes because g theta_b is zero
        # both before visibility turns on and at the observer.
        S0[i] = g * (u[L.iγ] / 4 + phi) + 2etau * phidot
        S1[i] = etau * k * (psi - phi)
        S2[i] = g * P
        SP[i] = sqrt(6) * g * P
        gtheta_b[i] = g * u[4]
    end
    S0 .+= _ddη(gtheta_b, etas) ./ k^2
    (k=k, eta=collect(etas), S0=S0, S1=S1, S2=S2, SP=SP, SL=SL)
end

function _curved_scalar_radials(K, k, q, elllist, distance)
    R0 = zeros(length(elllist)); R1 = zeros(length(elllist))
    R2 = zeros(length(elllist)); RE = zeros(length(elllist))
    if distance <= 0 || sqrt(abs(K)) * distance < 1e-8
        R0[findall(==(0), elllist)] .= 1
        return R0, R1, R2, RE
    end
    rootK = sqrt(abs(K))
    sgnK = K > 0 ? 1 : -1
    chi = rootK * distance
    beta = q / rootK
    lmax = maximum(elllist)
    Phi, dPhi, d2Phi = _hyperspherical_bessels(sgnK, beta, lmax, chi)
    sinchi = _sinK(sgnK, chi)
    cscgen = rootK / (k * sinchi)
    rk = rootK / k
    s2 = _curvature_streaming(K, k, 2)
    for (i, ell) in enumerate(elllist)
        if sgnK == 1 && ell >= round(Int, beta)
            continue
        end
        phi = Phi[ell+1]
        R0[i] = phi
        R1[i] = rk * dPhi[ell+1]
        R2[i] = (3rk^2 * d2Phi[ell+1] + phi) / (2s2)
        if ell >= 2
            RE[i] = sqrt(3 / 8 * (ell + 2) * (ell + 1) * ell * (ell - 1)) /
                s2 * cscgen^2 * phi
        end
    end
    R0, R1, R2, RE
end

function _project_scalar_curved(S, elllist, K, k, q, eta0)
    # All three arrays are integration accumulators.  `similar(TT)` is
    # deliberately not used here: it returns uninitialised storage, so adding
    # the first quadrature panel would retain arbitrary heap contents.
    TT = zeros(length(elllist)); EE = zeros(length(elllist))
    LL = zeros(length(elllist))
    lens = hasproperty(S, :SL) && !isempty(S.SL)
    r00, r10, r20, re0 = _curved_scalar_radials(K, k, q, elllist, eta0 - S.eta[1])
    for i in 1:(length(S.eta)-1)
        r01, r11, r21, re1 = _curved_scalar_radials(K, k, q, elllist, eta0 - S.eta[i+1])
        deta = S.eta[i+1] - S.eta[i]
        @inbounds for j in eachindex(elllist)
            f0 = S.S0[i] * r00[j] + S.S1[i] * r10[j] + S.S2[i] * r20[j]
            f1 = S.S0[i+1] * r01[j] + S.S1[i+1] * r11[j] + S.S2[i+1] * r21[j]
            TT[j] += deta * (f0 + f1) / 2
            EE[j] += deta * (S.SP[i] * re0[j] + S.SP[i+1] * re1[j]) / 2
            # The lensing potential is a scalar on the sky: its radial
            # function is the plain hyperspherical Φ^ν_ℓ, same as the monopole.
            lens && (LL[j] += deta * (S.SL[i] * r00[j] + S.SL[i+1] * r01[j]) / 2)
        end
        r00, r10, r20, re0 = r01, r11, r21, re1
    end
    TT, EE, LL
end

function _scalar_mode_grid(K, nk, kmax)
    nk >= 12 || throw(ArgumentError("scalar spectra require nk >= 12"))
    if K < 0
        qmax2 = kmax^2 + K
        qmax2 > (5e-5)^2 || throw(ArgumentError("kmax does not reach the open scalar continuum"))
        qmax = sqrt(qmax2)
        qsplit = min(0.02, qmax / 2)
        nlo = min(max(8, nk ÷ 10), nk - 2)
        nhi = nk - nlo
        qs = vcat(exp.(range(log(5e-5), log(qsplit); length=nlo)),
            range(qsplit, qmax; length=nhi + 1)[2:end])
        return sqrt.(qs.^2 .- K), qs, false
    else
        rootK = sqrt(K)
        numax = max(3, floor(Int, sqrt(kmax^2 / K + 1)))
        nus = collect(3:numax)
        qs = rootK .* nus
        return sqrt.(qs.^2 .- K), qs, true
    end
end

# --- C_ℓ ---------------------------------------------------------------------

"""
    CMBSpectra

Angular power spectra. `TT`, `EE`, `TE` are `Vector`s indexed by ℓ from `ℓ_min`,
in μK² (raw C_ℓ, not ℓ(ℓ+1)C_ℓ/2π -- use [`D_ℓ`](@ref) for that).
"""
struct CMBSpectra
    ℓ::Vector{Int}
    TT::Vector{Float64}
    EE::Vector{Float64}
    TE::Vector{Float64}
    φφ::Vector{Float64}   # lensing potential C_ℓ^φφ (dimensionless); empty unless lensing=true
    Tφ::Vector{Float64}   # ISW-lensing cross C_ℓ^Tφ in μK; empty unless lensing=true
end

CMBSpectra(ℓ, TT, EE, TE) = CMBSpectra(ℓ, TT, EE, TE, Float64[], Float64[])

"""
    D_ℓ(spec, which = :TT)

ℓ(ℓ+1)C_ℓ/2π in μK² -- the form the CMB is conventionally plotted in, chosen
because a scale-invariant Sachs-Wolfe plateau is flat in it.
"""
function D_ℓ(s::CMBSpectra, which::Symbol=:TT)
    C = which === :TT ? s.TT : which === :EE ? s.EE : which === :TE ? s.TE :
        which === :φφ ? s.φφ : which === :Tφ ? s.Tφ :
        throw(ArgumentError("which must be :TT, :EE, :TE, :φφ or :Tφ"))
    [ℓ * (ℓ + 1) * C[i] / (2π) for (i, ℓ) in enumerate(s.ℓ)]
end

"""
    cmb_spectra(c, rec; lmax = 1500, nk = nothing, kmax = nothing, nk_solve = :auto)

Compute C_ℓ^TT, C_ℓ^EE and C_ℓ^TE.

    C_ℓ = 4π ∫ dln k  Δ²_ℛ(k)  Θ_ℓ(k)²

Two grids matter and both are easy to under-resolve:

* **k**. Θ_ℓ(k) oscillates with period ≈ 2π/η₀ ≈ 4.4e-4 /Mpc, so the k-grid must
  resolve *that*, not the smooth envelope. Under-sampling does not blur the
  spectrum, it aliases -- producing spurious wiggles that look like physics. The
  grid is therefore linear at high k, not logarithmic.
* **k_max**. A multipole ℓ is sourced by k ≈ ℓ/η₀, so k_max must reach beyond
  ℓ_max/η₀ or the highest multipoles are simply missing power.

The two scales of the problem get two grids. The fast oscillation belongs to the
*projection* Θ_ℓ(k) = ∫ dη S(k,η) j_ℓ(k(η₀−η)), which is cheap. The sources S(k,η) vary
more slowly in k and are what costs a Boltzmann solve, so the hierarchy is solved at ~300
wavenumbers and the sources are read off cubically at the ~10⁴ projection wavenumbers.

* `nk = nothing` spaces the projection grid at 1/12 of 2π/η₀. An integer forces the older
  grid with that many points.
* `nk_solve = :auto` chooses the solved modes from the periods of the sources (see
  `_solve_k_grid`). An integer rescales that grid to so many modes, and `nothing` solves
  every projection wavenumber. Against 700 solved modes the default changes C_ℓ by less
  than 0.1% at every ℓ ≤ 2500.

In curved space every mode is solved, and `nk` defaults to 3000.

`backend` moves the projection to a GPU. Load a GPU package and pass its
KernelAbstractions backend, for example

    using CUDA
    cmb_spectra(c, rec; backend = CUDABackend())

The sums are the same double-precision sums, so CPU and GPU agree to roundoff. The
Boltzmann solves stay on the CPU threads.
"""
function cmb_spectra(c::Cosmology, rec::RecombinationSolution;
    lmax=1500, nk=nothing, kmax=nothing, lmax_γ=25, lmax_ν=32,
    ℓs=nothing, nη=4000, sw=1.0, isw=1.0, dop=1.0, pol=1.0,
    lensing=false, lensing_kernel::Symbol=:lastscatter, ic::Symbol=:adiabatic,
    nk_solve=:auto, mg::Union{Nothing,HorndeskiFunctions}=nothing, backend=nothing)

    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    # Θ_ℓ(k) starts at k = ℓ/η₀ and has a tail above it. A margin proportional to ℓ alone
    # is too tight at small lmax, where Silk damping does not cut the tail: with 2.2·lmax
    # and lmax = 1100, C_1000 comes out 0.6% low.
    k_peaks = (1.5 * lmax + 2000) / η0
    # A lens at distance χ < η₀ contributes to C_ℓ^φφ at k ≈ ℓ/χ. Cut at the peaks,
    # C_ℓ^φφ comes out 9% low at ℓ = 150 for lmax = 400.
    kmax === nothing && (kmax = lensing ? max(0.4, 6 * lmax / η0) : k_peaks)
    k_cmb = lensing ? min(kmax, k_peaks) : kmax
    K = spatial_curvature_K(c)
    Wlens = lensing ? _lensing_kernel(c, bg, rec; kernel=lensing_kernel) : nothing

    if !iszero(K)
        (sw, isw, dop, pol) == (1.0, 1.0, 1.0, 1.0) || throw(ArgumentError(
            "effect switches are defined for the integrated flat source; curved spectra require all switches = 1"))
        ks, qs, discrete = _scalar_mode_grid(K, something(nk, 3000), kmax)
        ell_list = ℓs === nothing ? _default_ℓs(lmax) : collect(Int.(ℓs))
        nells = length(ell_list)
        ThetaT = zeros(nells, length(ks)); ThetaE = similar(ThetaT)
        ThetaL = zeros(nells, length(ks))
        Threads.@threads for j in eachindex(ks)
            p = solve_perturbations(c, bg, ks[j]; lmax_γ, lmax_ν, ic)
            S = _curved_scalar_source(c, bg, p; nη, Wlens)
            t, e, lphi = _project_scalar_curved(S, ell_list, K, ks[j], qs[j], η0)
            ThetaT[:, j] .= t; ThetaE[:, j] .= e; ThetaL[:, j] .= lphi
        end
        temp2 = (c.Tcmb * 1e6)^2
        TT = zeros(nells); EE = similar(TT); TE = similar(TT)
        φφ = lensing ? zeros(nells) : Float64[]
        Tφ = lensing ? zeros(nells) : Float64[]
        for i in eachindex(ell_list)
            if discrete
                weight(j) = qs[j] * sqrt(K) / ks[j]^2
                TT[i] = 4pi * sum(j -> primordial_power(c, ks[j]) * ThetaT[i,j]^2 * weight(j), eachindex(ks)) * temp2
                EE[i] = 4pi * sum(j -> primordial_power(c, ks[j]) * ThetaE[i,j]^2 * weight(j), eachindex(ks)) * temp2
                TE[i] = 4pi * sum(j -> primordial_power(c, ks[j]) * ThetaT[i,j] * ThetaE[i,j] * weight(j), eachindex(ks)) * temp2
                if lensing
                    φφ[i] = 4pi * sum(j -> primordial_power(c, ks[j]) * ThetaL[i,j]^2 * weight(j), eachindex(ks))
                    Tφ[i] = 4pi * sum(j -> primordial_power(c, ks[j]) * ThetaT[i,j] * ThetaL[i,j] * weight(j), eachindex(ks)) * sqrt(temp2)
                end
            else
                TT[i] = 4pi * _trapz(j -> primordial_power(c, ks[j]) * ThetaT[i,j]^2 / ks[j], ks) * temp2
                EE[i] = 4pi * _trapz(j -> primordial_power(c, ks[j]) * ThetaE[i,j]^2 / ks[j], ks) * temp2
                TE[i] = 4pi * _trapz(j -> primordial_power(c, ks[j]) * ThetaT[i,j] * ThetaE[i,j] / ks[j], ks) * temp2
                if lensing
                    φφ[i] = 4pi * _trapz(j -> primordial_power(c, ks[j]) * ThetaL[i,j]^2 / ks[j], ks)
                    Tφ[i] = 4pi * _trapz(j -> primordial_power(c, ks[j]) * ThetaT[i,j] * ThetaL[i,j] / ks[j], ks) * sqrt(temp2)
                end
            end
        end
        return CMBSpectra(ell_list, TT, EE, TE, φφ, Tφ)
    end

    ks = _projection_k_grid(η0, kmax, nk)

    ℓ_list = ℓs === nothing ? _default_ℓs(lmax) : ℓs
    B = BesselTable(ℓ_list, kmax * η0 * 1.02)
    nℓ = length(ℓ_list)

    ks_solve = nk_solve === nothing ? ks :
               _solve_k_grid(bg, rec, kmax; n=nk_solve === :auto ? nothing : nk_solve, k_cmb)
    ΘT, ΘE, ΘL = _flat_transfers(c, bg, ks_solve, ks, B; lmax_γ, lmax_ν, ic, mg, nη,
        sw, isw, dop, pol, Wlens, backend)

    Tcmb_μK = c.Tcmb * 1e6
    # Trapezoid weights of ∫ dk/k 𝒫(k). Past k_cmb the temperature and polarization
    # sources are not resolved (nor needed).
    𝒫 = [primordial_power(c, k) / k for k in ks]
    w = 4π .* 𝒫 .* _trapz_weights(ks)
    n_cmb = searchsortedlast(ks, k_cmb)
    w_cmb = 4π .* 𝒫[1:n_cmb] .* _trapz_weights(ks[1:n_cmb])
    TT = _k_integral(w_cmb, ΘT, ΘT) .* Tcmb_μK^2
    EE = _k_integral(w_cmb, ΘE, ΘE) .* Tcmb_μK^2
    TE = _k_integral(w_cmb, ΘT, ΘE) .* Tcmb_μK^2
    φφ = lensing ? _k_integral(w, ΘL, ΘL) : Float64[]
    Tφ = lensing ? _k_integral(w_cmb, ΘT, ΘL) .* Tcmb_μK : Float64[]

    CMBSpectra(ℓ_list, TT, EE, TE, φφ, Tφ)
end

"Weights of the trapezoid rule on the nodes `x`."
function _trapz_weights(x)
    n = length(x)
    [(x[min(j + 1, n)] - x[max(j - 1, 1)]) / 2 for j in 1:n]
end

"Σ_j w[j] A[i,j] B[i,j] for every row i, over the columns that `w` covers."
function _k_integral(w::Vector{Float64}, A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64})
    out = zeros(size(A, 1))
    @inbounds for j in eachindex(w)
        @simd for i in eachindex(out)
            out[i] += w[j] * A[i, j] * B[i, j]
        end
    end
    out
end

"Trapezoid over the k-grid, with f given as a function of index."
function _trapz(f, ks)
    acc = 0.0
    @inbounds for j in 1:(length(ks)-1)
        acc += 0.5 * (f(j) + f(j + 1)) * (ks[j+1] - ks[j])
    end
    acc
end

# --- Correlated adiabatic + isocurvature spectra ----------------------------

"""
    PrimordialMatrix(modes; amp, tilt, k_pivot = 0.05)

Primordial cross-power specification for a set of scalar `modes` (any of
`:adiabatic`, `:cdi`, `:bi`, `:nid`, `:niv`). `amp` and `tilt` are symmetric
`n×n` matrices over `modes`; the dimensionless cross power of modes `i,j` is

    𝒫_ij(k) = amp[i,j] · (k/k_pivot)^(tilt[i,j] − 1),

so the diagonal holds each mode's auto-amplitude and tilt (the adiabatic entry is
just `A_s`, `n_s`) and the off-diagonal holds the cross-correlations. The total
harmonic spectrum sums every ordered pair,

    C_ℓ^XY = 4π Σ_ij ∫ dk/k 𝒫_ij(k) Θ_ℓ^{X,i}(k) Θ_ℓ^{Y,j}(k).

`amp` should be positive semi-definite for a physical spectrum; this is not
enforced (an unphysical matrix simply yields C_ℓ that can go negative).
"""
struct PrimordialMatrix
    modes::Vector{Symbol}
    amp::Matrix{Float64}
    tilt::Matrix{Float64}
    k_pivot::Float64
end

function PrimordialMatrix(modes::AbstractVector{Symbol};
    amp::AbstractMatrix, tilt::AbstractMatrix, k_pivot=0.05)
    n = length(modes)
    size(amp) == (n, n) || throw(ArgumentError("amp must be $(n)×$(n)"))
    size(tilt) == (n, n) || throw(ArgumentError("tilt must be $(n)×$(n)"))
    PrimordialMatrix(collect(Symbol, modes), Matrix{Float64}(amp),
        Matrix{Float64}(tilt), Float64(k_pivot))
end

@inline _prim_cross(pm::PrimordialMatrix, a, b, k) =
    pm.amp[a, b] * (k / pm.k_pivot)^(pm.tilt[a, b] - 1)

"""
    cmb_spectra(c, rec, prim::PrimordialMatrix; kwargs...)

Correlated scalar CMB spectra for a mixture of adiabatic and isocurvature modes,
combined through the primordial matrix `prim` (see [`PrimordialMatrix`](@ref)).
Each mode is evolved with its own initial condition, projected to transfer
functions Θ_ℓ^{T,i}, Θ_ℓ^{E,i}, and summed over all mode pairs. Flat geometry
only. Returns a [`CMBSpectra`](@ref) (φφ/Tφ empty).

Passing `PrimordialMatrix([:adiabatic]; amp=[A_s;;], tilt=[n_s;;])` reproduces the
ordinary adiabatic `cmb_spectra`.
"""
function cmb_spectra(c::Cosmology, rec::RecombinationSolution, prim::PrimordialMatrix;
    lmax=2500, nk=nothing, nk_solve=:auto, kmax=nothing, lmax_γ=25, lmax_ν=32,
    ℓs=nothing, nη=4000,
    backend=nothing)

    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    K = spatial_curvature_K(c)
    iszero(K) || throw(ArgumentError(
        "correlated isocurvature spectra are implemented for flat geometry only"))
    kmax === nothing && (kmax = (1.5 * lmax + 2000) / η0)

    ks = _projection_k_grid(η0, kmax, nk)

    ℓ_list = ℓs === nothing ? _default_ℓs(lmax) : ℓs
    B = BesselTable(ℓ_list, kmax * η0 * 1.02)
    nℓ = length(ℓ_list)
    nm = length(prim.modes)

    # Per-mode transfer functions on the shared (ℓ, k) grid.
    ks_solve = nk_solve === nothing ? ks :
               _solve_k_grid(bg, rec, kmax; n=nk_solve === :auto ? nothing : nk_solve)
    transfers = [_flat_transfers(c, bg, ks_solve, ks, B; lmax_γ, lmax_ν, ic=mode, nη, backend)
                 for mode in prim.modes]
    ΘT = first.(transfers)
    ΘE = getindex.(transfers, 2)

    Tcmb_μK = c.Tcmb * 1e6
    TT = zeros(nℓ)
    EE = zeros(nℓ)
    TE = zeros(nℓ)
    for i in 1:nℓ
        for a in 1:nm, b in 1:nm
            fT(j) = _prim_cross(prim, a, b, ks[j]) * ΘT[a][i, j] * ΘT[b][i, j] / ks[j]
            fE(j) = _prim_cross(prim, a, b, ks[j]) * ΘE[a][i, j] * ΘE[b][i, j] / ks[j]
            fX(j) = _prim_cross(prim, a, b, ks[j]) * ΘT[a][i, j] * ΘE[b][i, j] / ks[j]
            TT[i] += 4π * _trapz(fT, ks) * Tcmb_μK^2
            EE[i] += 4π * _trapz(fE, ks) * Tcmb_μK^2
            TE[i] += 4π * _trapz(fX, ks) * Tcmb_μK^2
        end
    end
    CMBSpectra(ℓ_list, TT, EE, TE)
end

"""
Multipoles to actually compute. C_ℓ is smooth in ℓ, so sampling it and
interpolating is standard practice and saves a large factor -- but the sampling
must stay dense through the acoustic peaks, where it is *not* slowly varying.
"""
function _default_ℓs(lmax)
    ℓs = Int[]
    ℓ = 2
    while ℓ <= lmax
        push!(ℓs, ℓ)
        step = ℓ < 50 ? 1 : ℓ < 200 ? 5 : ℓ < 1000 ? 10 : 25
        ℓ += step
    end
    ℓs
end
