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

const _SOURCE_A_MIN = 2e-4      # sources are tabulated from here, where e^-τ is still zero, to today

"""
    SourceFunction

The line-of-sight sources for one mode k, tabulated on a conformal-time grid.
`S_T` is the temperature source, `S_E` the polarization source (which is just the
visibility-weighted quadrupole, g·Π).
"""
struct SourceFunction{K<:Real,T<:Real}
    k::K
    η::Vector{T}
    S_T::Vector{T}
    S_E::Vector{T}
    S_L::Vector{T}   # lensing-potential source -W(χ)(φ+ψ); empty if unused
end

SourceFunction(k, η, S_T, S_E) = SourceFunction(k, η, S_T, S_E, similar(S_T, 0))

"""
    source_function(c, bg, p; nη = 3000)

Build S_T and S_E for the solved mode `p`.

The derivatives d(g v_b)/dη and d²(g Π)/dη² are taken numerically on the grid.
That is safe here because g v_b and g Π are smooth and *compactly supported* --
the visibility function kills them away from last scattering -- so there is no
cancellation to amplify and no tail to lose.
"""
function source_function(c::Cosmology, bg::BackgroundCache, p::PerturbationSolution;
    a_min=_SOURCE_A_MIN, nη=3000, sw=1.0, isw=1.0, dop=1.0, pol=1.0, Wlens=nothing)

    k = p.k
    L = _layout(p)
    rec = p.rec

    # Grid uniform in ln a. The visibility is ~20 Mpc wide in η and sits at
    # η ≈ 280 Mpc, and this grid resolves it with tens of points.
    xs = range(log(a_min), 0.0; length=nη)
    _check_solved(p, first(xs), last(xs))
    ηs = [bg.η(x) for x in xs]
    η0 = bg.η(0.0)

    T = promote_type(eltype(p.sol.u[1]), eltype(ηs))
    ηs = T.(ηs)
    gs = zeros(T, nη)    # visibility g = κ̇ e^{-τ}
    e_τ = zeros(T, nη)      # e^{-τ}
    gvb = zeros(T, nη)      # g · v_b
    gΠ = zeros(T, nη)      # g · Π
    ST0 = zeros(T, nη)      # the non-derivative part of S_T
    φψ = zeros(T, nη)       # φ + ψ, for the ISW term
    ℋs = [bg.ℋ(x) for x in xs]
    metric = _metric_evaluator(p)
    u = zeros(T, L.n)

    for (i, x) in enumerate(xs)
        a = exp(x)
        z = redshift(a)
        p.sol(u, x)

        κ̇ = bg.κ̇(x)
        τ = optical_depth(rec, z)
        eτ = exp(-τ)
        g = κ̇ * eτ

        Θ0 = u[L.iγ] / 4
        Π = (u[L.iγ+2] + u[L.iE+2]) / 4

        v_b = u[4] / k                      # v_b = θ_b / k

        φ, ψ, _ = metric(u, x)
        φψ[i] = φ + ψ

        gs[i] = g
        e_τ[i] = eτ
        gvb[i] = g * v_b
        gΠ[i] = g * Π
        ST0[i] = g * (Θ0 + ψ + Π / 4)
    end

    ddη(y) = _slope(y, step(xs)) .* ℋs
    d_gvb, d2_gΠ, d_φψ = ddη(gvb), ddη(ddη(gΠ)), ddη(φψ)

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

    S_L = Wlens === nothing ? T[] :
          T[-Wlens(ηs[i]) * φψ[i] for i in 1:nη]

    SourceFunction(k, collect(ηs), S_T, S_E, S_L)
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

"""
    _spherical_bessels!(j, x)

j_ℓ(x) for ℓ = 0 … length(j)-1, by the recurrence in ℓ: upward where x exceeds every ℓ, else
downward from well above the turning point and normalised to j₀ or j₁, whichever is larger.
Multipoles so far above x that j_ℓ < 1e-40 are set to zero.
"""
function _spherical_bessels!(j, x)
    lmax = length(j) - 1
    s, c = sincos(x)
    j0, j1 = s / x, x < 1e-2 ? x / 3 * (1 - x^2 / 10 * (1 - x^2 / 28)) : (s / x - c) / x
    fill!(j, 0.0)
    j[1] = j0
    lmax >= 1 || return j
    if x > lmax
        j[2] = j1
        @inbounds for ℓ in 1:lmax-1
            j[ℓ+2] = (2ℓ + 1) / x * j[ℓ+1] - j[ℓ]
        end
        return j
    end
    top = ceil(Int, x + 25cbrt(x) + 25)
    a, b = 0.0, 1e-200              # j_{top+1}, j_{top}
    @inbounds for ℓ in top:-1:1
        ℓ <= lmax && (j[ℓ+1] = b)
        a, b = b, (2ℓ + 1) / x * b - a
        if abs(b) > 1e200           # only reached above the largest ℓ that matters
            a, b = 1e-250a, 1e-250b
            @views j[ℓ+1:min(top, lmax)+1] .*= 1e-250
        end
    end
    scale = abs(j0) > abs(j1) ? j0 / b : j1 / a
    @views j[2:min(top, lmax)+1] .*= scale
    j[1] = j0
    j
end

"`f(ix, x, j)` for the nodes x = (ix-1)·dx, ix = 2 … nx, with `j[ℓ+1]` = j_ℓ(x) up to `lmax`."
function _each_bessel(f::F, lmax, nx, dx) where {F}
    Threads.@threads for block in collect(Iterators.partition(2:nx, 256))
        j = zeros(lmax + 1)
        for ix in block
            f(ix, (ix - 1) * dx, _spherical_bessels!(j, (ix - 1) * dx))
        end
    end
end

function BesselTable(ℓs::AbstractVector{<:Integer}, xmax; dx=0.15)
    nx = ceil(Int, xmax / dx) + 2
    tab, dtab = zeros(length(ℓs), nx), zeros(length(ℓs), nx)
    tab[:, 1] .= ℓs .== 0
    dtab[:, 1] .= (ℓs .== 1) .* dx / 3
    _each_bessel(maximum(ℓs) + 1, nx, dx) do ix, x, j
        for (i, ℓ) in enumerate(ℓs)
            tab[i, ix] = j[ℓ+1]
            dtab[i, ix] = dx * (ℓ / x * j[ℓ+1] - j[ℓ+2])
        end
    end
    BesselTable(collect(Int, ℓs), xmax, dx, tab, dtab)
end

"Cubic Hermite weights for (f₀, f₁, h f₀′, h f₁′) at fraction `t` of a cell."
@inline _hermite(t) = ((1 + 2t) * (1 - t)^2, t^2 * (3 - 2t), t * (1 - t)^2, -t^2 * (1 - t))

@inline function (B::BesselTable)(iℓ::Int, x::Real)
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
    w = zero(x)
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
struct ProjectionSources{R<:Real}
    η::Vector{R}
    T::Matrix{R}
    E::Matrix{R}
    L::Matrix{R}          # no columns unless lensing is requested
    index::Matrix{Int32}
    weight::Matrix{Float64}
end

# With 12 to 20 modes per period of the source, cubic reading is off by 1e-4 to 1e-3 and
# reading through eight nodes by 1e-7 to 1e-5, for the same modes.
const _READ_NODES = 8

function _reading_rule(ks_solve, ks)
    ks_solve == ks && return reshape(Int32.(eachindex(ks)), 1, :), ones(1, length(ks))
    n = min(_READ_NODES, length(ks_solve))
    index = zeros(Int32, n, length(ks))
    weight = zeros(n, length(ks))
    for (j, k) in enumerate(ks)
        idx, w = _lagrange(ks_solve, k, Val(n))
        index[:, j] .= idx
        weight[:, j] .= w
    end
    index, weight
end

# Above this ℓ, j_ℓ(x) < 1e-9.
@inline _bessel_reach(x) = x + 7cbrt(x) + 8

# j_ℓ(x)/x² at x = 0
_E_kernel_at_zero(ℓ) = ℓ == 2 ? 1 / 15 : 0.0

"""
    _project_flat(backend, src, B, ks, η0) -> (ΘT, ΘE, ΘL)

Project every source onto every multipole, `[iℓ, ik]`. `backend = nothing` runs on the
CPU threads. The KernelAbstractions extension adds a method for GPU backends that does
the same sums.
"""
function _project_flat(::Nothing, src::ProjectionSources, B::BesselTable, ks, η0)
    nℓ, nη, nk = length(B.ℓs), length(src.η), length(ks)
    lens = size(src.L, 2) > 0
    R = promote_type(eltype(src.T), typeof(η0))
    ΘT, ΘE = zeros(R, nℓ, nk), zeros(R, nℓ, nk)
    ΘL = zeros(R, lens ? nℓ : 0, lens ? nk : 0)
    wη = _trapezoid_weights(src.η)
    pE, jE0 = _E_prefactor.(B.ℓs), _E_kernel_at_zero.(B.ℓs)
    nx, sorted = size(B.tab, 2), issorted(B.ℓs)
    Threads.@threads for j in 1:nk
        k = ks[j]
        tT, tE, tL = zeros(R, nℓ), zeros(R, nℓ), zeros(R, nℓ)
        @inbounds for i in 1:nη
            x = k * (η0 - src.η[i])
            x < 0 && continue
            t = x / B.dx
            n = floor(Int, t) + 1
            n >= nx && continue
            top = sorted ? searchsortedlast(B.ℓs, _bessel_reach(_value(x))) : nℓ
            top == 0 && continue
            sT = sE = sL = zero(R)
            for m in axes(src.index, 1)
                q, w = src.index[m, j], src.weight[m, j]
                sT += w * src.T[i, q]
                sE += w * src.E[i, q]
                lens && (sL += w * src.L[i, q])
            end
            sT *= wη[i]
            sE *= wη[i]
            if x < 1e-6
                tE .+= sE .* jE0
                sE = zero(R)
            else
                sE /= x^2
            end
            sL *= wη[i]
            w0, w1, d0, d1 = _hermite(t - (n - 1))
            @simd ivdep for l in 1:top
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

const _POINTS_PER_PERIOD = 4
const _FULL_SUM_BETA = (300, 900)      # closed space: every eigenmode below, every p-th above

"""
Wavenumbers for the projection integrals. Θ_ℓ(k) is a superposition of j_ℓ(k(η₀-η)), so as a
function of k it holds no period shorter than 2π/η₀ ≈ 4.4e-4 /Mpc, and Θ_ℓ² none shorter than
half of that. On a smooth grid the trapezoid rule is then exact with more than two points per
2π/η₀; the default of $(_POINTS_PER_PERIOD) leaves a margin. A coarser grid aliases: it returns a plausible
spectrum with peaks in the wrong place. Towards low k the grid goes over smoothly to steps of
1% in k. An integer `nk` stretches both spacings by one factor to give that many points.
"""
function _projection_k_grid(η0, kmax, nk)
    η0, kmax = _value(η0), _value(kmax)
    kmin = _K_MIN_ETA0 / η0
    Δk, Δlnk = 2π / η0 / _POINTS_PER_PERIOD, 0.01
    # dn/dlnk = √[(k/Δk)² + 1/Δlnk²]
    b = 1 / Δlnk
    count(k) = (u = k / Δk; sqrt(u^2 + b^2) - b * asinh(b / u))
    n0, n1 = count(kmin), count(kmax)
    nk === nothing || nk >= 3 || throw(ArgumentError("nk must be at least 3"))
    n = nk === nothing ? ceil(Int, n1 - n0) + 1 : Int(nk)
    if (n1 - n0) / (n - 1) > _POINTS_PER_PERIOD / 2.1
        throw(ArgumentError("nk = $nk is too small to resolve the oscillation of Θ_ℓ(k); omit it to use the automatic $(ceil(Int, n1 - n0) + 1)"))
    end
    lnk = log(kmin)
    ks = map(range(n0, n1; length=n)) do t
        for _ in 1:50           # Newton from the previous node; count is convex in ln k
            k = exp(lnk)
            step = (count(k) - t) / sqrt((k / Δk)^2 + b^2)
            lnk -= step
            abs(step) < 1e-14 && break
        end
        exp(lnk)
    end
    ks[1], ks[end] = kmin, kmax
    ks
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
    η0, kmax = _value(bg.η(0.0)), _value(kmax)
    kmin = _K_MIN_ETA0 / η0
    Δ_fine = 2π / _value(bg.η(-log(7.0))) / 12
    Δ_acoustic = 2π / _value(sound_horizon(rec.cosmo, z_star(rec))) / 20
    k_t = 150 / η0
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
    nη=3000, sw=1.0, isw=1.0, dop=1.0, pol=1.0, Wlens=nothing, boost=true, backend=nothing)
    n = length(ks_solve)
    lens = Wlens !== nothing
    xs = range(log(_SOURCE_A_MIN), 0.0; length=nη)
    η = [bg.η(x) * one(bg.κ̇(x)) for x in xs]
    T, E = zeros(eltype(η), nη, n), zeros(eltype(η), nη, n)
    L = zeros(eltype(η), nη, lens ? n : 0)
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
    # L ∝ 1/χ next to the observer, so L·j₂ starts linearly in χ: the end correction of the
    # trapezoid rule, h²/12 of that slope, is 1/12 of the first node.
    lens && (L[end-1, :] .*= 13 / 12)
    # with only A_s or n_s differentiated, the boost carries derivatives and the sources do not
    lenses = L .* boost
    uniform(A) = convert(Array{eltype(lenses)}, A)
    index, weight = _reading_rule(ks_solve, ks)
    ΘT, ΘE, ΘL = _project_flat(backend, ProjectionSources(uniform(η), uniform(T), uniform(E), lenses, index, weight), B, ks, bg.η(0.0))
    ΘT, ΘE, ΘL, η, lenses
end

"Unintegrated scalar sources required by the non-flat radial operators, at the ln a in `xs`."
function _curved_scalar_source(c, bg, p, xs; Wlens=nothing)
    k = p.k
    L = _layout(p)
    etas = [bg.η(x) * one(bg.κ̇(x) * k) for x in xs]
    S0 = zero(etas); S1 = similar(S0); S2 = similar(S0); SP = similar(S0)
    SL = Wlens === nothing ? similar(S0, 0) : zero(S0)
    gtheta_b = zero(S0)
    metric = _metric_evaluator(p)
    for (i, x) in enumerate(xs)
        a = exp(x)
        u = p.sol(x)
        z = redshift(a)
        etau = exp(-optical_depth(p.rec, z))
        g = bg.κ̇(x) * etau
        phi, psi, phidot = metric(u, x)
        Wlens === nothing || (SL[i] = -Wlens(etas[i]) * (phi + psi))
        P = (u[L.iγ+2] + u[L.iE+2]) / 8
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
    S0 .+= _slope(gtheta_b, step(xs)) .* [bg.ℋ(x) for x in xs] ./ k^2
    (k=k, eta=collect(etas), S0=S0, S1=S1, S2=S2, SP=SP, SL=SL)
end

"Project the curved-space scalar sources `S` of one mode onto the multipoles `ℓs`."
function _project_scalar_curved(S, ℓs, K, k, q, η0)
    R = promote_type(typeof(K * k * η0 * S.S0[1]), eltype(S.SL))
    TT, EE, LL = zeros(R, length(ℓs)), zeros(R, length(ℓs)), zeros(R, length(ℓs))
    s2 = _curvature_streaming(K, k, 2)
    χ = [max(η0 - η, 1e-5 / q) for η in S.eta]
    w = _trapezoid_weights(S.eta)
    lens = !isempty(S.SL)
    # Radial functions: T is S0·Φ + S1·Φ′/k + S2·(3Φ″/k² + Φ)/2s₂, E is √[3(ℓ+2)!/8(ℓ-2)!]·
    # Φ/(s₂k²S_K²), the lensing potential is Φ. Φ″ comes from the radial equation and Φ′ from
    # the lowering relation, which leaves Φ_ℓ and Φ_{ℓ-1} with coefficients fixed per node.
    f = 3 / (2s2 * k^2)
    a0, a2, d, dc, e, l = ntuple(_ -> zeros(R, length(χ)), 6)
    for i in eachindex(χ)
        sinK, cot = _sinK(K, χ[i]), _cotK(K, χ[i])
        a0[i] = w[i] * (S.S0[i] + S.S2[i] / (2s2) + S.S2[i] * f * (K - q^2))
        a2[i] = w[i] * S.S2[i] * f / sinK^2
        d[i] = w[i] * (S.S1[i] / k - 2f * S.S2[i] * cot)
        dc[i] = d[i] * cot
        e[i] = w[i] * S.SP[i] / (k * sinK)^2 / s2
        lens && (l[i] = w[i] * S.SL[i])
    end
    _sweep_radials!(K, q, ℓs, χ) do j, ℓ, r, nodes, Φ, Φ₋
        t = p = g = zero(R)
        @inbounds @simd for m in eachindex(nodes)
            i = nodes[m]
            t += (a0[i] + ℓ * (ℓ + 1) * a2[i] - (ℓ + 1) * dc[i]) * Φ[m] + r * d[i] * Φ₋[m]
            p += e[i] * Φ[m]
            g += l[i] * Φ[m]
        end
        TT[j], LL[j] = t, g
        EE[j] = ℓ < 2 ? zero(R) : p * sqrt(3 / 8 * (ℓ + 2) * (ℓ + 1) * ℓ * (ℓ - 1))
    end
    TT, EE, LL
end

"""
Modes up to `kmax`, `(k, q, w)` with q² = k² + sK, s = 1 for scalars and 3 for tensors, and `w`
the weights of the integral over k. In flat and open space the nodes of `_projection_k_grid`,
taken in q. In closed space the eigenmodes β = q/√K = 3, 4, …, where the integral is the sum
with dq = √K. A `K` that is zero but carries a derivative is treated as open space.
"""
function _mode_grid(K, s, η0, nk, kmax)
    if iszero(K)
        ks = _projection_k_grid(η0, kmax, nk)
        return ks, ks, _trapz_weights(ks)
    end
    qmax2 = kmax^2 + s * _value(K)
    qmax2 > (1 / _value(η0))^2 || throw(ArgumentError("kmax does not reach the open continuum"))
    if _value(K) <= 0
        qs = _projection_k_grid(η0, sqrt(qmax2), nk)
        w = _trapz_weights(qs)
    else
        nk === nothing || throw(ArgumentError("closed space has discrete modes, which fix the grid: leave out nk"))
        # Σ_β over the eigenmodes. Θ_ℓ² is band-limited as in flat space, so at high β the sum
        # over every p-th mode, times p, has the same value while p√K samples it well enough.
        # The two sums are joined by a smooth partition of unity.
        rootK, top = sqrt(_value(K)), floor(Int, sqrt(qmax2 / _value(K)))
        top >= 3 || throw(ArgumentError(
            "kmax = $kmax does not reach the lowest closed eigenmode β = 3 (needs k > $(sqrt((9 - s) * _value(K))))"))
        p = clamp(floor(Int, 2π / _value(η0) / _POINTS_PER_PERIOD / rootK), 1, 8)
        lo, hi = _FULL_SUM_BETA
        step(t) = t <= 0 ? 0.0 : t >= 1 ? 1.0 : 1 / (1 + exp(1 / t - 1 / (1 - t)))
        weight(β) = (W = p == 1 ? 0.0 : step((β - lo) / (hi - lo)); 1 - W + (β % p == 0) * p * W)
        βs = filter(β -> weight(β) > 0, 3:top)
        qs = sqrt(K) .* βs
        w = sqrt(K) .* weight.(βs)
    end
    ks = sqrt.(qs .^ 2 .- s * K)
    ks, qs, w .* qs ./ ks                   # weights of ∫dk
end

"""
Contribution to C_ℓ^φφ of the wavenumbers from `kc` to `kmax`, by the Limber form of the
projection,

    ∫dχ L(χ) Φ_ℓ(χ) → √(π/2ν) L(χ_ν) / (q √C_K(χ_ν)),   S_K(χ_ν) = ν/q,   ν = ℓ + 1/2.

Its relative error is of order 1/ν², and these wavenumbers matter only for ν > 100. Below
`kc` the projection integral is done in full. In closed space S_K takes the value ν/q again beyond the
equator, at π/√K - χ_ν. The relative sign of the two contributions alternates from mode to mode, so the squares add.
"""
function _limber_φφ(c, K, ℓs, η0, η, L, ks_solve, kc, kmax)
    out = zeros(typeof(primordial_power(c, kc) * L[1, 1] * η0 * K), length(ℓs))
    kmax > kc || return out
    lnk = range(log(kc), log(kmax); length=ceil(Int, log(kmax / kc) / 0.01) + 1)
    rule = [_lagrange(ks_solve, exp(u), Val(min(_READ_NODES, length(ks_solve)))) for u in lnk]
    nodes = view(η, 1:length(η)-2)      # L ∝ 1/S_K(χ) diverges today; the product is smooth
    reach = _sinK.(K, η0 .- nodes)
    Threads.@threads for i in eachindex(ℓs)
        ν = ℓs[i] + 1 / 2
        for (j, u) in enumerate(lnk)
            q = sqrt(exp(2u) + K)
            C2 = 1 - K * (ν / q)^2
            C2 > 0 || continue
            χ_ν = _asinK(K, ν / q)
            n, wn = rule[j]
            weight = step(lnk) * (j == 1 || j == length(lnk) ? 1 / 2 : 1)
            for χ in (_closed(K) ? (χ_ν, π / sqrt(K) - χ_ν) : (χ_ν,))
                η0 - χ > nodes[1] || continue
                t, wt = _lagrange(nodes, η0 - χ, Val(4))
                S = sum(wt[a] * wn[b] * L[t[a], n[b]] * reach[t[a]] for a in 1:4, b in eachindex(n)) * q / ν
                out[i] += 4π * weight * primordial_power(c, exp(u)) * π / (2ν) * S^2 / (q^2 * sqrt(C2))
            end
        end
    end
    out
end

# --- C_ℓ ---------------------------------------------------------------------

"""
    CMBSpectra

Angular power spectra. `TT`, `EE`, `TE` are `Vector`s indexed by ℓ from `ℓ_min`,
in μK² (raw C_ℓ, not ℓ(ℓ+1)C_ℓ/2π -- use [`D_ℓ`](@ref) for that).
"""
struct CMBSpectra{T<:Real}
    ℓ::Vector{Int}
    TT::Vector{T}
    EE::Vector{T}
    TE::Vector{T}
    φφ::Vector{T}   # lensing potential C_ℓ^φφ (dimensionless); empty unless lensing=true
    Tφ::Vector{T}   # ISW-lensing cross C_ℓ^Tφ in μK; empty unless lensing=true
    Eφ::Vector{T}   # the same for E, mostly from reionization
end

CMBSpectra(ℓ, TT, EE, TE) = CMBSpectra(ℓ, TT, EE, TE, similar(TT, 0), similar(TT, 0), similar(TT, 0))

"""
    D_ℓ(spec, which = :TT)

ℓ(ℓ+1)C_ℓ/2π in μK² -- the form the CMB is conventionally plotted in, chosen
because a scale-invariant Sachs-Wolfe plateau is flat in it.
"""
function D_ℓ(s::CMBSpectra, which::Symbol=:TT)
    C = which === :TT ? s.TT : which === :EE ? s.EE : which === :TE ? s.TE :
        which === :φφ ? s.φφ : which === :Tφ ? s.Tφ : which === :Eφ ? s.Eφ :
        throw(ArgumentError("which must be :TT, :EE, :TE, :φφ, :Tφ or :Eφ"))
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

* `nk = nothing` spaces the projection grid at 1/$(_POINTS_PER_PERIOD) of 2π/η₀. An integer stretches
  that grid to so many points. Closed space has a fixed set of modes and takes no `nk`.
* `nk_solve = :auto` chooses the solved modes from the periods of the sources (see
  `_solve_k_grid`). An integer rescales that grid to so many modes, and `nothing` solves
  every projection wavenumber. Against 700 solved modes the default changes C_ℓ by less
  than 0.1% at every ℓ ≤ 2500.

In curved space every mode is solved, and `nk` defaults to 3000.

`backend` moves the projection to a GPU. Load a GPU package and pass its
KernelAbstractions backend, for example

    using CUDA
    cmb_spectra(c, rec; backend = CUDABackend())

`nonlinear = :hmcode` or `:halofit` takes the potential of the lenses from the non-linear matter
spectrum, with `logT_AGN` as in [`hmcode_power`](@ref). It changes C_ℓ^φφ and what is computed from it.

The sums are the same double-precision sums, so CPU and GPU agree to roundoff. The
Boltzmann solves stay on the CPU threads.
"""
function cmb_spectra(c::Cosmology, rec::RecombinationSolution;
    lmax=1500, nk=nothing, kmax=nothing, lmax_γ=35, lmax_ν=32,
    ℓs=nothing, nη=3000, sw=1.0, isw=1.0, dop=1.0, pol=1.0,
    lensing=false, lensing_kernel::Symbol=:lastscatter, ic::Symbol=:adiabatic,
    nk_solve=:auto, mg::Union{Nothing,HorndeskiFunctions}=nothing, backend=nothing,
    nonlinear::Symbol=:none, logT_AGN=nothing)

    nonlinear === :none || (ic === :adiabatic && mg === nothing) || throw(ArgumentError(
        "the non-linear spectra are calibrated for adiabatic perturbations in general relativity"))
    _check_hierarchy(ic, lmax_γ, lmax_ν)
    nη >= 500 || throw(ArgumentError("nη = $nη steps do not resolve recombination: use at least 500"))
    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    # Θ_ℓ(k) starts at k = ℓ/η₀ and has a tail above it. A margin proportional to ℓ alone
    # is too tight at small lmax, where Silk damping does not cut the tail: with 2.2·lmax
    # and lmax = 1100, C_1000 comes out 0.6% low.
    k_peaks = (1.5 * lmax + 2000) / η0
    # A lens at distance χ < η₀ contributes to C_ℓ^φφ at k ≈ ℓ/χ. Stopping at 6·lmax/η₀
    # loses 1% of C_ℓ^φφ at lmax, stopping at 40·lmax/η₀ loses 1e-5.
    kmax === nothing && (kmax = lensing ? max(1.0, 40 * lmax / η0) : k_peaks)
    kmax, k_peaks = _value(kmax), _value(k_peaks)      # the grids carry no derivatives
    k_cmb = lensing ? min(kmax, k_peaks) : kmax
    K = spatial_curvature_K(c)
    Wlens = lensing ? _lensing_kernel(c, bg, rec; kernel=lensing_kernel) : nothing

    n_solve = nk_solve === :auto ? nothing : nk_solve
    ℓ_list = _multipoles(ℓs, lmax)
    Tcmb_μK = c.Tcmb * 1e6

    _check_reach(kmax, η0, ℓ_list)
    ks, qs, dk = _mode_grid(K, 1, η0, nk, k_cmb)
    boost(ks) = lensing && nonlinear !== :none ?
                _nonlinear_boost(c, rec, nonlinear, range(log(_SOURCE_A_MIN), 0.0; length=nη), ks; logT_AGN) : true
    if !iszero(K)
        mg === nothing || throw(ArgumentError("Horndeski gravity is solved for flat space only"))
        (sw, isw, dop, pol) == (1.0, 1.0, 1.0, 1.0) || throw(ArgumentError(
            "effect switches are defined for the integrated flat source; curved spectra require all switches = 1"))
        backend === nothing || throw(ArgumentError("the GPU projection is for flat space only"))
        ks_solve = nk_solve === nothing ? _extended(_value.(ks), kmax) :
                   _curved_solve_grid(_with_low_k(_solve_k_grid(bg, rec, kmax; n=n_solve, k_cmb), _value.(ks), η0), K, _value.(ks))
        ΘT, ΘE, ΘL, η, L = _curved_transfers(c, bg, ks_solve, ks, qs, K, ℓ_list; lmax_γ, lmax_ν, ic, nη, Wlens, boost=boost(ks_solve))
    else
        B = BesselTable(ℓ_list, _value(k_cmb * η0) * 1.02)
        ks_solve = nk_solve === nothing ? _extended(ks, kmax) :
                   _with_low_k(_solve_k_grid(bg, rec, kmax; n=n_solve, k_cmb), ks, η0)
        ΘT, ΘE, ΘL, η, L = _flat_transfers(c, bg, ks_solve, ks, B; lmax_γ, lmax_ν, ic, mg, nη,
            sw, isw, dop, pol, Wlens, boost=boost(ks_solve), backend)
    end
    w = [4π * primordial_power(c, k) / k for k in ks] .* dk

    TT = _k_integral(w, ΘT, ΘT) .* Tcmb_μK^2
    EE = _k_integral(w, ΘE, ΘE) .* Tcmb_μK^2
    TE = _k_integral(w, ΘT, ΘE) .* Tcmb_μK^2
    φφ, Tφ, Eφ = similar(TT, 0), similar(TT, 0), similar(TT, 0)
    if lensing
        # The time grid samples j_ℓ(kχ) safely while kΔη stays well below 2π.
        n_c = clamp(searchsortedlast(ks, 4.5 / _value(maximum(diff(η)))), 1, length(ks))
        w_c = w[1:n_c]
        n_c < length(ks) && (w_c[end] /= 2)
        φφ = _k_integral(w_c, ΘL, ΘL) .+ _limber_φφ(c, K, ℓ_list, η0, η, L, ks_solve, _value(ks[n_c]), kmax)
        Tφ = _k_integral(w_c, ΘT, ΘL) .* Tcmb_μK
        Eφ = _k_integral(w_c, ΘE, ΘL) .* Tcmb_μK
    end
    CMBSpectra(ℓ_list, promote(TT, EE, TE, φφ, Tφ, Eφ)...)
end

"The grid `ks`, continued logarithmically to `kmax`."
_extended(ks, kmax) = kmax <= last(ks) ? ks :
    vcat(ks, exp.(range(log(last(ks)), log(kmax); length=max(9, ceil(Int, 20log(kmax / last(ks))))))[2:end])

"""
The solve grid `grid` with every projection node `ks` taken over for 10 < kη₀ < 300. The spectra
at ℓ = 10 to 100 come from there, and late sources vary with k as fast as the projection itself:
reading them off a coarser grid costs 1e-4 to 3e-4. There are only some 200 such nodes. Of a finer grid
only every m-th is taken: reading through crowded nodes amplifies the error of the solver.
"""
function _with_low_k(grid, ks, η0)
    η0 = _value(η0)
    a, b = searchsortedfirst(ks, 10 / η0), searchsortedlast(ks, 300 / η0)
    b - a < 2 && return grid
    m = max(1, floor(Int, 2π / η0 / _POINTS_PER_PERIOD / (ks[b] - ks[b-1])))
    low = ks[a:m:b]
    length(low) < 2 && return grid
    below, above = low[1] - (low[2] - low[1]) / 2, low[end] + (low[end] - low[end-1]) / 2
    vcat(filter(<(below), grid), low, filter(>(above), grid))
end

"Solve grid inside the range of the curved modes `ks`; in closed space moved to eigenmodes."
function _curved_solve_grid(grid, K, ks)
    K = _value(K)
    g = vcat(first(ks), filter(k -> k > first(ks), grid))
    K > 0 && (g = unique([sqrt((β^2 - 1) * K) for β in max.(3, round.(sqrt.(g .^ 2 ./ K .+ 1)))]))
    length(g) >= _READ_NODES ? g : ks
end

"Solve the modes `ks_solve` in curved space and project them at `(ks, qs)`."
function _curved_transfers(c, bg, ks_solve, ks, qs, K, ℓs; lmax_γ, lmax_ν, ic, nη, Wlens, boost=true)
    xs = range(log(_SOURCE_A_MIN), 0.0; length=nη)
    η0 = bg.η(0.0)
    sources = Vector{Any}(undef, length(ks_solve))
    _with_serial_blas() do
        Threads.@threads :greedy for j in reverse(eachindex(ks_solve))
            p = solve_perturbations(c, bg, ks_solve[j]; lmax_γ, lmax_ν, ic, saveat=xs)
            sources[j] = _curved_scalar_source(c, bg, p, xs; Wlens)
        end
    end
    η = sources[1].eta
    table(name) = reduce(hcat, [getfield(s, name) for s in sources])
    S0, S1, S2, SP, SL = table(:S0), table(:S1), table(:S2), table(:SP), table(:SL) .* boost
    isempty(SL) || (SL[end-1, :] .*= 13 / 12)            # as in _flat_transfers
    n = min(_READ_NODES, length(ks_solve))
    Θ = ntuple(_ -> zeros(promote_type(typeof(S0[1, 1] * η0 * K), eltype(SL)), length(ℓs), length(ks)), 3)
    Threads.@threads :greedy for j in eachindex(ks)
        idx, w = _lagrange(ks_solve, ks[j], Val(n))
        read(S) = isempty(S) ? similar(S, 0) : view(S, :, idx[1]:idx[n]) * collect(w)
        S = (; eta=η, S0=read(S0), S1=read(S1), S2=read(S2), SP=read(SP), SL=read(SL))
        for (out, t) in zip(Θ, _project_scalar_curved(S, ℓs, K, ks[j], qs[j], η0))
            out[:, j] .= t
        end
    end
    Θ..., η, SL
end

"""
Weights of the trapezoid rule on the nodes `x` of a smooth grid: dx/dn, half of it at the ends.
Taken from differences of neighbours, dx/dn would be off by the square of the relative step.
"""
function _trapz_weights(x)
    length(x) >= 5 || return _trapezoid_weights(x)
    w = _slope(x, 1)
    w[1] /= 2
    w[end] /= 2
    w
end

"Σ_j w[j] A[i,j] B[i,j] for every row i, over the columns that `w` covers."
function _k_integral(w, A, B)
    out = zeros(promote_type(eltype(w), eltype(A), eltype(B)), size(A, 1))
    @inbounds for j in eachindex(w)
        @simd for i in eachindex(out)
            out[i] += w[j] * A[i, j] * B[i, j]
        end
    end
    out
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
struct PrimordialMatrix{T<:Real}
    modes::Vector{Symbol}
    amp::Matrix{T}
    tilt::Matrix{T}
    k_pivot::Float64
end

function PrimordialMatrix(modes::AbstractVector{Symbol};
    amp::AbstractMatrix, tilt::AbstractMatrix, k_pivot=0.05)
    n = length(modes)
    size(amp) == (n, n) || throw(ArgumentError("amp must be $(n)×$(n)"))
    size(tilt) == (n, n) || throw(ArgumentError("tilt must be $(n)×$(n)"))
    T = float(promote_type(eltype(amp), eltype(tilt)))
    PrimordialMatrix(collect(Symbol, modes), Matrix{T}(amp), Matrix{T}(tilt), Float64(k_pivot))
end

@inline _prim_cross(pm::PrimordialMatrix, a, b, k) =
    pm.amp[a, b] * (k / pm.k_pivot)^(pm.tilt[a, b] - 1)

"""
    cmb_spectra(c, rec, prim::PrimordialMatrix; kwargs...)

Correlated scalar CMB spectra for a mixture of adiabatic and isocurvature modes,
combined through the primordial matrix `prim` (see [`PrimordialMatrix`](@ref)).
Each mode is evolved with its own initial condition, projected to transfer
functions Θ_ℓ^{T,i}, Θ_ℓ^{E,i}, and summed over all mode pairs. Flat geometry
only. Returns a [`CMBSpectra`](@ref) (φφ, Tφ and Eφ empty).

Passing `PrimordialMatrix([:adiabatic]; amp=[A_s;;], tilt=[n_s;;])` reproduces the
ordinary adiabatic `cmb_spectra`.
"""
function cmb_spectra(c::Cosmology, rec::RecombinationSolution, prim::PrimordialMatrix;
    lmax=2500, nk=nothing, nk_solve=:auto, kmax=nothing, lmax_γ=35, lmax_ν=32,
    ℓs=nothing, nη=3000,
    backend=nothing)

    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    K = spatial_curvature_K(c)
    iszero(K) || throw(ArgumentError(
        "correlated isocurvature spectra are implemented for flat geometry only"))
    kmax === nothing && (kmax = (1.5 * lmax + 2000) / η0)

    ks = _projection_k_grid(η0, kmax, nk)

    ℓ_list = _multipoles(ℓs, lmax)
    _check_reach(_value(kmax), η0, ℓ_list)
    B = BesselTable(ℓ_list, _value(kmax * η0) * 1.02)
    nℓ = length(ℓ_list)
    nm = length(prim.modes)

    # Per-mode transfer functions on the shared (ℓ, k) grid.
    ks_solve = nk_solve === nothing ? ks :
               _with_low_k(_solve_k_grid(bg, rec, kmax; n=nk_solve === :auto ? nothing : nk_solve), ks, η0)
    transfers = [_flat_transfers(c, bg, ks_solve, ks, B; lmax_γ, lmax_ν, ic=mode, nη, backend)
                 for mode in prim.modes]
    ΘT = first.(transfers)
    ΘE = getindex.(transfers, 2)

    Tcmb_μK = c.Tcmb * 1e6
    dk = _trapz_weights(ks)
    pairs = [(a, b) for a in 1:nm for b in 1:nm]
    total(X, Y) = Tcmb_μK^2 * sum(pairs) do (a, b)
        _k_integral([4π * _prim_cross(prim, a, b, k) / k for k in ks] .* dk, X[a], Y[b])
    end
    TT, EE, TE = total(ΘT, ΘT), total(ΘE, ΘE), total(ΘT, ΘE)
    CMBSpectra(ℓ_list, TT, EE, TE)
end

"""
Multipoles to actually compute. C_ℓ is smooth in ℓ, so sampling it and
interpolating is standard practice and saves a large factor -- but the sampling
must stay dense through the acoustic peaks, where it is *not* slowly varying.
The last one is `lmax`, so that nothing is extrapolated.
"""
function _default_ℓs(lmax)
    ℓs = Int[]
    ℓ = 2
    while ℓ <= lmax
        push!(ℓs, ℓ)
        step = ℓ < 50 ? 1 : ℓ < 200 ? 5 : ℓ < 1000 ? 10 : 25
        ℓ += step
    end
    last(ℓs) == lmax || push!(ℓs, lmax)
    ℓs
end

"The multipoles to compute: `ℓs`, or the default list up to `lmax`."
function _multipoles(ℓs, lmax)
    lmax >= 2 || throw(ArgumentError("lmax = $lmax must be at least 2"))
    ℓs === nothing && return _default_ℓs(lmax)
    list = collect(Int, ℓs)
    !isempty(list) && first(list) >= 2 && last(list) <= lmax && issorted(list; lt=<=) ||
        throw(ArgumentError("ℓs must be increasing and lie between 2 and lmax = $lmax, which sets the range of k"))
    list
end

_check_reach(kmax, η0, ℓs) = last(ℓs) / _value(η0) < kmax < Inf || throw(ArgumentError(
    "kmax = $kmax does not reach ℓ = $(last(ℓs)), which needs more than $(last(ℓs) / _value(η0)) per Mpc"))
