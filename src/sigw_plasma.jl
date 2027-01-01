# Induced gravitational waves in the real plasma.
#
# The analytic kernel in sigw.jl holds for w = c_s² = 1/3. Around the QCD and electroweak
# crossovers w and c_s² dip, which changes the decay of the potential Φ, the expansion that
# the waves feel, and the frequency of the resonance. Here both equations are solved on the
# actual background,
#
#     Φ'' + 3ℋ(1+c_s²)Φ' + [3ℋ²(c_s² − w) + c_s²p²]Φ = 0,
#     g'' + (k² − a''/a) g = 0,          a''/a = ℋ²(1 − 3w)/2,   g = a h,
#
# (Kohri & Terada, arXiv:1804.08577, eqs. 7-11, with no entropy perturbation) and the wave is
# followed to today, so no "temperature at horizon entry" is needed.
#
# Neutrinos diffuse before they decouple, and their shear viscosity erases the waves in the
# plasma: Φ falls as exp(−p²/k_D²), with (Domènech & Chluba, arXiv:2503.13670, eqs. 2.2, 2.5)
#
#     k_D⁻² = ∫ dη 2η_s/[3a(ρ+P)],   η_s = (3ζ(3)/10π²) Σ_α 1/y_α /(G_F² T).
#
# η_s is the relaxation-time value for Fermi-Dirac neutrinos that scatter at the rate
# Γ_α = y_α G_F² p T⁴, y = 1.27 (ν_e), 0.92 (ν_μ, ν_τ) (Abazajian, Fuller & Patel,
# astro-ph/0101524, eq. 6.8). Those rates count e± and neutrinos as targets, which is right
# below 20 MeV. Neutrinos free-stream after 1.5 MeV, so wavenumbers that enter the horizon
# around or after that, k ≲ 10⁵/Mpc, are outside this treatment.

using LinearAlgebra: mul!
using QuadGK: gauss
import Interpolations
using Interpolations: interpolate, FritschCarlsonMonotonicInterpolation
using SpecialFunctions: sinint, cosint
using StaticArrays: SVector

"""
    PlasmaHistory(c::Cosmology)

Conformal expansion history of the Standard Model plasma: splines in ln η of ln a, ℋη, w,
c_s² and the damping scale of the neutrinos. The entropy density of [`g_star_s`](@ref) fixes the thermodynamics. Above 5 MeV,
where everything shares one temperature, dρ = T ds gives ρ, w = Ts/ρ − 1 and
c_s² = d ln T/d ln s. Below, where the neutrinos have their own temperature, w and c_s²
follow from energy conservation along the expansion.
"""
struct PlasmaHistory{L,Q,F,T<:Real}
    lnη::Tuple{Float64,Float64}
    lna::L
    state::Q                  # (ℋη, w, c_s²) in one table
    kD⁻²::F
    # ln T₀/T_ref. The tables are for T_ref; with another temperature today a ∝ T₀, η ∝ 1/T₀
    # and k_D⁻² ∝ T₀⁻² at the same temperature of the plasma, and nothing else changes.
    shift::T
end

const _T_ONE_FLUID = 5.0          # MeV

function PlasmaHistory(c::Cosmology; n=20_000)
    x = range(first(_GSTAR.lnT), last(_GSTAR.lnT); length=length(_GSTAR.lnT))
    T = exp.(x)
    dx = step(x)
    spline(y) = cubic_spline_interpolation(x, y; extrapolation_bc=Interpolations.Line())
    slope(f) = [Interpolations.gradient(f, t)[1] for t in x]
    lngs = _GSTAR.s.(x)
    lna = log(Constants.K_to_eV * 1e-6 * _TCMB_REF) .- x .+ (log(_g_s_today) .- lngs) ./ 3
    # energy density in units of (π²/30) MeV⁴
    ρ = @. exp(_GSTAR.ρ(x) + 4x)
    i0 = findfirst(>=(_T_ONE_FLUID), T)
    s = @. (4 / 3) * exp(lngs + 3x)
    Ts = spline(s .* T)                                   # dP/dlnT = T s
    P = zeros(length(x))
    P[i0] = s[i0] * T[i0] - ρ[i0]
    z, wz = gauss(5)
    for i in i0+1:length(x)
        P[i] = P[i-1] + dx / 2 * sum(wz .* Ts.(x[i] - dx / 2 .+ dx / 2 .* z))
        ρ[i] = s[i] * T[i] - P[i]
    end
    dlna = slope(spline(lna))
    w = @. -1 - $slope($spline(log(ρ))) / dlna / 3
    dw = slope(spline(w)) ./ dlna
    cs2 = @. w - dw / (3 * (1 + w))
    hot = i0:length(x)
    w[hot] .= P[hot] ./ ρ[hot]
    cs2[hot] .= 1 ./ (3 .+ slope(_GSTAR.s)[hot])

    # conformal time: dη = dln a/ℋ, ℋ ∝ a √ρ
    # H²a⁴ of the radiation present at the cold end; h drops out
    today = Constants.Ω_γ(_TCMB_REF, 1.0) * g_star_ρ(2e-3) / 2 * (_g_s_today / g_star_s(2e-3))^(4 / 3)
    ρc = today * exp(-4 * lna[1])
    lnH0 = log(Constants.H0_in_invMpc(1.0))
    lnℋ = @. lnH0 + lna + (log(ρc) + log(ρ / ρ[1])) / 2
    lna_of, lnℋ_of = spline(lna), spline(lnℋ)
    η = zeros(length(x))
    η[end] = exp(-lnℋ[end])                                # pure radiation before the table
    for i in length(x)-1:-1:1
        t = x[i] + dx / 2 .+ dx / 2 .* z
        f = [-Interpolations.gradient(lna_of, u)[1] * exp(-lnℋ_of(u)) for u in t]
        η[i] = η[i+1] + dx / 2 * sum(wz .* f)
    end
    # neutrino diffusion; a³(ρ+P) = a³Ts in MeV⁴
    ζ3 = 1.2020569031595942
    G_F = 1.1663787e-11                                    # MeV⁻²
    ħc = 197.3269804e-15 / Constants.Mpc_SI                # MeV Mpc
    visc = 0.3 * ζ3 / π^2 * (1 / 1.27 + 2 / 0.92) / G_F^2  # η_s T
    dkD(u) = begin
        t = exp(u)
        t < 1.5 && return 0.0
        rate = 2visc / t / (3 * exp(lna_of(u)) * (2π^2 / 45) * exp(_GSTAR.s(u)) * t^4) * ħc
        -Interpolations.gradient(lna_of, u)[1] * exp(-lnℋ_of(u)) * rate
    end
    kD⁻² = zeros(length(x))
    for i in length(x)-1:-1:1
        t = x[i] + dx / 2 .+ dx / 2 .* z
        kD⁻²[i] = kD⁻²[i+1] + dx / 2 * sum(wz .* dkD.(t))
    end
    # resample uniformly in ln η
    lnη = reverse(log.(η))
    grid = range(lnη[1], lnη[end]; length=n)
    x_of = interpolate(lnη, reverse(collect(x)), FritschCarlsonMonotonicInterpolation())
    xs = x_of.(grid)
    lnη_of = spline(log.(η))                               # polish the inversion
    for _ in 1:3
        xs = [u - (lnη_of(u) - y) / Interpolations.gradient(lnη_of, u)[1] for (u, y) in zip(xs, grid)]
    end
    on(y) = cubic_spline_interpolation(grid, y; extrapolation_bc=Interpolations.Flat())
    wf, cf = spline(w), spline(cs2)
    Hη = exp.(lnℋ_of.(xs) .+ grid)
    shift = log(c.Tcmb / _TCMB_REF)
    PlasmaHistory((first(grid), last(grid)) .- _value(shift),
        cubic_spline_interpolation(grid, lna_of.(xs); extrapolation_bc=Interpolations.Line()),
        on(SVector.(Hη, wf.(xs), cf.(xs))), on(spline(kD⁻²).(xs)), shift)
end

"exp(−p²/k_D²) at conformal time η"
_damping(H::PlasmaHistory, p, η) = exp(-(p / exp(H.shift))^2 * H.kD⁻²(log(η) + H.shift))
_damping(::Any, p, η) = 1.0

"Pure radiation with the same interface, for testing against the analytic kernel."
struct RadiationHistory{T<:Real}
    a′::T
end
# number type of the background
_number(H::PlasmaHistory) = typeof(H.shift)
_number(::RadiationHistory{T}) where {T} = T

@inline function _plasma(H::PlasmaHistory, η)
    Hη, w, cs2 = H.state(log(η) + H.shift)
    (; ℋ=Hη / η, w, cs2)
end
@inline _plasma(::RadiationHistory, η) = (; ℋ=1 / η, w=1 / 3, cs2=1 / 3)
_scale_factor(H::PlasmaHistory, η) = exp(H.lna(log(η) + H.shift) + H.shift)
_scale_factor(H::RadiationHistory, η) = H.a′ * η

# Gauss-Legendre panels: geometric from η0, then of fixed width Δ
function _time_nodes(η0, ηc, Δ; ratio=1.25, order=12)
    e = [η0]
    while e[end] < ηc
        push!(e, min(e[end] * ratio, e[end] + Δ, ηc))
    end
    z, w = gauss(order)
    η = [(e[i] + e[i+1]) / 2 + (e[i+1] - e[i]) / 2 * t for i in 1:length(e)-1 for t in z]
    wη = [(e[i+1] - e[i]) / 2 * t for i in 1:length(e)-1 for t in w]
    η, wη
end

# Φ and y = Φ + Φ'/ℋ per unit ζ on the nodes, and the amplitude D of the solution they
# continue into once the plasma is pure radiation again,
#
#     Φ = Re[D e^{iz}(z⁻² + i z⁻³)],   y = Re[D e^{iz}(i z⁻¹ − 2z⁻² − 2i z⁻³)],   z = pt/√3,
#
# with t = 1/ℋ. These are exact for w = c_s² = 1/3.
function _potential(H, p, η, ηc; reltol)
    start = _plasma(H, η[1])
    f0 = (3 + 3start.w) / (5 + 3start.w)
    sol = solve(ODEProblem(_potential_rhs, SVector(f0, zero(f0)), (η[1], ηc), (H, p)), Vern9();
        reltol, abstol=1e-16, saveat=vcat(η, ηc), maxiters=10^7)
    n = length(η)
    fade = [_damping(H, p, t) for t in η]
    Φ = [fade[i] * sol.u[i][1] for i in 1:n]
    y = [fade[i] * (sol.u[i][1] + sol.u[i][2] / _plasma(H, η[i]).ℋ) for i in 1:n]
    t = 1 / _plasma(H, ηc).ℋ
    z = p * t / sqrt(3)
    hΦ = cis(z) * complex(z^-2, z^-3)
    hy = cis(z) * complex(-2z^-2, 1 / z - 2z^-3)
    # Re[D hΦ] = Φ, Re[D hy] = y
    a, b = sol.u[end][1], sol.u[end][1] + sol.u[end][2] * t
    det = real(hΦ) * -imag(hy) + imag(hΦ) * real(hy)
    Φ, y, _damping(H, p, ηc) * complex((a * -imag(hy) + b * imag(hΦ)) / det, (real(hΦ) * b - real(hy) * a) / det)
end
@inline function _potential_rhs(u, (H, p), η)
    q = _plasma(H, η)
    SVector(u[2], -3q.ℋ * (1 + q.cs2) * u[2] - (3q.ℋ^2 * (q.cs2 - q.w) + q.cs2 * p^2) * u[1])
end
@inline _tensor_rhs(u, (H, k), η) =
    (q = _plasma(H, η); SVector(u[2], (q.ℋ^2 * (1 - 3q.w) / 2 - k^2) * u[1]))

# Xⁿ⁻¹ ∫_X^∞ e^{iω(t−X)} t⁻ⁿ dt for n = 1…5
@inline function _osc_integrals(ω, X)
    r = ω * X
    if abs(r) > 40                    # downwards from large n, where it is stable
        e = complex(0.0, 1 / r)
        for n in 34:-1:6
            e = im / r - im * n / r * e
        end
        e5 = im / r - 5im / r * e
        e4 = im / r - 4im / r * e5
        e3 = im / r - 3im / r * e4
        e2 = im / r - 2im / r * e3
        return (im / r - im / r * e2, e2, e3, e4, e5)
    end
    z = max(abs(r), 1e-300)
    e1 = cis(-r) * complex(-cosint(z), sign(r) * (π / 2 - sinint(z)))
    e2 = 1 + im * r * e1
    e3 = (1 + im * r * e2) / 2
    e4 = (1 + im * r * e3) / 3
    (e1, e2, e3, e4, (1 + im * r * e4) / 4)
end

# Coefficients of t⁻¹…t⁻⁵ in t(2ΦΦ + yy) for the pair of waves with z = Pt and z = Qt.
# A negative P stands for the complex conjugate wave.
@inline function _source_series(P, Q)
    f(R) = (complex(0.0, 1 / R), -2 / R^2, complex(0.0, -2 / R^3))
    a, b = f(P), f(Q)
    g2, h2 = 1 / P^2, 1 / Q^2
    g3, h3 = complex(0.0, 1 / P^3), complex(0.0, 1 / Q^3)
    (a[1] * b[1], a[1] * b[2] + a[2] * b[1],
        a[1] * b[3] + a[2] * b[2] + a[3] * b[1] + 2g2 * h2,
        a[2] * b[3] + a[3] * b[2] + 2 * (g2 * h3 + g3 * h2), a[3] * b[3] + 2g3 * h3)
end

# ∫_X^∞ dt e^{ik(t−X)} t (2ΦΦ + yy) for one pair of waves, phases of the source included
@inline function _tail(k, P, Q, X)
    κ, e = _source_series(P, Q), _osc_integrals(k + P + Q, X)
    cis((P + Q) * X) *
    (κ[1] * e[1] + (κ[2] * e[2] + (κ[3] * e[3] + (κ[4] * e[4] + κ[5] * e[5] / X) / X) / X) / X)
end

# What multiplies −ln|ω| + iπ/2 sgn ω in that integral: Σ κₙ (iω)ⁿ⁻¹/(n−1)!
@inline function _log_coefficient(k, P, Q)
    κ, x = _source_series(P, Q), im * (k + P + Q)
    κ[1] + x * (κ[2] + x / 2 * (κ[3] + x / 3 * (κ[4] + x / 4 * κ[5])))
end
@inline _resonance_log(x) = complex(-log(max(abs(x), 1e-300)), sign(x) * π / 2)

"""
    PlasmaKernel

The induced-wave kernel for one wavenumber `k` on a given expansion history, built by
[`sigw_kernel`](@ref). `kernel(p, q)` is the oscillation average of a²I²(p/k, q/k) today,
with I the kernel of Kohri & Terada eq. (15).

Its two time integrals have the form C(p,q) = R(p,q) + Re[D*(p) D*(q) b κ(p,q) L(ω)], where
L(ω) = −ln|ω/k| + iπ/2 sgn ω and ω = k − (p+q)/√3 vanishes on the resonance. `R` and `D*` are
smooth and are interpolated with six points; κ is a polynomial, and L is evaluated as it is.
The resonance needs both wavenumbers above 0.366k. When one is below 0.15k the split would
only add large terms that cancel, so there C itself is interpolated.
"""
struct PlasmaKernel{T<:Real}
    k::Float64
    x0::Float64                      # grid p = k ln(1 + eˣ): logarithmic below k, linear above
    dx::Float64
    R1::Matrix{T}
    R2::Matrix{T}
    C1::Matrix{T}
    C2::Matrix{T}
    B::Vector{Complex{T}}
    b::NTuple{2,Complex{T}}
    m::NTuple{3,T}             # averages of g₁², g₁g₂, g₂² times k²
end

"A fine table for p + q < 10k and a coarse one above, from [`sigw_kernel`](@ref)."
struct SplitKernel{T<:Real}
    k::Float64
    near::PlasmaKernel{T}
    far::PlasmaKernel{T}
end
const _InducedKernel = Union{PlasmaKernel,SplitKernel}
@inline _table(K::PlasmaKernel, p, q) = K
@inline _table(K::SplitKernel, p, q) = p + q < 10K.k ? K.near : K.far
(K::SplitKernel)(p, q) = _table(K, p, q)(p, q)

# Lagrange weights for six equally spaced points at offset t ∈ [0,1] from the third one
@inline function _lagrange6(t)
    a, b, c, d, e, f = t + 2, t + 1, t, t - 1, t - 2, t - 3
    (-b * c * d * e * f / 120, a * c * d * e * f / 24, -a * b * d * e * f / 12,
        a * b * c * e * f / 12, -a * b * c * d * f / 24, a * b * c * d * e / 120)
end
# the table is uniform in ln(e^{p/k} - 1), which is p/k where that is large
@inline _log_expm1(r) = r > 30 ? r : log(expm1(r))
@inline _softplus(x) = x > 30 ? x : log1p(exp(x))
@inline function _stencil(K::PlasmaKernel, p)
    t = (_log_expm1(p / K.k) - K.x0) / K.dx
    0 <= t <= length(K.B) - 1 || throw(ArgumentError("the kernel for k = $(K.k) does not reach the source wavenumber $p"))
    i = clamp(floor(Int, t), 2, length(K.B) - 4)
    i, _lagrange6(t - i)
end

# time averages of a²I(p,q)I(p′,q′) today; a h = k (g₁ C₂ − g₂ C₁)
@inline _average(K::PlasmaKernel, (C1, C2), (D1, D2)) =
    K.m[1] * C2 * D2 - K.m[2] * (C1 * D2 + C2 * D1) + K.m[3] * C1 * D1
(K::PlasmaKernel)(p, q) = (C = _time_integrals(K, p, q); _average(K, C, C))

function _time_integrals(K::PlasmaKernel{T}, p, q) where {T}
    i, a = _stencil(K, p)
    j, b = _stencil(K, q)
    split = min(p, q) > 0.15 * K.k
    T1, T2 = split ? (K.R1, K.R2) : (K.C1, K.C2)
    C1 = C2 = zero(T)
    @inbounds for n in 1:6
        r1 = r2 = zero(T)
        for m in 1:6
            r1 += a[m] * T1[i+m-2, j+n-2]
            r2 += a[m] * T2[i+m-2, j+n-2]
        end
        C1 += b[n] * r1
        C2 += b[n] * r2
    end
    if split
        Bp = Bq = zero(Complex{T})
        @inbounds for m in 1:6
            Bp += a[m] * K.B[i+m-2]
            Bq += b[m] * K.B[j+m-2]
        end
        P, Q = -p / sqrt(3), -q / sqrt(3)
        L = Bp * Bq * _log_coefficient(K.k, P, Q) * _resonance_log(1 + (P + Q) / K.k)
        C1 += real(L * K.b[1])
        C2 += real(L * K.b[2])
    end
    C1, C2
end

"""
    sigw_kernel(H, k, prange; dx = 0.03, x_c = 400, reltol = 1e-8, backend = nothing)

`PlasmaKernel` on background `H` for wavenumber `k` and source wavenumbers in
`prange = (pmin, pmax)`, all in 1/Mpc. The time integral is done numerically up to
`k η = x_c` and continued to infinity with the exact solution for a radiation background. `dx` is the
spacing of the table in units of k. With the defaults the spectrum is good to 0.1% for
10⁶-10⁷/Mpc (nHz) and to about 1% at higher frequencies.

The source is bilinear in the potentials, so the time integrals of all pairs are one matrix
product. `backend` (e.g. `CUDABackend()`) does that product on a GPU.
"""
function sigw_kernel(H, k, (pmin, pmax); dx=0.03, x_c=400.0, kwargs...)
    (pmax < 7k || pmin > 4k) && return _plasma_kernel(H, k, (pmin, pmax); dx, x_c, kwargs...)
    # Waves with p ≫ k drive h around their own horizon entry, kη ~ k/p, and their late
    # source is far from resonance: a coarser table and an earlier x_c are enough.
    SplitKernel(k, _plasma_kernel(H, k, (pmin, 6k); dx, x_c, kwargs...),
        _plasma_kernel(H, k, (4k, pmax); dx=max(dx, 0.1), x_c=min(x_c, 60.0), kwargs...))
end

function _plasma_kernel(H, k, prange; dx, x_c, reltol=1e-8, backend=nothing)
    x0 = _log_expm1(prange[1] / k) - 3dx
    m = ceil(Int, (_log_expm1(prange[2] / k) - x0) / dx) + 5
    m <= 10_000 || throw(ArgumentError("sources up to $(prange[2] / k) k need a table of $m² times; raise k or dx"))
    p = [k * _softplus(x0 + (i - 1) * dx) for i in 1:m]
    η0, ηc = 1e-3 / max(k, p[end]), x_c / k
    H isa PlasmaHistory && log(ηc) > H.lnη[2] &&
        throw(ArgumentError("k = $k 1/Mpc is still sourced below 2 keV; too small for this kernel"))
    η, wη = _time_nodes(η0, ηc, 4π / (k + 2 * p[end] / sqrt(3)))
    n = length(η)
    T = _number(H)

    # two homogeneous solutions with Wronskian −k
    s0, c0 = sincos(k * η0)
    modes = map((SVector{2,T}(s0, k * c0), SVector{2,T}(c0, -k * s0))) do u0
        solve(ODEProblem(_tensor_rhs, u0, (η0, ηc), (H, k)), Vern9(); reltol, abstol=1e-14,
            saveat=vcat(η, ηc), maxiters=10^7)
    end
    Φ, y = zeros(T, n, m), zeros(T, n, m)
    D = zeros(Complex{T}, m)
    Threads.@threads :greedy for j in 1:m
        Φj, yj, D[j] = _potential(H, p[j], η, ηc; reltol)
        Φ[:, j] .= Φj
        y[:, j] .= yj
    end
    w = [_plasma(H, t).w for t in η]
    a = [_scale_factor(H, t) for t in η]
    last_ = _plasma(H, ηc)
    X, a′ = 1 / last_.ℋ, _scale_factor(H, ηc) * last_.ℋ
    wave = map(sol -> complex(sol.u[end][1], -sol.u[end][2] / k), modes)
    Dc = conj.(D)
    parts = map(modes, wave) do sol, G
        f = [wη[i] * sol.u[i][1] * a[i] for i in 1:n]
        S = zeros(T, m, m)
        J = _bilinear(backend, Φ, 2 .* f, y, f .* 4 ./ (3 .* (1 .+ w)))
        bG = a′ / 4 * G * cis(-k * X)
        Threads.@threads :greedy for j in 1:m
            for i in 1:j
                # the pairs that interpolation inside |p − q| < k < p + q can reach
                (p[j] - p[i] < (1 + 6.01dx) * k && p[i] + p[j] > (1 - 6.01dx) * k) || continue
                P, Q = p[i] / sqrt(3), p[j] / sqrt(3)
                t = D[i] * D[j] * _tail(k, P, Q, X) + D[i] * Dc[j] * _tail(k, P, -Q, X) +
                    Dc[i] * D[j] * _tail(k, -P, Q, X) + Dc[i] * Dc[j] * _tail(k, -P, -Q, X)
                J[i, j] += real(a′ / 4 * G * t)
                S[i, j] = real(bG * Dc[i] * Dc[j] * _log_coefficient(k, -P, -Q) *
                               _resonance_log(1 - (P + Q) / k))
            end
        end
        for j in 1:m, i in j+1:m
            J[i, j] = J[j, i]
            S[i, j] = S[j, i]
        end
        (J, J .- S)
    end
    avg(a, b) = (a[1] * b[1] + a[2] * b[2] / k^2) / 2
    u1, u2 = modes[1].u[end], modes[2].u[end]
    PlasmaKernel(k, x0, dx, parts[1][2], parts[2][2], parts[1][1], parts[2][1], Dc, wave .* (a′ / 4 * cis(-k * X)),
        k^2 .* (avg(u1, u1), avg(u1, u2), avg(u2, u2)))
end

# Φᵀ diag(w1) Φ + yᵀ diag(w2) y
function _bilinear(::Nothing, Φ, w1, y, w2)
    J = Φ' * (w1 .* Φ)
    mul!(J, y', w2 .* y, 1.0, 1.0)
end

"""
    sigw_today(H, weight, k, c; ksupp, umax = 80, rtol = 1e-5, kwargs...)

Ω_GW,0(k)h² on background `H` for a source `weight(p, q)` in place of 𝒫_ζ(p)𝒫_ζ(q)
(Kohri & Terada eqs. 6 and 14), where `weight` vanishes outside `ksupp`. Source wavenumbers
up to `umax`·k are kept. `kwargs` go to [`sigw_kernel`](@ref).
"""
function sigw_today(H, weight, k, c::Cosmology; ksupp, umax=80.0, rtol=1e-5, kwargs...)
    lo, hi = max(ksupp[1], 1e-3k), min(ksupp[2], umax * k)
    (hi > lo && 2hi > k) || return 0.0
    K = sigw_kernel(H, k, (lo, hi); kwargs...)
    # P_h = 4∫∫ du dv (…)² I² 𝒫𝒫 = 2∫∫ dt ds proj I² 𝒫𝒫 and Ω_GW = (k/aH)² P_h/24, at a = 1
    _sigw_quadrature(K, weight, k, lo, hi; rtol) * (k / _H0_Mpc(c))^2 / 12 * c.h^2
end

function _sigw_quadrature(K, weight, k, lo, hi; rtol)
    # Gauss panels in t that shrink towards the logarithm at t = √3 − 1
    tr, tmax = sqrt(3) - 1, 2hi / k - 1
    tmin = max(0.0, 2lo / k - 1)
    near = 10.0 .^ (-7:0.75:-0.25)
    folds = range(log(1 + tmin), log(1 + tmax); length=2 + ceil(Int, 2log((1 + tmax) / (1 + tmin))))
    e = sort(unique(clamp.(vcat(exp.(folds) .- 1, tr .- tr .* near, tr, tr .+ near), tmin, tmax)))
    I, previous = 0.0, NaN
    for order in (12, 24, 48, 96, 192)
        I = _sigw_integral(K, weight, k, lo, hi, e, order)
        _magnitude(I - previous) <= rtol * _magnitude(I) && break
        order == 192 && @warn "induced waves: integral not converged to rtol" k change = I / previous - 1
        previous = I
    end
    I
end

function _sigw_integral(K::F, weight::W, k, lo, hi, e, order) where {F,W}
    z, w = gauss(order)
    inside = clamp(k, lo, hi)
    R = typeof(float(K(inside, inside) * weight(inside, inside)))
    part = zeros(R, length(e) - 1, order)
    Threads.@threads for n in 1:order
        for m in 1:length(e)-1
            t = (e[m] + e[m+1]) / 2 + (e[m+1] - e[m]) / 2 * z[n]
            # |s| ≤ 1 with both wavenumbers inside (lo, hi); the integrand is even in s
            top = min(1.0, t + 1 - 2lo / k, 2hi / k - t - 1)
            top <= 0 && continue
            acc = zero(R)
            for half in (0.0, 0.5), j in 1:order
                s = top * (half + (1 + z[j]) / 4)
                p, q = k * (t + s + 1) / 2, k * (t - s + 1) / 2
                wt = weight(p, q) + weight(q, p)
                wt == 0 || (acc += w[j] * _kt_proj(t, s) * K(p, q) * wt)
            end
            part[m, n] = w[n] * (e[m+1] - e[m]) / 2 * top / 4 * acc
        end
    end
    sum(part)
end

# The product of kernels of the connected diagrams, like `_sigw_II` but in the real plasma,
# scaled so that the sums give Ω_GW,0 h². Below 10⁻³k the kernel no longer depends on p.
function _plasma_II(K::_InducedKernel, c::Cosmology)
    k, norm = K.k, (K.k / _H0_Mpc(c))^2 * c.h^2 / 32
    leg(u, v) = 4u^2 - (u^2 - v^2 + 1)^2
    # the wave at x_c differs between the tables, so refer both to the near one
    C(u, v) = (p = k * max(u, 1e-3); q = k * max(v, 1e-3); _time_integrals(_table(K, p, q), p, q))
    near = K isa SplitKernel ? K.near : K
    (u, v, u′, v′) -> norm * leg(u, v) * leg(u′, v′) * _average(near, C(u, v), C(u′, v′))
end

# Smallest wavenumber (1/Mpc) for which the plasma can be treated as one viscous fluid
const _K_PLASMA = 1e5
