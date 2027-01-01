"""
Primordial black holes: the mass fraction of the universe collapsing into black
holes when enhanced curvature perturbations re-enter the horizon during
radiation domination, and the resulting present-day abundance and mass function.

The calculation follows Young, Musco & Byrnes (arXiv:1904.00984) — the
treatment that keeps the pieces the abundance is exponentially sensitive to:

  * the **non-linear relation** between the (Gaussian) curvature perturbation
    and the top-hat-smoothed density contrast, δ_m = δ_l − (3/8)δ_l² — using
    the linear relation overstates the abundance by orders of magnitude;
  * **peaks theory** (rather than Press–Schechter) for the number density of
    rare peaks;
  * **critical collapse**, M = 𝒦 M_H (δ_m − δ_c)^γ with γ ≃ 0.36, so each
    horizon mass produces a spectrum of black-hole masses;
  * the simulation-calibrated **threshold** δ_c (0.41–2/3 depending on the
    density profile; 0.55 is the representative value for smooth peaks) with
    the type-I branch δ_l < 4/3 enforced exactly.

The linear component of the smoothed density contrast has variance

    σ²(r_m) = (16/81) ∫ dk/k (k r_m)⁴ W̃²(k r_m) T²(k r_m) 𝒫_ζ(k),

with W̃ the top-hat window and T the linear radiation-era transfer function,
and the peak-scale moment μ² carries an extra k². The collapsing fraction at
one horizon scale is the ν-integral of eq. (30) of the paper, with its normalisation corrected (see [`pbh_β`](@ref)), and the total
present-day abundance integrates over horizon masses with the (M_eq/M_H)^{1/2}
growth weight. Everything takes an arbitrary 𝒫_ζ callable — including an
`InflatonSpectrum` — so the same primordial object feeds the CMB, the induced
gravitational waves, and the black holes.

Black holes lighter than ~5×10¹⁴ g have evaporated by today; they are excluded
from `f_pbh` (never report a present-day dark-matter fraction for them).
"""

using QuadGK: quadgk

# top-hat window and linear RD transfer function (paper eqs. 21-22)
@inline _pbh_W(x) = 3 * (sin(x) - x * cos(x)) / x^3
@inline _pbh_T(x) = (y = x / sqrt(3); 3 * (sin(y) - y * cos(y)) / y^3)
# the sinc window that shows up when the curvature field itself (not its
# gradient) is volume-averaged — the ζ-average in the compaction variances
@inline _pbh_Ws(x) = x == 0 ? 1.0 : sin(x) / x

"""
Integration limits in ln k for the scale `r_m`: pieces of unit width, which find a peak that is not much narrower, and the
wavenumbers `breaks`.
"""
function _pbh_segments(r_m, breaks)
    lo, hi = log(1e-4 / r_m), log(40.0 / r_m)
    inside = [log(k) for k in breaks if lo < log(k) < hi]
    sort!(unique!(vcat(range(lo, hi; length=ceil(Int, hi - lo) + 1), inside)))
end

"""
    pbh_moments(Pζ, r_m; breaks = (), rtol = 1e-6) -> (σ², μ²)

The variance σ² and peak-scale moment μ² of the linear top-hat-smoothed density
contrast at horizon scale `r_m` (Mpc), for dimensionless primordial spectrum
`Pζ(k)` (paper eqs. 20 and 28). The integrand support is k r_m ~ O(1); the
window+transfer product cuts it off well before k r_m ~ 40.

A peak much narrower than Δln k = 0.1 can fall between the points of the quadrature, which then returns zero. Give the
wavenumbers of its edges as `breaks`; all functions for black holes take them.
"""
function pbh_moments(Pζ, r_m; breaks=(), rtol=1e-6)
    segs = _pbh_segments(r_m, breaks)
    fσ(u) = (k = exp(u); x = k * r_m; x^4 * _pbh_W(x)^2 * _pbh_T(x)^2 * Pζ(k))
    fμ(u) = (k = exp(u); fσ(u) * k^2)
    σ2 = (16 / 81) * quadgk(fσ, segs...; rtol)[1]
    μ2 = (16 / 81) * quadgk(fμ, segs...; rtol)[1]
    (σ2, μ2)
end

"""
    pbh_β(Pζ, r_m; δc = 0.55, K = 4.0, γ = 0.36, breaks = (), rtol = 1e-6)

The mass fraction of the universe collapsing to black holes at horizon scale
`r_m`, weighted by the critical-collapse mass ratio:

    β = ∫ dν (𝒦/3π) (νσ − (3/8)(νσ)² − δ_c)^γ (μ r_m/√3σ)³ (ν³ − 3ν) e^{−ν²/2}

between ν_c = δ_{c,l−}/σ (the critical linear amplitude, eq. 23 of the paper) and 4/(3σ)
(the type-I upper bound). Returns 0 when the threshold is unreachable.

Eq. 30 of the paper lacks the 1/√3: μ² is the variance of the whole gradient, and each of its three components has a
third of it (Bardeen et al. 1986). The paper's β is 3√3 = 5.2 times too large. ν³ − 3ν counts the maxima in
random fields to 5% from ν = 3, where the leading term ν³ is 30% high.
"""
function pbh_β(Pζ, r_m; δc=0.55, K=4.0, γ=0.36, breaks=(), rtol=1e-6)
    δc < 2 / 3 || throw(ArgumentError("δc must be < 2/3 (the type-I maximum)"))
    _pbh_fraction(_pbh_peaks(Pζ, r_m; breaks, rtol), δc, K, γ; rtol)
end

"Peaks per unit linear amplitude l = νσ at the horizon scale `r_m`, such that β = ∫ dl M(l)/M_H · this."
function _pbh_peaks(Pζ, r_m; breaks=(), rtol=1e-6)
    σ2, μ2 = pbh_moments(Pζ, r_m; breaks, rtol)
    σ2 >= 0 || throw(ArgumentError("the primordial spectrum is negative"))
    σ2 == 0 && return l -> zero(σ2 * l)
    σ = sqrt(σ2)
    # (μ/(aH √3σ))³ with aH = 1/r_m
    norm = (μ2 * r_m^2 / 3σ2)^(3 / 2) / (3π * σ)
    l -> (ν = l / σ; norm * max(ν^3 - 3ν, 0) * exp(-ν^2 / 2))
end

"""
∫ dl (M/M_H)^`power` count(l) over the type-I branch, for black holes of mass M = 𝒦 M_H (δ - δ_c)^γ above `mmin`·M_H, with
δ = l - l²/4Φ. `power = 1` is the collapsed fraction β, 2 over 1 the mean of M/M_H in it.
"""
function _pbh_fraction(count, δc, K, γ; Φ=2 / 3, mmin=0.0, power=1, rtol=1e-6)
    δmin = δc + (mmin / K)^(1 / γ)
    δmin < Φ || return zero(count(Φ) * K * δc)
    lmin = 2Φ * (1 - sqrt(1 - δmin / Φ))
    _integral(lmin, 2Φ; rtol) do l
        over = l - l^2 / 4Φ - δc
        over > 0 ? (K * over^γ)^power * count(l) : zero(K * count(l))
    end
end

# --- local non-Gaussianity: threshold statistics on the compaction function --
#
# Everything above assumes a Gaussian curvature field. The abundance is
# exponentially sensitive to the tail of that field, so any primordial
# non-Gaussianity — a curvaton, a USR feature — moves β by orders of magnitude
# and cannot be neglected for a serious PBH prediction. We follow Ferrante,
# Franciolini, Iovino & Urbano (arXiv:2211.01728), who compute β exactly for a
# generic local relation ζ = F(ζ_G) by working with the compaction function
# rather than the density contrast directly.
#
# The linear compaction is 𝒞₁ = 𝒞_G · F'(ζ_G) and the full (non-linear)
# compaction is 𝒞 = 𝒞₁ − (1/4Φ)𝒞₁² (their eqs. 44, 47, 48), with Φ = 2/3 in
# radiation so that 1/4Φ = 3/8 — the same non-linear map already used above,
# now carrying the intrinsic NG through F'. Both 𝒞_G and ζ_G are Gaussian and
# correlated; the abundance is the two-dimensional tail integral (eq. 56)
#
#     β = ∫_𝒟 𝒦(𝒞 − 𝒞_th)^γ P_G(𝒞_G, ζ_G) d𝒞_G dζ_G,
#
# over the type-I domain 𝒟 = {𝒞 > 𝒞_th ∧ 𝒞₁ < 2Φ}. When F(ζ_G) = ζ_G the map
# F' ≡ 1 and this collapses to the Gaussian compaction-threshold result.

# bivariate PDF of the linear compaction 𝒞_G and the curvature ζ_G, eq. (57):
# a correlated Gaussian with variances σ_c², σ_r² and correlation γ_cr.
@inline function _pbh_pg(CG, ζG, σc, σr, γcr)
    z = CG / σc - γcr * ζG / σr
    inv(2π * σc * σr * sqrt(1 - γcr^2)) *
    exp(-ζG^2 / (2σr^2)) * exp(-z^2 / (2 * (1 - γcr^2)))
end

"""
    pbh_compaction_variances(Pζ, r_m; Φ = 2/3, breaks = (), rtol = 1e-6) -> (σ_c², σ_cr², σ_r²)

The three second moments of the compaction/curvature pair at horizon scale
`r_m` (Mpc), for dimensionless primordial spectrum `Pζ(k)` — Ferrante et al.
eqs. (50)–(52):

    σ_c²  = (4Φ²/9) ∫ dk/k (k r_m)⁴ W² T² 𝒫_ζ,
    σ_cr² = (2Φ/3)  ∫ dk/k (k r_m)² W Wₛ T² 𝒫_ζ,
    σ_r²  =         ∫ dk/k          Wₛ² T² 𝒫_ζ,

with `W` the top-hat window, `Wₛ` the sinc (volume-average) window, `T` the RD
transfer function, and `Φ = 2/3` in radiation. `σ_c²` is by construction the
same integral as the σ² returned by [`pbh_moments`](@ref).
"""
function pbh_compaction_variances(Pζ, r_m; Φ=2 / 3, breaks=(), rtol=1e-6)
    segs = _pbh_segments(r_m, breaks)
    fc(u) = (k = exp(u); x = k * r_m; x^4 * _pbh_W(x)^2 * _pbh_T(x)^2 * Pζ(k))
    fcr(u) = (k = exp(u); x = k * r_m; x^2 * _pbh_W(x) * _pbh_Ws(x) * _pbh_T(x)^2 * Pζ(k))
    fr(u) = (k = exp(u); x = k * r_m; _pbh_Ws(x)^2 * _pbh_T(x)^2 * Pζ(k))
    σc2 = (4Φ^2 / 9) * quadgk(fc, segs...; rtol)[1]
    σcr2 = (2Φ / 3) * quadgk(fcr, segs...; rtol)[1]
    σr2 = quadgk(fr, segs...; rtol)[1]
    (σc2, σcr2, σr2)
end

# derivative F'(ζ_G) of the local map for the power-series parametrisation
# ζ = ζ_G + (3/5)f_NL ζ_G² + (9/25)g_NL ζ_G³ (eq. 3). The constant −σ² sometimes
# written into the f_NL term drops out of the derivative, so it never enters here.
@inline _pbh_dF(ζG, f_NL, g_NL) = 1 + (6 / 5) * f_NL * ζG + (27 / 25) * g_NL * ζG^2

"""
    pbh_β_ng(Pζ, r_m; f_NL = 0, g_NL = 0, dFdζ = nothing, δc = 0.55, K = 4.0,
             γ = 0.36, Φ = 2/3, ζmax = 12.0, breaks = (), rtol = 1e-6)

The PBH mass fraction at horizon scale `r_m` (Mpc) for a spectrum `Pζ(k)` with
local non-Gaussianity, via threshold statistics on the compaction function
(Ferrante et al. eq. 56). The curvature map ζ = F(ζ_G) enters only through its
derivative: pass a callable `dFdζ(ζ_G)` for the exact form (e.g. the curvaton
`F` of their eq. 4), or leave it `nothing` to use the `f_NL`/`g_NL` power
series. `δc` is the compaction threshold 𝒞_th (< Φ = 2/3), `ζmax` the smallest half-width of the
ζ_G integration in units of σ_r.

Reduces to the Gaussian compaction-threshold abundance when `f_NL = g_NL = 0`
(or `dFdζ ≡ 1`). Returns 0 when the threshold cannot be reached.

The threshold `δc` (= 𝒞_th) is held at its Gaussian, simulation-calibrated value,
following Ferrante et al., who show the *statistics* dominate the NG response.
The threshold itself also drifts under NG — a few percent for |f_NL| ≲ 𝒪(5)
(Kehagias, Musco & Riotto, arXiv:1906.07135), set by the sim-calibrated
shape→threshold relation. That drift is not modelled here; pass an NG-appropriate
`δc` if you want to fold it in.
"""
function pbh_β_ng(Pζ, r_m; f_NL=0.0, g_NL=0.0, dFdζ=nothing, δc=0.55, K=4.0,
    γ=0.36, Φ=2 / 3, ζmax=12.0, breaks=(), rtol=1e-6)
    δc < Φ || throw(ArgumentError("δc (= 𝒞_th) must be < Φ = $(Φ), the maximum compaction"))
    _pbh_fraction(_pbh_compactions(Pζ, r_m; f_NL, g_NL, dFdζ, Φ, ζmax, breaks, rtol), δc, K, γ; Φ, rtol)
end

"""
Integration limits in ζ_G/σ_r. 𝒞_G and ζ_G are correlated, almost completely for a narrow spectrum, and the integrand is then a
narrow ridge at the roots of `offset`, as far out as 𝒞₁/σ_c = `reach` and beyond. The ridges get limits of their own.
"""
function _pbh_ridge_edges(offset, reach, γcr, ζmax)
    top = max(ζmax, 2abs(reach))
    x = range(-top, top; length=2ceil(Int, 2top) + 1)
    edges = collect(range(-ζmax, ζmax; length=17))
    for i in 1:length(x)-1
        a, b = offset(x[i]), offset(x[i+1])
        isfinite(a) && isfinite(b) && a * b <= 0 || continue
        r = _bisect(offset, x[i], x[i+1]; tol=1e-12)
        slope = (offset(r + 1e-5) - offset(r - 1e-5)) / 2e-5
        isfinite(slope) && slope != 0 || continue
        append!(edges, r .+ min(sqrt(1 - γcr^2) / abs(slope), 1.0) .* (-12, -4, 0, 4, 12))
    end
    sort!(unique!(edges))
end

"Probability density of the linear compaction 𝒞₁ = 𝒞_G F'(ζ_G), to be used like [`_pbh_peaks`](@ref)."
function _pbh_compactions(Pζ, r_m; f_NL=0.0, g_NL=0.0, dFdζ=nothing, Φ=2 / 3, ζmax=12.0, breaks=(), rtol=1e-6)
    σc2, σcr2, σr2 = pbh_compaction_variances(Pζ, r_m; Φ, breaks, rtol)
    (σc2 ≤ 0 || σr2 ≤ 0) && return l -> zero(σc2 * l)
    σc, σr = sqrt(σc2), sqrt(σr2)
    γcr = σcr2 / (σc * σr)
    dF(ζG) = dFdζ === nothing ? _pbh_dF(ζG, f_NL, g_NL) : dFdζ(ζG)
    C1 -> quadgk(_pbh_ridge_edges(x -> _value(C1 / (dF(x * σr) * σc) - γcr * x), _value(C1 / σc), _value(γcr), ζmax) .* _value(σr)...; rtol) do ζG
        d = dF(ζG)
        d == 0 ? zero(C1 * σc * d) : _pbh_pg(C1 / d, ζG, σc, σr, γcr) / abs(d)
    end[1]
end

const _M_sun_g = 1.98841e33
const _M_evap_g = 5e14                 # evaporated by today below this

"""
    PBHAbundance

Present-day primordial-black-hole abundance: horizon wavenumbers `k` (1/Mpc),
horizon masses `M_H` (solar masses), the formation
fraction `β(M_H)`, the mean mass `M` of the black holes that form at each of them, weighted by mass, the mass function
`f[i] = dΩ_PBH/dln M / Ω_cdm` at the black-hole mass `M_H[i]`, zero where it has evaporated, and the
total `f_pbh = Ω_PBH/Ω_cdm` (counting only non-evaporated masses).
"""
struct PBHAbundance{T<:Real}
    k::Vector{Float64}
    M_H::Vector{T}
    β::Vector{T}
    M::Vector{T}
    f::Vector{T}
    f_pbh::T
    f_evaporated::T   # formation-weighted fraction below the evaporation floor
end
function PBHAbundance(k, columns::AbstractVector...; f_pbh, f_evaporated)
    T = mapreduce(v -> mapreduce(typeof, promote_type, v), promote_type, columns;
        init=promote_type(typeof(f_pbh), typeof(f_evaporated)))
    PBHAbundance{T}(k, columns..., f_pbh, f_evaporated)
end

"""
    pbh_abundance(Pζ, c::Cosmology; kmin, kmax, nk = 80, δc = 0.55, K = 4.0,
                  γ = 0.36, breaks = ())

Present-day PBH abundance for primordial spectrum `Pζ` over horizon scales
`kmin..kmax` (1/Mpc). A mode enters when k = aH in a Standard Model plasma of temperature
T(k) ([`horizon_temperature`](@ref)); the horizon mass is M_H = c³/(2GH). Black holes then
dilute as matter while the plasma keeps its entropy, so

    Ω_PBH = ∫ dln M_H β(M_H) ρ_r(T) a(T)³ / ρ_c0.

With constant g_* this is the familiar M_H ∝ k⁻² and ∫ dln M_H (M_eq/M_H)^{1/2} β.

One horizon mass makes black holes of many masses, M = 𝒦 M_H (δ − δ_c)^γ. The mass function sums over all horizon
masses between `kmin` and `kmax`, so the range should extend well above the masses of interest.
Masses below the evaporation floor (5×10¹⁴ g ≈ 2.5×10⁻¹⁹ M_⊙) never enter
`f_pbh`; what they would contribute is reported separately as `f_evaporated`.

`δc`, `K` and `γ` may be functions of the temperature T (MeV). The defaults are values for
pure radiation. Collapse gets easier while the plasma softens in the QCD transition, which
changes all three (Musco, Jedamzik & Young, arXiv:2303.07980); pass their values as functions
to include it, since β depends exponentially on the threshold.

Pass `f_NL`, `g_NL`, or a curvature map derivative `dFdζ` to include primordial
local non-Gaussianity; the formation fractions then come from [`pbh_β_ng`](@ref)
(compaction-threshold statistics) instead of the Gaussian peaks-theory `pbh_β`.
"""
function pbh_abundance(Pζ, c::Cosmology; kmin, kmax, nk=80, δc=0.55, K=4.0,
    γ=0.36, f_NL=0.0, g_NL=0.0, dFdζ=nothing, breaks=(), rtol=1e-6)
    ks = exp.(range(log(kmin), log(kmax); length=nk))
    Ts = [horizon_temperature(c, k) for k in ks]
    as = [_a_of_T(c, T) for T in Ts]
    # c³/(2GH) with H = k/a, in solar masses
    MH = @. as / ks * Constants.Mpc_SI * Constants.c_SI^2 / (2 * Constants.G_SI) / (_M_sun_g * 1e-3)
    # today's density per unit collapsed fraction at horizon entry
    dilution = [_Ω_radiation_at(c, T) / a for (T, a) in zip(Ts, as)]
    # the threshold parameters at each scale
    at(q) = q isa Number ? fill(float(q), nk) : float.(q.(Ts))
    δcs, Kc, γs = at(δc), at(K), at(γ)
    # any primordial NG routes through the compaction-threshold integral; the
    # Gaussian case keeps the lighter peaks-theory β
    ng = f_NL != 0 || g_NL != 0 || dFdζ !== nothing
    counts = [ng ? _pbh_compactions(Pζ, 1 / k; f_NL, g_NL, dFdζ, breaks, rtol) : _pbh_peaks(Pζ, 1 / k; breaks, rtol) for k in ks]
    fraction(i; kws...) = _pbh_fraction(counts[i], δcs[i], Kc[i], γs[i]; rtol, kws...)
    βs = [fraction(i) for i in 1:nk]
    Ms = [βs[i] > 0 ? MH[i] * fraction(i; power=2) / βs[i] : zero(MH[i] * βs[i]) for i in 1:nk]

    # Ω_PBH today (eq. 31), splitting evaporated from surviving masses
    M_floor = _M_evap_g / _M_sun_g
    alive = [fraction(i; mmin=M_floor / MH[i]) for i in 1:nk]
    lnMH = log.(MH)
    w = [abs(lnMH[min(i + 1, nk)] - lnMH[max(i - 1, 1)]) / 2 for i in 1:nk]
    Ω, Ωev = sum(w .* dilution .* alive), sum(w .* dilution .* (βs .- alive))

    # dβ/dln M at the mass M, from l(δ) with δ - δ_c = (M/𝒦M_H)^{1/γ}
    function per_lnM(i, M)
        over = (M / (Kc[i] * MH[i]))^(1 / γs[i])
        x = 1 - 3 * (δcs[i] + over) / 2
        x > 0 || return zero(βs[i])
        M / MH[i] * counts[i](4 / 3 * (1 - sqrt(x))) * over / (γs[i] * sqrt(x))
    end
    Ωcdm = Ω_c(c)
    f = [M > M_floor ? sum(w[i] * dilution[i] * per_lnM(i, M) for i in 1:nk) / Ωcdm : zero(Ω / Ωcdm) for M in MH]
    PBHAbundance(ks, MH, βs, Ms, f; f_pbh=Ω / Ωcdm, f_evaporated=Ωev / Ωcdm)
end
