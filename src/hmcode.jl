"""
HMcode-2020 non-linear matter power spectrum (Mead, Brieden, Tröster, Heymans
2021; arXiv:2009.01858), the augmented halo model. RMS ~2.5% against emulators,
the modern successor to Takahashi halofit.

The model sums a two-halo term (damped, de-wiggled linear theory) and a one-halo
term (the mass integral of squared halo profiles), smoothed at the transition:

    Δ²_HM(k) = [ Δ²_2H(k)^α + Δ²_1H(k)^α ]^{1/α}                          (eq 23)

Everything cosmology-dependent is parametrised through the linear-spectrum
shape and amplitude -- σ8 of the cold matter and the effective index at the
collapse scale -- rather than through h, Ω_m, w directly, which is what lets the
one fit span a wide model space. The spherical-collapse δ_c and Δ_v use the
Mead (2017) fits; the fitted parameters and every coefficient here are
transcribed from CAMB's `halofit.f90` (imead==3) -- see
the HMcode-2020 paper (arXiv:2009.01858), from which every coefficient here was transcribed.

Cold and total matter: σ(R), the mass function and the fitted parameters use the cold
(cdm+baryon) spectrum. For the total-matter spectrum with massive neutrinos the two-halo term
uses the total linear spectrum and the one-halo term is multiplied by (1 - f_ν)².
"""

using SpecialFunctions: sinint, cosint
using QuadGK: quadgk
using StaticArrays: SVector

const _RHO_CRIT_MSUN_MPC3 = 2.77536627e11   # ρ_crit,0 / h²  [M⊙ Mpc⁻³]

# --- growth --------------------------------------------------------------------

"""
Background of the halo model: `(Ωm, Ωde, ρde, w)`. HMcode is defined, and its coefficients
were fitted, on an expansion without radiation, because N-body simulations leave it out.
Matter includes the massive neutrinos.
"""
function _halo_background(c::Cosmology)
    de = filter(s -> s isa AbstractDarkEnergy, c.species)
    ρde(a) = sum(s -> ρ_over_ρc0(s, a), de; init=0.0)
    w_ρde(a) = sum(s -> w(s, a) * ρ_over_ρc0(s, a), de; init=0.0)
    (; Ωm=Ω_m(c), Ωde=ρde(1.0), ρde, w_ρde)
end
_halo_ΛCDM(b) = (Ωde = 1 - b.Ωm; (; b.Ωm, Ωde, ρde=a -> Ωde, w_ρde=a -> -Ωde))

_halo_E2(b, a) = b.Ωm / a^3 + b.ρde(a) + (1 - b.Ωm - b.Ωde) / a^2
_halo_Ωm(b, a) = b.Ωm / a^3 / _halo_E2(b, a)

"""
Linear growth on the background `b`, on a grid in ln a from a = 1e-4 to 1:

    g″ + (2 + dlnH/dlna) g′ = (3/2) Ω_m(a) g,    G = ∫₀ᵃ g da/a,

with g → a in matter domination. RK4. Returns the scale factors, `g` and `G`.
"""
function _halo_growth(b; n=1000)
    dlnH(a) = (-3b.Ωm / a^3 - 3 * (b.ρde(a) + b.w_ρde(a)) - 2 * (1 - b.Ωm - b.Ωde) / a^2) / 2 / _halo_E2(b, a)
    rhs(y, a) = SVector(y[2], 1.5 * _halo_Ωm(b, a) * y[1] - (2 + dlnH(a)) * y[2], y[1])
    x = range(log(1e-4), 0.0; length=n + 1)
    dx = step(x)
    a0 = first(x) |> exp
    f = 3 * (1 - _halo_Ωm(b, a0)) / 5                    # growing mode a^(1-f)
    y = SVector(a0^(1 - f), (1 - f) * a0^(1 - f), a0^(1 - f) / (1 - f)) .* one(rhs(SVector(1.0, 1.0, 1.0), 1.0)[2])
    ys = [y]
    for i in 1:n
        a1, am, a2 = exp(x[i]), exp(x[i] + dx / 2), exp(x[i+1])
        k1 = rhs(y, a1)
        k2 = rhs(y + dx / 2 * k1, am)
        k3 = rhs(y + dx / 2 * k2, am)
        k4 = rhs(y + dx * k3, a2)
        y += dx / 6 * (k1 + 2k2 + 2k3 + k4)
        push!(ys, y)
    end
    (; x, g=getindex.(ys, 1), G=getindex.(ys, 3))
end

"""
    _hmcode_growth(c, z)

Growth `g` and accumulated growth `Gacc` at `z` (g → a in matter domination), the inverse
`a_of_g`, and the factor `ginf_ratio` of Dolag et al. for the concentration in models with
dark energy other than Λ:

    [ĝ(z_c)/ĝ_Λ(z_c)] · [ĝ_Λ(z)/ĝ(z)],   z_c = 10,

where ĝ is normalised to today and Λ marks the flat w = -1 model with the same Ω_m.
"""
function _hmcode_growth(c::Cosmology, z)
    b = _halo_background(c)
    t = _halo_growth(b)
    a_z = scale_factor(z)
    at(y, a) = _smooth_table(t.x, log.(y))(log(a)) |> exp
    lng = log.(t.g)
    function a_of_g(g)
        i = clamp(searchsortedlast(lng, log(g)), 2, length(lng) - 2)
        idx = i-1:i+2
        exp(sum(t.x[m] * prod((log(g) - lng[q]) / (lng[m] - lng[q]) for q in idx if q != m) for m in idx))
    end
    plain = all(s -> !(s isa AbstractDarkEnergy) || s isa CosmologicalConstant, c.species) &&
            !any(s -> s isa Curvature, c.species)
    ratio = one(eltype(t.g))
    if !plain && z < 10
        Λ = _halo_growth(_halo_ΛCDM(b))
        shape(y) = at(y, 1 / 11) / at(y, a_z)
        ratio = shape(t.g) / shape(Λ.g)
    end
    (; g=at(t.g, a_z), Gacc=at(t.G, a_z), ginf_ratio=ratio, a_of_g, a_z, Ωm_z=_halo_Ωm(b, a_z))
end

# --- Mead 2017 spherical collapse --------------------------------------------

_f_Mead(x, y, p0, p1, p2, p3) = p0 + p1 * (1 - x) + p2 * (1 - x)^2 + p3 * (1 - y)

"Critical linear collapse density δ_c(z), Mead 2017 Appendix A."
function _dc_mead(x, y, Ωm_z, fν)
    dc0 = (3 / 20) * (12π)^(2 / 3)
    d = 1.0
    d += _f_Mead(x, y, -0.0069, -0.0208, 0.0312, 0.0021) * log10(Ωm_z)^1
    d += _f_Mead(x, y, 0.0001, -0.0647, -0.0417, 0.0646)
    d * dc0 * (1 - 0.041 * fν)
end

"Virial overdensity Δ_v(z), Mead 2017 Appendix A."
function _dv_mead(x, y, Ωm_z, fν)
    Dv0 = 18π^2
    d = 1.0
    d += _f_Mead(x, y, -0.79, -10.17, 2.51, 6.51) * log10(Ωm_z)^1
    d += _f_Mead(x, y, -1.89, 0.38, 18.8, -15.87) * log10(Ωm_z)^2
    d * Dv0 * (1 + 0.763 * fν)
end

# --- linear-spectrum shape quantities ----------------------------------------

"σ(R) on the linear spectrum, R in Mpc (top-hat). Thin wrapper over `σ_R`."
_sigma(P::MatterPowerSpectrum, R) = σ_R(P, R)

"Displacement variance σ_v² = (1/3)∫ Δ²_lin(k)/k² dln k, in Mpc²."
function _sigma_v2(P::MatterPowerSpectrum)
    lo, hi = first(P.logk), last(P.logk)
    quadgk(lk -> (k = exp(lk); dimensionless_power(P, k) / k^2), lo, hi; rtol=1e-6)[1] / 3
end

"Effective index n_eff = -3 - dlnσ²/dlnR at the collapse scale R (top-hat)."
function _neff_at(P::MatterPowerSpectrum, R)
    slope(lk) = (x = exp(lk) * R; W = top_hat_window(x);
        2 * dimensionless_power(P, exp(lk)) * W * 3 * (sin(x) / x - W))      # x W′ = 3(sin x/x - W)
    -3 - quadgk(slope, _filter_nodes(P, R)...; rtol=1e-7, atol=1e-9)[1] / _sigma(P, R)^2
end

# --- Eisenstein-Hu no-wiggle transfer, for BAO de-wiggling -------------------

"""
Eisenstein & Hu (1998) no-wiggle transfer function T_nw(k), k in 1/Mpc. Used
only to define the smooth broadband against which the BAO wiggle is isolated.
"""
function _eh_nowiggle(c::Cosmology, k)
    h = c.h
    Ωm = Ω_cb(c)
    Ωb = Ω_b(c)
    ωm = Ωm * h^2
    fb = Ωb / Ωm
    θ = c.Tcmb / 2.7
    # sound horizon (fitting form) and shape parameter
    s = 44.5 * log(9.83 / ωm) / sqrt(1 + 10 * (Ωb * h^2)^0.75)   # Mpc
    αΓ = 1 - 0.328 * log(431 * ωm) * fb + 0.38 * log(22.3 * ωm) * fb^2
    kh = k                                   # already 1/Mpc
    Γeff = Ωm * h * (αΓ + (1 - αΓ) / (1 + (0.43 * kh * s)^4))
    q = k * θ^2 / (Γeff * h)                  # note Γeff carries an h
    L = log(2 * ℯ + 1.8 * q)
    Cq = 14.2 + 731 / (1 + 62.5 * q)
    L / (L + Cq * q^2)
end

"""
De-wiggled linear P(k): split into an EH-no-wiggle smooth part and the residual
wiggle (isolated by Gaussian-smoothing P/P_nw in ln k with σ=0.25), then
damp the wiggle by e^{-k²σ_v²}. Returns a function k ↦ P_dwl(k).
"""
function _dewiggle(P::MatterPowerSpectrum, c::Cosmology, σv2)
    lo, hi = first(P.logk), last(P.logk)
    # ratio P_lin / (k^ns T_nw²), with the broadband divided out
    ns = c.n_s
    ratio(lk) = begin
        k = exp(lk)
        power(P, k) / (k^ns * _eh_nowiggle(c, k)^2)
    end
    # Gaussian smoothing of the ratio in ln k, σ = 0.25 (Mead §4.1 footnote).
    σsm = 0.25
    smooth(lk) = begin
        num = quadgk(u -> ratio(u) * exp(-(u - lk)^2 / (2σsm^2)), max(lo, lk - 4σsm), min(hi, lk + 4σsm); rtol=1e-7)[1]
        den = quadgk(u -> exp(-(u - lk)^2 / (2σsm^2)), max(lo, lk - 4σsm), min(hi, lk + 4σsm); rtol=1e-7)[1]
        num / den
    end
    function (k)
        lk = log(k)
        Psm = smooth(lk) * k^ns * _eh_nowiggle(c, k)^2   # smooth broadband
        Pw = power(P, k) - Psm                                # the wiggle
        Psm + exp(-k^2 * σv2) * Pw
    end
end

# --- NFW profile --------------------------------------------------------------

"""
Normalised Fourier transform of the truncated NFW profile, W(M,k), with
W(M,0)=1. `c` is the concentration, `rv` the virial radius (Mpc), `k` in 1/Mpc.
"""
function _nfw_window(k, rv, conc)
    rs = rv / conc
    kr = k * rs
    kc = (1 + conc) * kr
    si_kc, ci_kc = sinint(kc), cosint(kc)
    si_k, ci_k = sinint(kr), cosint(kr)
    norm = log(1 + conc) - conc / (1 + conc)
    (sin(kr) * (si_kc - si_k) - sin(conc * kr) / kc +
     cos(kr) * (ci_kc - ci_k)) / norm
end

# --- the model ---------------------------------------------------------------

"Radius (Mpc) of the smallest haloes the model looks for."
const _HM_RMIN = 1e-7

struct HMcodeSpectrum{P<:MatterPowerSpectrum,T<:Real,N<:NamedTuple,D,S,G<:NamedTuple}
    lin::P       # cold (cdm+baryon) linear P — drives the halo model
    δc::T
    Δv::T
    σ8c::T
    neff::T
    ρ̄m::T          # comoving mean matter density, M⊙/Mpc³
    par::N
    dewiggled::D            # k ↦ P_dwl(k)
    lnσ::S                # ln R ↦ ln σ(R)
    growth::G
end

"""
    hmcode_power(P; P_total = P, logT_AGN = nothing)

Build the HMcode-2020 non-linear spectrum on top of a linear *cold* (cdm+baryon)
[`MatterPowerSpectrum`](@ref) `P` (which must reach kmax ≳ 10/Mpc). Evaluate
with [`power`](@ref): `power(hm, k)` returns P_nl(k) in Mpc³.

σ(R), the mass function and the fitted parameters come from the cold spectrum `P`, because
neutrinos do not cluster into haloes. With massive neutrinos pass `P_total` from
`matter_power_spectrum(...; total = true)` to get the total-matter spectrum: the two-halo
term is then built on it, and the one-halo term carries (1 - f_ν)². Without it the result is
the spectrum of the cold matter.

`logT_AGN`, 7.6 to 8.0 for the BAHAMAS simulations, multiplies by the response to baryons of
sections 6.1 and 6.3 of Mead et al. (2020): active nuclei expel gas from haloes, which lowers the power at
k ~ 1 to 10 h/Mpc, and stars raise it at smaller scales. Without it the matter only feels gravity.
"""
function hmcode_power(P::MatterPowerSpectrum; P_total::MatterPowerSpectrum=P, logT_AGN=nothing)
    logT_AGN === nothing || _check_range("logT_AGN", logT_AGN, 7, 9; hint="it is log₁₀ of a temperature in kelvin, fitted from 7.6 to 8.0")
    c = P.cosmo
    z = P.z
    P_total.z == z && _same_universe(P_total.cosmo, c) || throw(ArgumentError(
        "P and P_total must be the spectra of one cosmology at one redshift"))
    a = scale_factor(z)
    Ω_mν = sum(ρ_over_ρc0(s, 1.0) - 3P_over_ρc0(s, 1.0)
        for s in c.species if s isa MassiveNeutrinos && !_is_warm(s); init=0.0)
    Ωm0 = Ω_m(c)
    fν = Ωm0 > 0 ? Ω_mν / Ωm0 : 0.0

    gr = _hmcode_growth(c, z)
    x = gr.g / a
    y = gr.Gacc / a
    Ωm_z = gr.Ωm_z
    δc = _dc_mead(x, y, Ωm_z, fν)
    Δv = _dv_mead(x, y, Ωm_z, fν)

    σ8c = _sigma(P, 8.0 / c.h)                       # cold σ8 (=total, massless ν)
    # collapse scale: σ(R_nl) = δc, then n_eff there
    Rnl = _root(lr -> _sigma(P, exp(lr)) - δc, (log(_HM_RMIN), log(50.0)); xatol=1e-8)
    Rnl = exp(Rnl)
    neff = _neff_at(P, Rnl)

    # fitted parameters (k in h/Mpc → convert with h). Clamps per CAMB.
    h = c.h
    kd = 0.05699 * σ8c^(-1.089) * h
    fdamp = clamp(0.2696 * σ8c^0.9403, 1e-3, 0.99)
    nd = 2.853
    kstar = 0.05618 * σ8c^(-1.013) * h
    η = 0.1281 * σ8c^(-0.3644)
    B = 5.196
    α = clamp(1.875 * 1.603^neff, 0.5, 2.0)
    par = (; kd, fdamp, nd, kstar, η, B, α, f1h=P_total === P ? one(fν) : (1 - fν)^2,
        baryons=logT_AGN === nothing ? nothing : _baryon_model(c, z, logT_AGN, P_total, P_total === P ? Ω_cb(c) : Ω_m(c)))

    ρ̄m = Ωm0 * _RHO_CRIT_MSUN_MPC3 * h^2             # M⊙/Mpc³ comoving
    # the two-halo term is that of the spectrum asked for: total matter, or cold alone
    dewig = _dewiggle(P_total, c, _sigma_v2(P_total))

    # ln σ against ln R for the mass integral, over all radii that it meets
    lnR = range(log(2e-5), log(200.0); length=330)
    lnσ = _smooth_table(lnR, [log(_sigma(P, exp(l))) for l in lnR])

    HMcodeSpectrum(P, promote(δc, Δv, σ8c, neff, ρ̄m)..., par, dewig, lnσ, gr)
end

"σ(R) from the cached table, R in Mpc."
_sigma_tab(hm::HMcodeSpectrum, R) = exp(hm.lnσ(log(R)))

"""
Baryons in haloes for the heating temperature `logT` of active nuclei, equations 24 to 26 and Table 5 of
Mead et al. (2020): concentration `B`, mass `Mb` below which haloes lose their gas, share `stars` in stars. `Ω` is the density
of the matter whose spectrum is asked for.
"""
function _baryon_model(c, z, logT, P_total, Ω)
    θ = logT - 7.8
    fb = Ω_b(c) / Ω
    fc = Ω_cb(c) / Ω - fb
    (; P=P_total, fc, fb, B=(3.44 - 0.496θ) * exp10((-0.0671 - 0.0371θ) * z),
        stars=min((0.0201 - 0.0030θ) * exp10((0.409 + 0.0224θ) * z), fb),
        Mb=exp10(13.87 + 1.81θ + (-0.108 + 0.195θ) * z) / c.h)
end

"Concentration c(M,z) via Bullock+2001 formation redshift, with Dolag factor."
function _concentration(hm::HMcodeSpectrum, M, B)
    # Formation redshift z_f from the collapse condition g(a_f) = g(z)·δc/σ(γM),
    # γ = 0.01 (CAMB halofit.f90 `zcoll_bull`, imead==3). Then
    # c = B·(1+z_f)/(1+z) = B·a_z/a_f. Inverting the growth for a_f — rather
    # than the old g_f/g_z proxy, which assumes g ∝ a and so silently drops the
    # g(z)≈0.78 growth-suppression factor — matters because the concentration
    # sets the NFW window only at HIGH k (W→1 at low k for any c). The proxy
    # under-concentrated small haloes ~1/g(z) ≈ 28%, and that was exactly the
    # high-k P(k) deficit vs CAMB (~9% at k≈8).
    γ = 0.01
    R_of_M(m) = (3m / (4π * hm.ρ̄m))^(1 / 3)
    σγ = _sigma_tab(hm, R_of_M(γ * M))
    g_z = hm.growth.g
    g_f = g_z * hm.δc / σγ
    # g_f ≥ g_z (σγ ≤ δc) ⇒ no earlier collapse, z_f = z; else invert g(a_f)=g_f
    zf_ratio = g_f >= g_z ? 1.0 : hm.growth.a_z / hm.growth.a_of_g(g_f)
    B * zf_ratio * hm.growth.ginf_ratio
end

"""
One-halo term at `k`: the mass integral of W², with k⁴ large-scale damping, for haloes of
concentration `B` and bloating `η`. `window(W, M)` changes the Fourier transform W of the NFW profile.
"""
function _one_halo(hm::HMcodeSpectrum, k; B, η, window=(W, M) -> W)
    # integrate over ln M; ν = δc/σ(M), f_ST(ν)dν = f_ST(ν)(dν/dlnM)dlnM.
    p, q, A = 0.3, 0.707, 0.21616
    R_of_M(M) = (3M / (4π * hm.ρ̄m))^(1 / 3)
    integrand(lnM) = begin
        M = exp(lnM)
        R = R_of_M(M)
        σ = _sigma_tab(hm, R)
        ν = hm.δc / σ
        # dν/dlnM = -ν dlnσ/dlnM
        dlnσ_dlnM = gradient(hm.lnσ, log(R))[1] / 3
        dν_dlnM = -ν * dlnσ_dlnM
        fST = A * (1 + (q * ν^2)^(-p)) * exp(-q * ν^2 / 2)
        rv = (3M / (4π * hm.Δv * hm.ρ̄m))^(1 / 3)
        W = window(_nfw_window(k * ν^η, rv, _concentration(hm, M, B)), M)
        (M / hm.ρ̄m) * W^2 * fST * dν_dlnM
    end
    xks = (k / hm.par.kstar)^4
    quadgk(integrand, log(1.0), log(1e18); rtol=1e-7)[1] * xks / (1 + xks)
end

"""
    power(hm, k)

HMcode-2020 non-linear matter power spectrum P(k) in Mpc³, k in 1/Mpc.
"""
function power(hm::HMcodeSpectrum, k)
    # two-halo: de-wiggled linear, perturbatively damped (eq 16)
    xkd = (k / hm.par.kd)^hm.par.nd
    P2H = hm.dewiggled(k) * (1 - hm.par.fdamp * xkd / (1 + xkd))
    P1H = hm.par.f1h * _one_halo(hm, k; hm.par.B, hm.par.η)

    # α-smoothed sum (eq 23)
    Δ2_2H = P2H * k^3 / (2π^2)
    Δ2_1H = P1H * k^3 / (2π^2)
    Δ2 = (Δ2_2H^hm.par.α + Δ2_1H^hm.par.α)^(1 / hm.par.α)
    Δ2 * 2π^2 / k^3 * _baryon_response(hm, k, hm.par.baryons)
end

dimensionless_power(hm::HMcodeSpectrum, k) = power(hm, k) * k^3 / (2π^2)

_baryon_response(hm, k, ::Nothing) = true
"Halo model with gas expulsion and stars over the same model without them, both without fitted corrections."
function _baryon_response(hm, k, b)
    gas(M) = (b.fb - b.stars) * (M / b.Mb)^2 / (1 + (M / b.Mb)^2)
    P = power(b.P, k)
    (P + _one_halo(hm, k; b.B, η=0, window=(W, M) -> (b.fc + gas(M)) * W + b.stars)) /
    (P + hm.par.f1h * _one_halo(hm, k; B=4, η=0))
end
