"""
Non-linear matter power spectrum.

The linear P(k) from the Boltzmann solve is only the starting point: below
k ~ 0.1/Mpc gravitational collapse moves power around in a way linear theory
cannot follow. This module adds the standard fitting-function corrections on
top of the linear spectrum.

Two prescriptions are provided, and both start from a non-linear scale. Halofit takes it from the Gaussian-smoothed
variance (HMcode from a top-hat one and the collapse threshold, see hmcode.jl)

    σ²(R) = ∫ Δ²_lin(k) e^{-k²R²} dln k

the radius R_nl where σ = 1 (with k_σ = 1/R_nl the non-linear wavenumber), and
the shape of the spectrum there, captured by the effective slope and curvature

    n_eff = -3 - dlnσ²/dlnR,   C = -d²lnσ²/dlnR²    at R = R_nl.

`halofit_power` is Takahashi et al. (2012) with massive-ν terms of the form
introduced by Bird, Viel & Haehnelt (2012). The neutrino coefficients (0.977,
47.48, 1.081 + 0.395n²) are the later refit to the Takahashi formula, taken from
CLASS 3.3.4's `halofit.c`; they are not the ones printed in Bird et al., whose
eqs. A6-A10 (2.080, 26.3, -6.49 + 1.44n²) go with the original halofit. It
reproduces CLASS's own `pk_nl` and serves as the validation baseline.
`hmcode_power` (in `hmcode.jl`) is the more accurate halo-model calculation and
is the default for serious use.
"""

using QuadGK: quadgk

# --- the non-linear scale (shared) -------------------------------------------

"""
    _gauss_moments(P, R)

The three CLASS halofit integrals at smoothing radius `R`:

    s1 = ∫ Δ²(k) e^{-k²R²} dln k                 (= σ²_Gauss(R))
    s2 = ∫ Δ²(k) e^{-k²R²} · 2x²    dln k         x² = k²R²
    s3 = ∫ Δ²(k) e^{-k²R²} · 4x²(1-x²) dln k

from which dlnσ²/dlnR = -s2/s1 and d²lnσ²/dlnR² = -(s2/s1)² - s3/s1.
"""
function _gauss_moments(P::MatterPowerSpectrum, R; rtol=1e-6)
    lo, hi = first(P.logk), last(P.logk)
    f(lk) = begin
        k = exp(lk)
        x2 = k^2 * R^2
        d = dimensionless_power(P, k) * exp(-x2)
        (d, d * 2x2, d * 4x2 * (1 - x2))
    end
    s1 = quadgk(lk -> f(lk)[1], lo, hi; rtol)[1]
    s2 = quadgk(lk -> f(lk)[2], lo, hi; rtol)[1]
    s3 = quadgk(lk -> f(lk)[3], lo, hi; rtol)[1]
    s1, s2, s3
end

"""
    nonlinear_scale(P)

Return `(k_σ, n_eff, C)` — the non-linear wavenumber (1/Mpc), the effective
slope, and the curvature of the linear spectrum at the non-linear scale. `k_σ`
is found from σ_Gauss(1/k_σ) = 1 by bisection in log R, exactly as CLASS does.
Throws if the linear spectrum does not reach far enough into the non-linear
regime (σ never reaches 1 over the available k-range).
"""
function nonlinear_scale(P::MatterPowerSpectrum)
    σ2(R) = _gauss_moments(P, R)[1]
    # σ decreases with R; bracket the root σ(R)=1 in log10 R.
    Rmin = 1 / exp(last(P.logk))       # smallest resolvable smoothing radius
    Rmax = 1 / exp(first(P.logk))
    σ2(Rmin) >= 1 || error("linear P(k) does not reach the non-linear scale; raise kmax")
    σ2(Rmax) <= 1 || error("linear P(k) already non-linear at the largest scale; lower kmin")
    logR = _root(lr -> σ2(10.0^lr) - 1, (log10(Rmin), log10(Rmax)); xatol=1e-9)
    R = 10.0^logR
    s1, s2, s3 = _gauss_moments(P, R)
    d1 = -s2 / s1
    d2 = -(s2 / s1)^2 - s3 / s1
    (k_σ=1 / R, n_eff=-3 - d1, C=-d2)
end

"Matter/radiation/DE density parameters and w, fν at the spectrum's redshift."
function _halofit_background(c::Cosmology, z)
    a = scale_factor(z)
    E2 = E(c, a)^2
    Ω_m_z = ρ_matter(c, a) / E2
    Ω_ν0 = sum(ρ_over_ρc0(s, 1.0) - 3P_over_ρc0(s, 1.0)
        for s in c.species if s isa MassiveNeutrinos && !_is_warm(s); init=0.0)
    Ω_m0 = Ω_m(c)
    fν = Ω_m0 > 0 ? Ω_ν0 / Ω_m0 : 0.0
    w_de, Ω_v_z = -1.0, zero(Ω_m_z)
    for s in c.species
        s isa AbstractDarkEnergy && ((w_de, Ω_v_z) = (w(s, a), Ω_v_z + ρ_over_ρc0(s, a) / E2))
    end
    (Ω_m=Ω_m_z, Ω_v=Ω_v_z, w=w_de, fν=fν)
end

# --- Takahashi 2012 (+ Bird 2012) halofit ------------------------------------

"""
    HalofitSpectrum

Non-linear P(k) from Takahashi et al. (2012). Callable via [`power`](@ref):
`power(hf, k)` returns the non-linear P(k) in Mpc³. Also carries the linear
spectrum it was built from and the non-linear-scale diagnostics.
"""
struct HalofitSpectrum{P<:MatterPowerSpectrum,T<:Real,N<:NamedTuple}
    lin::P
    k_σ::T
    n_eff::T
    C::T
    coef::N
end

"""
    halofit_power(P)

Build the Takahashi 2012 + Bird 2012 non-linear spectrum on top of a linear
[`MatterPowerSpectrum`](@ref) `P`. The linear spectrum must reach well past the
non-linear scale (kmax ≳ 10/Mpc) so the Gaussian variance integral converges.
"""
function halofit_power(P::MatterPowerSpectrum)
    ns = nonlinear_scale(P)
    n, Cc = ns.n_eff, ns.C
    bg = _halofit_background(P.cosmo, P.z)
    Ωm, Ωv, w, fν = bg.Ω_m, bg.Ω_v, bg.w, bg.fν

    # Takahashi 2012 eqs A6–A13, with the neutrino term in β and the neutrino
    # factors below as refitted in CLASS 3.3.4 external/Halofit/halofit.c.
    gam = 0.1971 - 0.0843n + 0.8460Cc
    a = 10.0^(1.5222 + 2.8553n + 2.3706n^2 + 0.9903n^3 + 0.2250n^4 - 0.6038Cc + 0.1749Ωv * (1 + w))
    b = 10.0^(-0.5642 + 0.5864n + 0.5716n^2 - 1.5474Cc + 0.2279Ωv * (1 + w))
    cc = 10.0^(0.3698 + 2.0404n + 0.8161n^2 + 0.5869Cc)
    xμ = 0.0
    xν = 10.0^(5.2105 + 3.6902n)
    α = abs(6.0835 + 1.3373n - 0.1959n^2 - 5.5274Cc)
    β = 2.0379 - 0.7354n + 0.3157n^2 + 1.2490n^3 + 0.3980n^4 - 0.1682Cc + fν * (1.081 + 0.395n^2)

    if abs(1 - Ωm) > 0.01
        frac = Ωv / (1 - Ωm)
        f1 = frac * Ωm^(-0.0307) + (1 - frac) * Ωm^(-0.0732)
        f2 = frac * Ωm^(-0.0585) + (1 - frac) * Ωm^(-0.1423)
        f3 = frac * Ωm^0.0743 + (1 - frac) * Ωm^0.0725
    else
        f1 = f2 = f3 = 1.0
    end

    coef = (; gam, a, b, c=cc, xμ, xν, α, β, f1, f2, f3, fν, h=P.cosmo.h)
    HalofitSpectrum(P, ns.k_σ, n, Cc, coef)
end

"""
    power(hf, k)

Non-linear matter power spectrum P(k) in Mpc³ at wavenumber `k` (1/Mpc).
Below the non-linear scale it returns the linear spectrum; above it, the
Takahashi halo (one-halo) plus quasi-linear (two-halo) sum.
"""
function power(hf::HalofitSpectrum, k)
    P = hf.lin
    Δ2_lin = dimensionless_power(P, k)     # Δ²(k) = k³P(k)/2π²
    y = k / hf.k_σ
    C = hf.coef

    # One-halo term (Takahashi A2–A5), with the 0.977 neutrino factor of CLASS.
    pk_halo = C.a * y^(3 * C.f1) / (1 + C.b * y^C.f2 + (C.f3 * C.c * y)^(3 - C.gam))
    pk_halo = pk_halo / (1 + C.xμ / y + C.xν / y^2) * (1 + C.fν * 0.977)

    # Two-halo (quasi-linear) term, with the neutrino boost of the linear
    # power that feeds the α/β suppression. kh = k in h/Mpc for the 47.48/1.5.
    kh = k / C.h
    Δ2_aa = Δ2_lin * (1 + C.fν * 47.48 * kh^2 / (1 + 1.5 * kh^2))
    pk_quasi = Δ2_lin * (1 + Δ2_aa)^C.β / (1 + Δ2_aa * C.α) * exp(-y / 4 - y^2 / 8)

    Δ2_nl = pk_halo + pk_quasi
    Δ2_nl * 2π^2 / k^3
end

"Dimensionless non-linear power Δ²(k) = k³P(k)/2π²."
dimensionless_power(hf::HalofitSpectrum, k) = power(hf, k) * k^3 / (2π^2)

# --- non-linear lensing --------------------------------------------------------

const _NL_LENS_ZMAX, _NL_LENS_KMAX = 15.0, 20.0

"""
√(P_nl/P_lin) of the total matter at the ln a in `xs` and the wavenumbers `ks`, `[x, k]`, by `model`
`:halofit` or `:hmcode`: the factor on the potential in the lensing source, as in CAMB and CLASS. It is 1
before z = $(_NL_LENS_ZMAX), and where the model finds nothing non-linear.
"""
function _nonlinear_boost(c::Cosmology, rec, model::Symbol, xs, ks; logT_AGN=nothing, kws...)
    model in (:halofit, :hmcode) || throw(ArgumentError("nonlinear must be :none, :halofit or :hmcode"))
    logT_AGN === nothing || model === :hmcode || throw(ArgumentError("logT_AGN belongs to nonlinear = :hmcode"))
    x0 = -log(1 + _NL_LENS_ZMAX)
    nodes = range(x0, 0.0; length=ceil(Int, -x0 / 0.08) + 1)
    zs = [-expm1(x) / exp(x) for x in nodes]
    P = _matter_spectra(c, rec, zs, (δ_matter_comoving, δ_matter_total_comoving);
        kmin=max(1e-4, sqrt(8 * max(_value(spatial_curvature_K(c)), 0.0))), kmax=max(_NL_LENS_KMAX, last(ks)), kws...)
    # the ratio also depends on what the transfer functions do not, such as A_s, n_s and logT_AGN
    T = typeof(sum(primordial_power(c, k) for k in extrema(ks)) * P[1].δm[1] * something(logT_AGN, 1.0))
    ratio = ones(T, length(nodes), length(ks))
    Threads.@threads :greedy for i in reverse(eachindex(nodes))
        cold, total = P[i, 1], P[i, 2]
        if model === :hmcode
            _sigma(cold, _HM_RMIN) > 1.7 || continue       # nothing has collapsed
            nl = hmcode_power(cold; P_total=total, logT_AGN)
        else
            _gauss_moments(total, exp(-last(total.logk)))[1] >= 1 || continue
            nl = halofit_power(total)
        end
        for (j, k) in enumerate(ks)
            ratio[i, j] = sqrt(power(nl, k) / power(total, k))
        end
    end
    boost = ones(T, length(xs), length(ks))
    for (n, x) in enumerate(xs)
        x > x0 || continue
        idx, w = _lagrange(nodes, x, Val(4))
        boost[n, :] .= sum(w[m] .* view(ratio, idx[m], :) for m in eachindex(idx))
    end
    boost
end
