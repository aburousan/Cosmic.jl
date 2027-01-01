# Dark-matter halos: the small-scale cutoff left by kinetic decoupling, and the halo mass
# function. Follows G. Facchinetti, PhD thesis (Montpellier, 2021), Secs. 3.4 and 3.6, and
# Sheth & Tormen, MNRAS 308, 119 (1999), eqs. (9)-(10). The hot gas in halos follows Hill et al. (2015),
# arXiv:1507.01583.

using QuadGK: quadgk
using SpecialFunctions: gamma

# aH during radiation domination at photon temperature T (MeV).
_aH_radiation(c::Cosmology, T) = _H0_Mpc(c) * sqrt(_Ω_radiation_at(c, T)) / _a_of_T(c, T)

"""
    free_streaming_k(c; m, T_kd, a = 1)

Comoving free-streaming wavenumber (1/Mpc) of a particle of mass `m` that leaves kinetic
equilibrium at photon temperature `T_kd` (both in MeV), up to scale factor `a`:

    k_fs⁻¹ = a_kd √(T_kd/2m) ∫ dt/a².

The integral uses the exact background below 10 keV and the Standard Model g_*(T) above.
"""
function free_streaming_k(c::Cosmology; m, T_kd, a=1.0)
    T_kd < m || throw(ArgumentError("the particle must be non-relativistic at decoupling"))
    T_join = min(0.01, T_kd)
    a_kd, a_join = _a_of_T(c, T_kd), _a_of_T(c, T_join)
    a > a_join || throw(ArgumentError("a must lie after T = $(T_join) MeV"))
    # ∫ dt/a² = ∫ dln a /(a · aH)
    late = _integral(x -> (s = exp(x); 1 / (s^2 * H_Mpc(c, s))), log(a_join), log(a); rtol=1e-8)
    early = _integral(x -> 1 / (exp(x) * _aH_radiation(c, _T_of_a(c, exp(x)))),
        log(a_kd), log(a_join); rtol=1e-7)
    1 / (a_kd * sqrt(T_kd / (2m)) * (early + late))
end

"Photon temperature (MeV) at scale factor `a`, from entropy conservation."
_T_of_a(c::Cosmology, a) =
    exp(_root(x -> log(_a_of_T(c, exp(x)) / a), (log(1e-10), log(1e22))))

"""
    acoustic_k(c, T_kd)

Wavenumber of the sound horizon of the plasma at kinetic decoupling, √3 aH (1/Mpc).
"""
acoustic_k(c::Cosmology, T_kd) = sqrt(3) * _aH_radiation(c, T_kd)

"Comoving density today of the matter that clusters into halos, M⊙/Mpc³."
_ρ_halo(c::Cosmology) = Ω_cb(c) * Constants.ρ_crit_SI(c.h) * Constants.Mpc_SI^3 / (_M_sun_g * 1e-3)

"""
    minimal_halo_mass(c; m, T_kd) -> (; M_min, M_fs, M_ao)

Smallest halo mass (M⊙) for a particle of mass `m` decoupling at `T_kd` (MeV): the larger of
the masses (4π/3) ρ̄ (π/k)³ enclosed at the free-streaming and the acoustic scale.
"""
function minimal_halo_mass(c::Cosmology; m, T_kd)
    mass(k) = 4π / 3 * _ρ_halo(c) * (π / k)^3
    M_fs, M_ao = mass(free_streaming_k(c; m, T_kd)), mass(acoustic_k(c, T_kd))
    (M_min=max(M_fs, M_ao), M_fs=M_fs, M_ao=M_ao)
end

"Top-hat radius (comoving Mpc) enclosing mass `M` (M⊙) at the mean density."
_R_of_M(c::Cosmology, M) = cbrt(3M / (4π * _ρ_halo(c)))

"""
    σ_M(c, P, M)

RMS linear fluctuation of the spectrum `P` in a top-hat sphere of mean mass `M` (M⊙).
"""
σ_M(c::Cosmology, P::MatterPowerSpectrum, M) = _σ_and_slope(P, _R_of_M(c, M))[1]

# σ and −dlnσ/dlnR. The derivative is taken under the integral, not by differencing.
function _σ_and_slope(P::MatterPowerSpectrum, R; rtol=1e-7)
    kR_max = exp(P.logk[end]) * R
    # a spectrum with a cutoff has nothing beyond its end
    cut = abs(P.δm[end]) < 1e-2 * maximum(abs, P.δm)
    kR_max > 10 || cut || throw(ArgumentError(
        "P(k) stops at kR = $(round(kR_max; sigdigits=2)); raise kmax to resolve this mass"))
    both(lnk) = begin
        k = exp(lnk)
        x = k * R
        W = top_hat_window(x)
        dW = x < 1e-2 ? -x^2 / 5 : 3 * sin(x) / x - 3W          # dW/dln x
        dimensionless_power(P, k) .* [W^2, -W * dW]
    end
    # the default norm has a square root, whose derivative is 0/0 where two estimates agree exactly
    σ², slope = quadgk(both, P.logk...; rtol, norm=v -> maximum(abs, v))[1]
    sqrt(σ²), slope / σ²
end

"""
    halo_mass_function(c, P, M; model = :sheth_tormen, δc = 1.686, Δ = 200)

Halo mass function dn/dln M (comoving Mpc⁻³) at the redshift of `P`, for a halo mass `M`
in M⊙:

    dn/dln M = (ρ̄/M) f(ν) |dln σ/dln M|,   ν = δc/σ(M).

`model` is `:press_schechter`, `:sheth_tormen` (A fixed by ∫f dν/ν = 1, a = 0.707, p = 0.3) or
`:tinker`, the fit of Tinker et al. (2010, arXiv:1001.3162) to simulations, for the mass inside a
sphere of `Δ` times the mean matter density, 200 ≤ Δ ≤ 3200. `P` must be the cold-matter spectrum,
the default of [`matter_power_spectrum`](@ref), with `kmax` well above 1/R(M).
"""
function halo_mass_function(c::Cosmology, P::MatterPowerSpectrum, M;
    model::Symbol=:sheth_tormen, δc=1.686, Δ=200.0)
    f = model === :tinker ? _tinker(P.z, Δ) : ν -> _multiplicity(ν, model)
    σ, slope = _σ_and_slope(P, _R_of_M(c, M))
    _ρ_halo(c) / M * f(δc / σ) * abs(slope) / 3
end

function _multiplicity(ν, model::Symbol)
    model === :press_schechter && return sqrt(2 / π) * ν * exp(-ν^2 / 2)
    model === :sheth_tormen || throw(ArgumentError("model must be :press_schechter or :sheth_tormen"))
    a, p = 0.707, 0.3
    A = 1 / (1 + 2^(-p) * gamma(0.5 - p) / sqrt(π))      # all mass is in halos
    x² = a * ν^2
    A * (1 + x²^-p) * sqrt(2x² / π) * exp(-x² / 2)
end

# β, γ, φ, η of Tinker et al. (2010), table 4, against the overdensity.
const _TINKER_Δ = [200, 300, 400, 600, 800, 1200, 1600, 2400, 3200]
const _TINKER = [0.589 0.585 0.544 0.543 0.564 0.623 0.637 0.673 0.702
    0.864 0.922 0.987 1.09 1.20 1.34 1.50 1.68 1.81
    -0.729 -0.789 -0.910 -1.05 -1.20 -1.26 -1.45 -1.50 -1.49
    -0.243 -0.261 -0.261 -0.273 -0.278 -0.301 -0.301 -0.319 -0.336]

"Bias of halos of peak height ν, Tinker et al. (2010), eq. 6 and table 2."
function _tinker_bias(Δ)
    y = log10(Δ)
    e = exp(-(4 / y)^4)
    A, p, C = 1 + 0.24y * e, 0.44y - 0.88, 0.019 + 0.107y + 0.19e
    ν -> 1 - A * ν^p / (ν^p + 1.686^p) + 0.183 * ν^1.5 + C * ν^2.4
end

"""
ν f(ν) of Tinker et al. (2010), eqs. 8-12. The amplitude makes matter unbiased against itself,
∫ b f dν = 1 with the bias of their eq. 6. The redshift dependence stops at z = 3, as they advise.
"""
function _tinker(z, Δ)
    200 <= Δ <= 3200 || throw(ArgumentError("the fit covers 200 ≤ Δ ≤ 3200, got $Δ"))
    y, nodes = log10(Δ), log10.(_TINKER_Δ)
    i = clamp(searchsortedlast(nodes, y), 1, length(nodes) - 1)
    t = (y - nodes[i]) / (nodes[i+1] - nodes[i])
    a = 1 + min(z, 3.0)
    β, γ, φ, η = ((1 - t) * _TINKER[j, i] + t * _TINKER[j, i+1] for j in 1:4) .* (a^0.20, a^-0.01, a^-0.08, a^0.27)
    f(ν) = (1 + (β * ν)^(-2φ)) * ν^(2η) * exp(-γ * ν^2 / 2)
    b = _tinker_bias(Δ)
    # below the lower limit b f = ν^{2η}, which at large z and Δ falls off very slowly
    lo = -60.0
    norm = _integral(x -> (ν = exp(x); ν * b(ν) * f(ν)), lo, 3.0; rtol=1e-8) + exp((1 + 2η) * lo) / (1 + 2η)
    ν -> ν * f(ν) / norm
end

# --- Hot gas ----------------------------------------------------------------

# NFW mass inside x scale radii, up to a constant.
_nfw_mass(x) = log1p(x) - x / (1 + x)

"""
Volume integral of the electron pressure in a halo of mass `M` (M⊙, inside 200 times the critical density),
4π ∫ P_e r² dr in J (2/3 of their thermal energy), out to `r_out` virial radii. Pressure of Battaglia et al. (2012, arXiv:1109.3711),
eqs. 10-11 and table 1; virial radius of Bryan & Norman through an NFW halo with the concentration
of Duffy et al. (2008, arXiv:0804.2486), table 1.
"""
function _halo_pressure(c::Cosmology, M, z; r_out=2.5)
    a = 1 / (1 + z)
    ρc = Constants.ρ_crit_SI(c.h) * E(c, a)^2
    M_SI = M * _M_sun_g * 1e-3
    R = cbrt(3M_SI / (4π * 200 * ρc))
    fit(A, m, n) = A * (M / 1e14)^m * (1 + z)^n
    P0, xc, β = fit(18.1, 0.154, -0.758), fit(0.497, -0.00865, 0.731), fit(4.35, 0.0393, 0.415)

    d = ρ_matter(c, a) / E(c, a)^2 - 1
    Δ = 18π^2 + 82d - 39d^2
    conc = 5.71 * (M * c.h / 2e12)^-0.084 * (1 + z)^-0.47
    xvir = _root(x -> _nfw_mass(conc * x) / _nfw_mass(conc) / x^3 - Δ / 200, (0.5, 3.0))

    nodes, w = _gauss_rule(48)
    # x = u² takes out the cusp x^{-0.3}
    U = sqrt(r_out * xvir)
    shape = sum(eachindex(nodes)) do i
        u = U * (1 + nodes[i]) / 2
        x = u^2 / xc
        w[i] * U * u^5 * x^-0.3 * (1 + x)^-β
    end
    P200 = Constants.G_SI * M_SI * 200 * ρc * Ω_b(c) / Ω_m(c) / (2R)
    X = 1 - c.Yp
    4π * R^3 * P200 * P0 * shape * (2X + 2) / (5X + 3)      # electrons carry this share of the pressure
end

"""
    late_y_distortion(c, rec; zmax = 6, Mmin = 1e10, Mmax = 1e16, r_out = 2.5, nz = 12, nM = 48)
        -> (; y, halos, gas)

Mean Compton distortion of the CMB by hot gas after recombination,

    y = σ_T/(m_e c) ∫ dt n_e k (T_e - T_γ).

`halos` is the gas inside `r_out` virial radii of the halos between `Mmin` and `Mmax` (M⊙): the mass function
of Tinker et al. (2010) with the pressure that Battaglia et al. (2012) fitted to simulations with cooling, star
formation and feedback. `gas` is the diffuse gas since z = 50 with the temperature of `rec`; compute `rec`
with ultraviolet heating, `Reionization(heat = ...)`, to include reionization. Gas that shocks between the halos is
missing: Hill et al. (2015, arXiv:1507.01583) read 9e-8 for it from a simulation.

`halos` goes roughly as σ₈⁵ and carries the uncertainty of the gas physics. Pass `y` on as `y_late` to
[`distortion_spectrum`](@ref).
"""
function late_y_distortion(c::Cosmology, rec::RecombinationSolution; zmax=6.0, Mmin=1e10, Mmax=1e16,
    r_out=2.5, nz=12, nM=48)
    K = Constants
    # dy = f dlna · (electron pressure)
    f(z) = K.σ_T_SI / (K.m_e_SI * K.c_SI) / H_SI(c, z)

    x, w = _gauss_rule(nz)
    m, wm = _gauss_rule(nM)
    L, S = log(1 + zmax), log(Mmax / Mmin)
    kmax = 40 / _R_of_M(c, Mmin)
    halos = sum(eachindex(x)) do i
        z = exp(L * (1 + x[i]) / 2) - 1
        P = matter_power_spectrum(c, rec; z, kmax)
        Δ = 200 * E(c, 1 / (1 + z))^2 / ρ_matter(c, 1 / (1 + z))      # 200ρ_c in units of the mean matter density
        multiplicity = _tinker(z, Δ)
        density = sum(eachindex(m)) do j
            M = Mmin * exp(S * (1 + m[j]) / 2)
            σ, slope = _σ_and_slope(P, _R_of_M(c, M))
            wm[j] * S / 2 * _ρ_halo(c) / M * multiplicity(1.686 / σ) * abs(slope) / 3 * _halo_pressure(c, M, z; r_out)
        end
        w[i] * L / 2 * f(z) * density * (1 + z)^3 / K.Mpc_SI^3
    end

    gas = _integral(log(1.0), log(51.0); rtol=1e-6) do l
        z = exp(l) - 1
        f(z) * n_H_of_z(c, z) * x_e(rec, z) * K.k_B_SI * (T_matter(rec, z) - c.Tcmb * (1 + z))
    end
    (y=halos + gas, halos=halos, gas=gas)
end
