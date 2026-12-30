# Dark-matter halos: the small-scale cutoff left by kinetic decoupling, and the halo mass
# function. Follows G. Facchinetti, PhD thesis (Montpellier, 2021), Secs. 3.4 and 3.6, and
# Sheth & Tormen, MNRAS 308, 119 (1999), eqs. (9)-(10).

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
    late = quadgk(x -> (s = exp(x); 1 / (s^2 * H_Mpc(c, s))), log(a_join), log(a); rtol=1e-8)[1]
    early = quadgk(x -> 1 / (exp(x) * _aH_radiation(c, _T_of_a(c, exp(x)))),
        log(a_kd), log(a_join); rtol=1e-7)[1]
    1 / (a_kd * sqrt(T_kd / (2m)) * (early + late))
end

"Photon temperature (MeV) at scale factor `a`, from entropy conservation."
_T_of_a(c::Cosmology, a) =
    exp(find_zero(x -> log(_a_of_T(c, exp(x)) / a), (log(1e-10), log(1e22)), Bisection()))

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
    σ², slope = quadgk(both, P.logk...; rtol)[1]
    sqrt(σ²), slope / σ²
end

"""
    halo_mass_function(c, P, M; model = :sheth_tormen, δc = 1.686)

Halo mass function dn/dln M (comoving Mpc⁻³) at the redshift of `P`, for a halo mass `M`
in M⊙:

    dn/dln M = (ρ̄/M) f(ν) |dln σ/dln M|,   ν = δc/σ(M).

`model` is `:press_schechter` or `:sheth_tormen` (A fixed by ∫f dν/ν = 1, a = 0.707,
p = 0.3). `P` must be the cold-matter spectrum, the default of
[`matter_power_spectrum`](@ref), with `kmax` well above 1/R(M).
"""
function halo_mass_function(c::Cosmology, P::MatterPowerSpectrum, M;
    model::Symbol=:sheth_tormen, δc=1.686)
    σ, slope = _σ_and_slope(P, _R_of_M(c, M))
    _ρ_halo(c) / M * _multiplicity(δc / σ, model) * slope / 3
end

function _multiplicity(ν, model::Symbol)
    model === :press_schechter && return sqrt(2 / π) * ν * exp(-ν^2 / 2)
    model === :sheth_tormen || throw(ArgumentError("model must be :press_schechter or :sheth_tormen"))
    a, p = 0.707, 0.3
    A = 1 / (1 + 2^(-p) * gamma(0.5 - p) / sqrt(π))      # all mass is in halos
    x² = a * ν^2
    A * (1 + x²^-p) * sqrt(2x² / π) * exp(-x² / 2)
end
