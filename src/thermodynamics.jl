"""
Thermal history: recombination, the optical depth, and the visibility function.

The layer computes the free-electron fraction x_e(z) at the level of RECFAST 1.5
(Seager, Sasselov & Scott 1999/2000; Wong, Moss & Scott 2008): an effective
three-level atom for hydrogen and for neutral helium, a separately-evolved
matter temperature, and a set of correction terms calibrated against the full
multi-level-atom codes.

Above z ≈ 5000 the reaction rates beat the expansion by many orders of
magnitude, Saha equilibrium is exact, and we use it. Below that the rates lose
and the ODEs have to be integrated.

Three things a textbook Peebles treatment leaves out, each worth percent-level
accuracy on x_e:

  * **The Peebles C factor.** A recombination straight to the ground state emits
    a photon that immediately re-ionizes a neighbour, so it achieves nothing.
    Net recombination proceeds only through the 2s->1s two-photon decay and
    through Lyman-α photons redshifting out of the line.
  * **Helium**, roughly 24% of the baryon mass. He II -> He I near z ≈ 2000 and
    He III -> He II near z ≈ 6000 both leave their mark on x_e.
  * **The matter temperature**, which tracks the radiation only while Compton
    scattering is efficient, then decouples and falls as (1+z)² rather than
    (1+z). The recombination coefficients depend on it, so this feeds back.

On top of those, the corrections that separate RECFAST 1.5 from the 1999
original -- see [`recombination`](@ref) for what each one does and why: a
retuned hydrogen fudge factor and a double-Gaussian correction to the Lyman-α
escape rate, both matched to HyRec (Ali-Haïmoud & Hirata 2010) and CosmoRec;
and for helium, a Sobolev escape probability, H I continuum opacity (Switzer &
Hirata 2008), and the 2³P₁ -> 1¹S₀ intercombination channel.

HyRec and CosmoRec solve ~100 shells with resolved angular-momentum substates, and the
correction terms above are *fitted to them*, which leaves ~0.1% on x_e. The default
`hydrogen = :hyrec` uses HyRec's effective rates for hydrogen in their place.
"""

using OrdinaryDiffEq: ODEProblem, solve, Rodas5P
using QuadGK: quadgk
using SpecialFunctions: erfc, gamma
import Interpolations

const _C = Constants

# --- Rate coefficients ------------------------------------------------------

"""
    α_H(T)

Case-B recombination coefficient for hydrogen, m³/s. Pequignot, Petitjean &
Boisson (1991) fit, as used by RECFAST.

"Case B" means recombinations to the ground state are excluded: those produce
an ionizing photon that is immediately reabsorbed in the optically thick
medium, so they achieve nothing.
"""
function α_H(T, fudge=1.14)
    t = T / 1e4
    fudge * 1e-19 * (4.309 * t^(-0.6166)) / (1 + 0.6703 * t^0.5300)
end

"""
    α_He(T)

Case-B recombination coefficient for neutral helium, m³/s. Verner & Ferland
(1996) fit, as used by RECFAST.
"""
α_He(T) = _verner_ferland(T, 10.0^(-16.744), 0.711)

"The form of Verner & Ferland (1996) with its two temperatures for helium, 3 K and 10^5.114 K."
function _verner_ferland(T, a, b)
    sq0, sq1 = sqrt(T / 10.0^0.477121), sqrt(T / 10.0^5.114)
    a / (sq0 * (1 + sq0)^(1 - b) * (1 + sq1)^(1 + b))
end

"Thermal de Broglie factor (2π m_e k T / h²)^{3/2}, in m⁻³."
function _debroglie(T)
    h_P = 2π * _C.ħ_SI
    (2π * _C.m_e_SI * _C.k_B_SI * T / h_P^2)^1.5
end

"Convert an energy in eV to the equivalent temperature in K."
_eV_to_K(E) = E / _C.K_to_eV

# --- Baryon bookkeeping -----------------------------------------------------

"""
    n_H_of_z(c, z)

Number density of hydrogen nuclei (ionized or not), m⁻³.
"""
function n_H_of_z(c::Cosmology, z)
    ρ_b0 = Ω_b(c) * _C.ρ_crit_SI(c.h)          # kg/m³ today
    (1 - c.Yp) * ρ_b0 / _C.m_H_SI * (1 + z)^3
end

"""
    f_He(c)

Helium-to-hydrogen number ratio, n_He/n_H = Yp / (3.9715 (1 - Yp)).

Yp is a *mass* fraction, so converting it to a number ratio divides by the actual
He/H mass ratio -- 3.9715 (CLASS's `_not4_`), not 4. The α particle's binding
energy is 0.7% of its mass, and that 0.7% lands directly in the helium abundance
recombination sees.
"""
f_He(c::Cosmology) = c.Yp / (3.9715 * (1 - c.Yp))

"Hubble rate in 1/s (the recombination ODEs are naturally written in SI)."
H_SI(c::Cosmology, z) = 100 * c.h * 1e3 / _C.Mpc_SI * E_z(c, z)

# --- Saha equilibrium -------------------------------------------------------

"""
    saha_x_e(c, z)

Free-electron fraction x_e = n_e/n_H from full Saha equilibrium, including
singly and doubly ionized helium.

Three ionization balances are imposed at once,

    n_e n_HII  / n_HI   = S_H
    n_e n_HeII / n_HeI  = S_He1
    n_e n_HeIII/ n_HeII = S_He2

each of the form S = g (2π m_e kT/h²)^{3/2} e^{-E/kT}, with statistical weights
g = 1, 4, 1 respectively. They share the same n_e, so the system is coupled and
solved by root-finding on x_e rather than species by species.

Valid while the rates beat the expansion, i.e. above z ≈ 5000. Below that, real
recombination lags equilibrium badly (Saha would have recombination finish far
too early) and you want [`recombination`](@ref).
"""
function saha_state(c::Cosmology, z)
    T = c.Tcmb * (1 + z)
    nH = n_H_of_z(c, z)
    fHe = f_He(c)
    A = _debroglie(T)

    S_H = A * exp(-_C.T_of_wavenumber(_C.L_H_ion) / T)
    S_He1 = 4 * A * exp(-_C.T_of_wavenumber(_C.L_He1_ion) / T)
    S_He2 = 1 * A * exp(-_C.T_of_wavenumber(_C.L_He2_ion) / T)

    # Each balance gives an ionization state once n_e is known; they all share
    # the same n_e, so close the loop by root-finding on x_e.
    function states(xe)
        ne = xe * nH
        x_HII = S_H / (S_H + ne)                       # n_HII / n_H

        # The helium abundances are in the ratio
        #     HeI : HeII : HeIII  =  1 : S_He1/n_e : (S_He1/n_e)(S_He2/n_e)
        # but written that way the divisions blow up to Inf when n_e is tiny,
        # and Inf/Inf gives NaN. Multiplying the whole chain through by n_e²
        # is algebraically identical and has no small divisors anywhere.
        w_HeI = ne * ne
        w_HeII = S_He1 * ne
        w_HeIII = S_He1 * S_He2
        denom = w_HeI + w_HeII + w_HeIII
        x_HeII = w_HeII / denom
        x_HeIII = w_HeIII / denom
        (x_HII, x_HeII, x_HeIII)
    end

    function residual(log_xe)
        xe = exp(log_xe)
        x_HII, x_HeII, x_HeIII = states(xe)
        log(x_HII + fHe * (x_HeII + 2 * x_HeIII)) - log_xe
    end

    # The bracket has to reach very low: Saha x_e falls off exponentially once
    # recombination is done (~1e-16 by z = 500, and far below that later), so a
    # naive floor like 1e-13 fails to bracket the root at low redshift.
    xe_max = 1 + 2 * fHe
    xe = exp(_root(residual, (log(1e-250), log(xe_max))))
    x_HII, x_HeII, x_HeIII = states(xe)
    (x_H=x_HII, x_HeII=x_HeII, x_HeIII=x_HeIII, x_e=xe)
end

"Free-electron fraction from full Saha equilibrium (H, He I, He II)."
saha_x_e(c::Cosmology, z) = saha_state(c, z).x_e

"Hydrogen ionization fraction from full Saha equilibrium."
saha_x_H(c::Cosmology, z) = saha_state(c, z).x_H

# --- Reionization -----------------------------------------------------------

"""
    Reionization(; z_reio = 7.67, Δz = 0.5, ...)

The late-time reionization of the intergalactic medium by the first stars and
quasars, in the tanh parameterisation used by CAMB and CLASS.

Recombination leaves the universe neutral with a residual x_e ≈ 2e-4. It does not
stay that way: by z ≈ 6 the IGM is ionized again, and those free electrons scatter
CMB photons. About 5% of them do, which suppresses the CMB anisotropies by e^{-2τ}
-- roughly 10% in C_ℓ -- so this is not a detail that can be skipped before
computing a power spectrum.

    x_e(z) = (1 + f_He - x_rec) · [1 + tanh(y)]/2 + x_rec + (helium term)
    y      = [(1 + z_reio)^1.5 - (1+z)^1.5] / [1.5 (1+z_reio)^0.5 Δz]

The tanh is taken in (1+z)^1.5 rather than in z because that makes the resulting
optical depth nearly independent of the width Δz, so z_reio and τ are close to
interchangeable. The asymptote is 1 + f_He: hydrogen fully ionized and helium
singly ionized. Helium's *second* ionization needs harder photons and happens
later, around z ≈ 3.5, and is given its own tanh.

The default z_reio = 7.67 reproduces Planck 2018's τ = 0.0544. Use
[`z_reio_from_τ`](@ref) to solve for it given a target τ instead.

Reionization is patchy: dense regions form their galaxies first and are ionized first. This does not
change the first-order spectra, but the free electrons scatter light at second order. A region with matter
contrast δ(k) is ionized earlier by

    δ ln(1+z) = b(k) δ(k),   b(k) = bias / (1 + k/k_bias)^slope_bias,

the form measured in radiation-hydrodynamic simulations by Battaglia et al. (arXiv:1211.2821, eqs. 2
and 5, `k_bias` in h/Mpc). On large scales b = 1/δ_c, because a dense region is a universe ahead in its
growth, whatever the sources are; the size of the bubbles sets `k_bias`. `bias = 0` ionizes every
region at the same age. The part of the bubble pattern that is independent of the density does not
contribute to the CMB bispectrum at this order.

The new electrons exchange heat with the CMB. The ultraviolet light also heats the gas: every
photon that ionizes an atom leaves it `heat` eV on average. The default `heat = 0`, as in CLASS, gives the new electrons no energy of their own, and it
leaves the gas far too cold after reionization, because the energy of the photons depends on the
sources. About 5 eV heats the gas to 2×10⁴ K when it is ionized, as in the radiative-transfer
simulations of D'Aloisio et al. (arXiv:1807.09282), and holds it near 10⁴ K. Only the pressure
of the baryons feels this, on scales below a megaparsec.
"""
Base.@kwdef struct Reionization{T<:Real}
    enabled::Bool = true
    z_reio::T = 7.67
    Δz::T = 0.5
    helium2::Bool = true         # He II -> He III, the second helium reionization
    z_helium2::T = 3.5
    Δz_helium2::T = 0.4
    bias::T = 0.593        # patchiness, see above
    k_bias::T = 0.185      # h/Mpc
    slope_bias::T = 0.564
    heat::T = 0.0          # eV per ionizing photon
end
Reionization(enabled, z, Δz, helium2, zs::Real...) =
    ((a, b, c...) = float.(promote(z, Δz, zs...)); Reionization{typeof(a)}(enabled, a, b, helium2, c...))

"No reionization at all. Useful for isolating the recombination history."
const no_reionization = Reionization(enabled=false)

"""
    Injection(; p_ann = 0, Γ_dec = 0, f_dec = 0, f_eff = 1, f_halo = 0, z_halo = 30)

Exotic energy injection into the pre-reionization gas: dark-matter annihilation
and/or decay, in the same parameterisation as CLASS's injection module.

* `p_ann` — annihilation parameter ⟨σv⟩/m_DM in m³ s⁻¹ kg⁻¹. The injected power is
  dE/dV dt = ρ_cdm² c² p_ann, so it scales as (1+z)⁶ and matters earliest.
  (CLASS's `DM_annihilation_efficiency` is this divided by c².)
* `f_halo`, `z_halo` — the erfc((1+z)/(1+z_halo))/(1+z)³ boost once structure forms.
* `Γ_dec`, `f_dec` — decay rate (1/s) and the decaying mass fraction of the DM. The
  power is ρ_cdm c² f_dec Γ e^{−Γt}, scaling as (1+z)³ and mattering latest.
* `f_eff` — deposition efficiency: the fraction of injected energy deposited into
  the gas at the same redshift ("on the spot"). The energy that does deposit is
  split between heating, hydrogen ionization and Lyman-α excitation with the
  Chen–Kamionkowski fractions χ_heat = (1+2x_e)/3, χ_ion = χ_Lyα = (1−x_e)/3.

Injection deposits *into three different equations at once* — T_m directly, x_H
through both ionization and excitation — which is why it lives here and not in a
bolt-on: the CMB constrains p_ann precisely because extra x_e at z ~ 600 widens
the visibility function.
"""
Base.@kwdef struct Injection{T<:Real}
    p_ann::T = 0.0
    f_halo::T = 0.0
    z_halo::T = 30.0
    Γ_dec::T = 0.0
    f_dec::T = 0.0
    f_eff::T = 1.0
end
Injection(ps::Vararg{Real,6}) = (qs = float.(promote(ps...)); Injection{typeof(qs[1])}(qs...))

const no_injection = Injection()

# `iszero` and not `> 0`: a derivative at zero is not zero
_has_injection(inj::Injection) = !iszero(inj.p_ann) || !iszero(inj.Γ_dec * inj.f_dec)

"""
Injected power in J m⁻³ s⁻¹ at redshift `z`. `t_s` is cosmic time in seconds,
needed only for the decay exponential (pass 0.0 when Γ_dec = 0).
"""
function injection_rate(inj::Injection, c::Cosmology, z, t_s)
    ρ_cdm = Ω_c(c) * _C.ρ_crit_SI(c.h) * (1 + z)^3      # kg/m³
    rate = 0.0
    if !iszero(inj.p_ann)
        boost = !iszero(inj.f_halo) ?
                inj.f_halo * erfc((1 + z) / (1 + inj.z_halo)) / (1 + z)^3 : 0.0
        rate += ρ_cdm^2 * _C.c_SI^2 * inj.p_ann * (1 + boost)
    end
    if !iszero(inj.Γ_dec * inj.f_dec)
        rate += ρ_cdm * _C.c_SI^2 * inj.f_dec * inj.Γ_dec * exp(-inj.Γ_dec * t_s)
    end
    rate * inj.f_eff
end

"""
    DarkMatterScattering(; m, σ0, n = 0, σ_He = 0)

Elastic scattering of dark matter of mass `m` (GeV) on protons with momentum-transfer cross
section σ0 vⁿ, `σ0` in cm² and v in units of c. Pass it to [`recombination`](@ref): the
temperatures of dark matter and gas are then evolved together, and the perturbations feel
the drag between the two fluids,

    θ̇_χ ∋ R_χ(θ_b − θ_χ),   R_χ = a ρ_b Y_H σ0 N_n v̄ⁿ⁺¹/(m + m_p),
    v̄² = T_χ/m + T_b/m_p + ⟨V²⟩/3,   N_n = 2^{(5+n)/2} Γ(3+n/2)/(3√π)

(Dvorkin, Blum & Kamionkowski, arXiv:1311.2937; Boddy et al., arXiv:1808.00001, eqs. 1-3, 9).
⟨V²⟩ is the relative bulk velocity in ΛCDM, 10⁻⁸ before z = 10³ and ∝ (1+z)² after. It is
negligible for n ≥ 0; for n < 0 it stands in for a non-linear term. The heat that this relative motion
makes by friction is not included; it matters for the temperature of the gas in the dark ages when n = −4.

`σ_He`, in cm² and with the same power of v, is the cross section on helium nuclei. Its ratio to
σ0 depends on the interaction (coherence, spin, form factor), so it has to be given. Helium then
adds the same drag term with its own mass, abundance and thermal velocity (Boddy et al., eq. A12).
The factor F_He printed in Dvorkin et al., eq. 16, has the ratio of thermal velocities inverted and
does not follow from their eq. 9.
"""
struct DarkMatterScattering{T<:Real}
    m::T
    σ0::T
    n::Int
    σ_He::T
    function DarkMatterScattering(; m, σ0, n=0, σ_He=0.0)
        m > 0 && σ0 >= 0 && σ_He >= 0 ||
            throw(ArgumentError("m must be positive and the cross sections non-negative"))
        n > -5 || throw(ArgumentError("n must be larger than -5"))
        m, σ0, σ_He = float.(promote(m, σ0, σ_He))
        new{typeof(m)}(m, σ0, n, σ_He)
    end
end

const _GeV_SI = 1.602176634e-10                 # J
# k_B T/mc² for a mass in GeV
_thermal(T, m) = _C.k_B_SI * T / (m * _GeV_SI)
const _m_p_GeV = 0.93827208816
const _m_α_GeV = 3.7273794118

"Comoving drag rate R_χ (1/Mpc) of dark matter at `T_χ` on gas at `T_b` (K)."
drag_rate(s::DarkMatterScattering, c::Cosmology, z, T_b, T_χ) =
    _drag_rate(s, c, z, T_b, T_χ, s.σ0, 1 - c.Yp, _m_p_GeV) +
    (iszero(s.σ_He) ? zero(s.σ_He) : _drag_rate(s, c, z, T_b, T_χ, s.σ_He, c.Yp, _m_α_GeV))

# the part due to nuclei of mass `m_B` (GeV) and mass fraction `Y`
function _drag_rate(s::DarkMatterScattering, c::Cosmology, z, T_b, T_χ, σ, Y, m_B)
    N = 2^((5 + s.n) / 2) * gamma(3 + s.n / 2) / (3sqrt(π))
    V² = 1e-8 * min(1.0, (1 + z) / 1e3)^2
    v² = _thermal(T_χ, s.m) + _thermal(T_b, m_B) + V² / 3
    ρ_B = Y * Ω_b(c) * _C.ρ_crit_SI(c.h) * (1 + z)^3               # kg/m³
    M = (s.m + m_B) * _GeV_SI / _C.c_SI^2                              # kg
    ρ_B * σ * 1e-4 / M * N * v²^((s.n + 1) / 2) * _C.Mpc_SI / (1 + z)
end
# rate at which T_χ relaxes to T_b, per e-fold
function _heat_exchange(s, c, z, T_b, T_χ)
    R = _drag_rate(s, c, z, T_b, T_χ, s.σ0, 1 - c.Yp, _m_p_GeV) / (s.m + _m_p_GeV)
    iszero(s.σ_He) || (R += _drag_rate(s, c, z, T_b, T_χ, s.σ_He, c.Yp, _m_α_GeV) / (s.m + _m_α_GeV))
    2 * s.m * R * (1 + z) / H_Mpc(c, scale_factor(z))
end

# T_χ/T_γ from a = 10⁻¹⁰ to `z_end`, while the gas is at the photon temperature
function _early_dm_temperature(s::DarkMatterScattering, c::Cosmology, z_end)
    xs = range(log(1e-10), -log(1 + z_end); length=2000)
    rate(x, r) = (z = exp(-x) - 1; T = c.Tcmb * (1 + z); _heat_exchange(s, c, z, T, r * T))
    r0 = _root(r -> rate(xs[1], r) * (1 - r) - r, (0.0, 1.0))
    f(u, _, x) = [rate(x, u[1]) * (1 - u[1]) - u[1]]
    # at zero cross section the solution vanishes but its derivative does not, so the
    # step is limited directly and not only by the error of the solution
    sol = _finished(solve(ODEProblem(f, [r0], (xs[1], xs[end])), Rodas5P(); reltol=1e-9,
            abstol=1e-14, saveat=xs, dtmax=step(xs), internalnorm=_value_norm),
        "dark-matter temperature")
    xs, [u[1] for u in sol.u]
end

"""
    reionization_x_e(reio, c, z, x_rec)

Free-electron fraction including reionization, smoothly matched onto the residual
`x_rec` left by recombination. At high z the tanh saturates at -1 and this returns
`x_rec` exactly, so it can be applied at every redshift without a switch.
"""
function reionization_x_e(reio::Reionization, c::Cosmology, z, x_rec)
    reio.enabled || return x_rec
    fHe = f_He(c)

    mid = (1 + reio.z_reio)^1.5
    Δ = 1.5 * sqrt(1 + reio.z_reio) * reio.Δz
    y = (mid - (1 + z)^1.5) / Δ
    xe = (1 + fHe - x_rec) * (tanh(y) + 1) / 2 + x_rec

    if reio.helium2
        y2 = (reio.z_helium2 - z) / reio.Δz_helium2
        xe += fHe * (tanh(y2) + 1) / 2
    end
    xe
end

# Case-B recombination of hydrogen and the energy it removes from the gas, m³/s and J m³/s
# (Hui & Gnedin 1997, astro-ph/9612232, appendix).
function _case_B(T)
    λ = 2 * 157807 / T
    2.753e-20 * λ^1.5 / (1 + (λ / 2.74)^0.407)^2.242,
    3.435e-43 * T * λ^1.97 / (1 + (λ / 2.25)^0.376)^3.72
end

# Free-free cooling per electron and per proton, J m³/s, with the thermally averaged Gaunt factor
function _free_free_cooling(T)
    γ2 = 157807 / T
    e2 = _C.α_em * _C.ħ_SI * _C.c_SI                         # e²/4πε₀
    x, w = _gauss_rule(24)
    # ∫₀^∞ g(γ², u) e^{-u} du with u = -ln y
    ḡ = sum(w[i] / 2 * gaunt_ff(γ2, -log((1 + x[i]) / 2)) for i in eachindex(x))
    32π / 3 * sqrt(2π * _C.k_B_SI * T / (3 * _C.m_e_SI)) * e2^3 / (2π * _C.ħ_SI * _C.m_e_SI * _C.c_SI^3) * ḡ
end

"""
Heating of the gas by ultraviolet light [K/s]: `first` when an atom is ionized for the first time, `again` when
it has recombined and is ionized again, minus what recombinations and free-free emission take away,
with `d_again` = dln(again)/dlnT. `spread` [1/s] is the rate at which the energy is shared by more
particles. The ionized share of the volume is fully ionized.
"""
function _ultraviolet_heating(reio, c, z, T, x_rec, x, nH, H)
    fHe = f_He(c)
    rise = -(1 + z) * H * ForwardDiff.derivative(z -> reionization_x_e(reio, c, z, x_rec), z)
    # a new electron without energy of its own still takes its share from the others
    iszero(reio.heat) && return zero(T * x), zero(T * x), zero(T * x), rise / (1 + fHe + x)
    K = 2 / (3 * _C.k_B_SI * (1 + fHe + x))
    E = reio.heat * _C.eV_SI
    pairs = nH * max(x - x_rec, 0.0) * max(x, 1 + fHe)
    function balance(T)
        α, cooling = _case_B(T)
        K * pairs * (E * α - cooling - _free_free_cooling(T))
    end
    again = balance(T)
    K * E * rise, again, iszero(again) ? again : ForwardDiff.derivative(balance, T) * T / again, rise / (1 + fHe + x)
end

# --- The RECFAST system -----------------------------------------------------

"Running integral of samples `f` with spacing `h`; each cell uses the cubic through four nodes."
function _cumulative(f, h)
    n = length(f)
    F = zeros(eltype(f), n)
    F[2] = h / 24 * (9f[1] + 19f[2] - 5f[3] + f[4])
    for i in 3:(n-1)
        F[i] = F[i-1] + h / 24 * (-f[i-2] + 13f[i-1] + 13f[i] - f[i+1])
    end
    F[n] = F[n-1] + h / 24 * (9f[n] + 19f[n-1] - 5f[n-2] + f[n-3])
    F
end

"""
    RecombinationSolution

Interpolated thermal history. Call the accessors rather than touching fields:
[`x_e`](@ref), [`T_matter`](@ref), [`n_e`](@ref).
"""
struct RecombinationSolution{C,I1,I2,I3,I4,I5,I6,I7,S,J<:Injection,F<:Real,Q<:Reionization,L}
    cosmo::C
    x_e_interp::I1     # log(1+z) -> x_e, including reionization
    T_m_interp::I2     # log(1+z) -> T_matter [K]
    τ_interp::I3       # log(1+z) -> Thomson optical depth back to z (full)
    τd_interp::I4      # log(1+z) -> baryon drag optical depth
    τrec_interp::I5    # log(1+z) -> optical depth from recombination alone
    z_min::Float64
    z_max::Float64
    dm::S              # dark-matter temperature and scattering model, or nothing
    injection::J
    atom::@NamedTuple{hydrogen::Symbol, fudge_H::F, gaussian_H::Bool}   # hydrogen model
    x_rec_interp::I6   # log(1+z) -> the x_e that recombination alone would leave
    T_rec_interp::I7   # log(1+z) -> and the temperature
    reionization::Q
    late::L            # (; z, slope): below z, log(1+z) -> dlnT/dlnρ of the reionized gas; or nothing
end

_check_recombination(c::Cosmology, rec::RecombinationSolution) = _same_universe(c, rec.cosmo) || throw(ArgumentError(
    "this recombination belongs to another cosmology: call recombination(c) for the one you use"))

"RECFAST 1.5 double-Gaussian correction to the Lyman-α escape rate."
function _lyman_escape_correction(z)
    lz = log(1 + z)
    1 - 0.14 * exp(-((lz - 7.28) / 0.18)^2) + 0.079 * exp(-((lz - 6.73) / 0.33)^2)
end

"""
Offsets (ω_cb, ω_b X_H, N_eff) of this cosmology from the one at which HyRec's SWIFT correction was fitted. The fit is a function
of T_r, and at given T_r the densities go as ω/T₀³. HyRec-2020 scales the difference ω - ω_fid instead, which is the same
only for T₀ = 2.7255 K.
"""
function _swift_offsets(c::Cosmology)
    s = (2.7255 / c.Tcmb)^3
    _ω_cb_rec(c) * s - 0.14175, Ω_b(c) * c.h^2 * (1 - c.Yp) * s - 0.02242 * (1 - 0.246738546372), _N_eff_of(c) - 3.046
end

"""
    recombination(c; z_start = 5000, z_end = 0, ...)

Integrate the recombination history and return a [`RecombinationSolution`](@ref).

The state vector is `(x_H, x_HeII, log T_m)`:
- `x_H`    = n_HII / n_H,  hydrogen ionization fraction
- `x_HeII` = n_HeII / n_He, singly-ionized helium fraction
- `T_m`    = matter temperature in K

with x_e = x_H + f_He · x_HeII. Doubly-ionized helium is handled by Saha above
`z_start` (it recombines by z ≈ 5000 and never leaves equilibrium).

# Accuracy

Hydrogen follows the effective multi-level atom of HyRec-2020 with its radiative-transfer
correction (`hydrogen = :hyrec`, see `hyrec.jl`). Helium, and hydrogen with `hydrogen = :recfast`, follow
RECFAST 1.5 (Wong, Moss & Scott 2008; Scott & Moss 2009), the default of CAMB, whose
correction terms are calibrated against the full multi-level-atom codes and against the Switzer &
Hirata (2008) helium papers. The two differ by 0.1% in x_e at z = 1200 and by 0.05 to 0.1% in C_ℓ at
ℓ > 1500. Beyond the textbook Peebles treatment RECFAST carries:

  * `fudge_H = 1.125`, retuned in 2012 to match HyRec/CosmoRec. A plain
    three-level hydrogen atom recombines measurably too slowly; this absorbs
    the leading effect of the ~100 bound levels a real atom has.
  * `gaussian_H`, a double-Gaussian correction to the Lyman-α escape rate K.
    This is how the two-photon and radiative-transfer physics of the
    multi-level codes is folded into a two-level equation.
  * Helium via **Sobolev escape probability** rather than a bare λ³/8πH, so the
    optically thin limit is right and not just the thick one.
  * **H I continuum opacity** during helium recombination (Switzer & Hirata
    2008 I; Kholupenko et al. 2007 fit). Neutral hydrogen is already present
    while helium is still recombining, and it absorbs the He I line photons
    that would otherwise have re-ionized helium. This *accelerates* He I
    recombination substantially and is the single largest helium correction.
  * The **2³P₁ → 1¹S₀ intercombination line** (`triplets`), a second, forbidden
    recombination pathway. Its Einstein coefficient is 177 s⁻¹ against the
    singlet's 1.8e9 s⁻¹ -- ten million times weaker -- but the singlet channel
    is so throttled by its own resonant opacity that the forbidden line still
    competes.

Set `hydrogen = :recfast, fudge_H = 1.14, gaussian_H = false, sobolev_He = false, triplets = false`
to recover the original RECFAST 1.0 of Seager, Sasselov & Scott.

Atoms are ionized by the light of the CMB, so those rates follow its temperature. RECFAST, and CAMB with it, use the temperature
of the gas; `hydrogen = :recfast, photoionization = :gas` does the same, to compare with them. The corrections of RECFAST were fitted
with this choice, so in the standard universe it is also closer to HyRec: 0.2% in x_e between z = 700 and 1400, against 0.4%. When
something heats the gas it is wrong, because warm gas does not ionize the atoms.

The system is stiff: the reaction rates dwarf H at early times, which is
precisely why Saha holds there. It needs an implicit solver.
"""
function recombination(c::Cosmology;
    z_start=5000.0, z_end=0.0,
    fudge_H=1.125,          # RECFAST 1.5 value, matched to HyRec/CosmoRec
    fudge_He=0.86,          # exponent qb in the H-continuum-opacity fit
    gaussian_H=true,        # double-Gaussian correction to K_H
    sobolev_He=true,        # Sobolev escape + H continuum opacity for He I
    triplets=true,          # 2³P₁ -> 1¹S₀ intercombination channel
    reionization=Reionization(),
    injection=no_injection,
    scattering=nothing,     # DarkMatterScattering, or nothing
    hydrogen=:hyrec,        # the HyRec-2020 SWIFT model, or :recfast
    photoionization=:light, # at the temperature of the CMB, or of the :gas
    reltol=1e-10, abstol=1e-12)

    hydrogen in (:recfast, :hyrec) ||
        throw(ArgumentError("hydrogen must be :recfast or :hyrec"))
    photoionization in (:light, :gas) || throw(ArgumentError("photoionization must be :light or :gas"))

    fHe, nH0 = f_He(c), n_H_of_z(c, 0.0)
    Tr(z) = c.Tcmb * (1 + z)

    dω_cb, dω_bH, dNeff = _swift_offsets(c)
    # HyRec's hydrogen model needs its rate tables (0.004 < T_R < 0.4 eV, i.e.
    # z ≲ 1700). Above that hydrogen is pinned to Saha by enormous rates and the
    # RECFAST equation is exact; below the table floor (z ≈ 16) recombination has
    # been frozen for ages. Use the tabulated model exactly where it exists.
    swift_lo, swift_hi = 0.0042, 0.395

    inj_on = _has_injection(injection)
    # Cosmic time, for the decay exponential only. age() runs a quadrature, and a
    # quadrature inside a stiff ODE right-hand side is the recurring mistake of
    # this codebase -- tabulate it once.
    t_of_z = if !iszero(injection.Γ_dec * injection.f_dec)
        lzs = range(0.0, log(1 + z_start); length=400)
        ln_t = _smooth_table(lzs, [log(age(c, expm1(lz)) * _C.Gyr_SI) for lz in lzs])
        z -> exp(ln_t(log(1 + z)))
    else
        z -> 0.0
    end
    E_H_ion_J = _C.k_B_SI * _C.T_of_wavenumber(_C.L_H_ion)      # 13.6 eV in J
    E_H_lya_J = _C.k_B_SI * _C.T_of_wavenumber(_C.L_H_alpha)    # 10.2 eV in J
    Tw = _C.T_of_wavenumber

    # Level energies as temperatures.
    K_ion_H = Tw(_C.L_H_ion)                       # 157 807 K
    K_Lyα_H = Tw(_C.L_H_alpha)                     # 118 376 K
    K_2s_H = K_ion_H - K_Lyα_H                    #  39 431 K (n=2 binding)
    K_ion_He1 = Tw(_C.L_He1_ion)
    K_2s_He1 = Tw(_C.L_He1_ion - _C.L_He_2s)        # He I 2¹S binding
    K_2s1s_He1 = Tw(_C.L_He_2s)                      # 2¹S -> 1¹S energy
    K_2p2s_He1 = Tw(_C.L_He_2p - _C.L_He_2s)         # singlet 2p-2s splitting
    K_2Pt2St = Tw(_C.L_He_2Pt - _C.L_He_2St)       # triplet 2³P-2³S splitting
    K_2St_ion = Tw(_C.L_He2St_ion)                  # ionization from 2³S
    K_2St1s = Tw(_C.L_He_2St)                     # 2³S -> 1¹S energy

    λ_Lyα = 1 / _C.L_H_alpha                        # m
    CK_H = λ_Lyα^3 / (8π)
    CK_He = (1 / _C.L_He_2p)^3 / (8π)

    m_He = _C.m_He_SI

    # H(z) as a spline, since each value of E(a) costs a momentum integral when a neutrino has mass.
    # The history is the same to 4e-10 as with the integral itself, in a third of the time.
    H0 = 100 * c.h * 1e3 / _C.Mpc_SI
    lnH_nodes = range(0.0, log(1 + z_start) + 0.01; length=2000)
    lnH_of = _smooth_table(lnH_nodes, [log(H_SI(c, expm1(y))) for y in lnH_nodes])

    # `reio` ionizes the gas as far as its temperature is concerned. The atoms that it has not reached
    # yet stay at the temperature `cold(z)`, and it is they that go on recombining.
    function rhs!(du, u, (reio, cold), z)
        x_H = clamp(u[1], 0.0, 1.0)
        x_HeII = clamp(u[2], 0.0, 1.0)
        T_m = exp(u[3])

        T_r = Tr(z)
        nH = nH0 * (1 + z)^3
        n_He_tot = fHe * nH
        Hz = exp(lnH_of(log(1 + z)))
        x_e = x_H + fHe * x_HeII
        x_gas = reionization_x_e(reio, c, z, x_e)
        T_a = cold === nothing ? T_m : cold(z)
        # The gas captures electrons at its own temperature. What ionizes and excites the atoms is the light of the
        # CMB, at T_r, and detailed balance holds at that temperature. RECFAST takes the gas here too.
        T_i = photoionization === :light ? T_r : T_a
        Adb = _debroglie(T_i)

        n_1s = (1 - x_H) * nH             # neutral hydrogen
        n_He1 = (1 - x_HeII) * n_He_tot    # neutral helium

        # ---- Hydrogen ------------------------------------------------------
        aH = α_H(T_a, fudge_H)
        aH_r = α_H(T_i, fudge_H)
        βH = aH_r * Adb * exp(-K_2s_H / T_i)          # photoionization from n=2
        β_ground_H = aH_r * Adb * exp(-K_ion_H / T_i)   # detailed balance vs 1s

        # K is the inverse rate at which Lyman-α photons redshift out of the
        # line. The Gaussian correction stands in for the multi-level-atom and
        # two-photon physics that a three-level model cannot represent.
        K_H = CK_H / Hz
        if gaussian_H
            K_H *= _lyman_escape_correction(z)
        end

        TR_eV = _HY_kB * T_r
        # the table ends where the gas is ten times hotter than the light
        if hydrogen === :hyrec && swift_lo < TR_eV < swift_hi && T_a < 10T_r
            dxlna, w_lya = hyrec_dxHII_dlna(x_e, x_H, nH * 1e-6, Hz,
                _HY_kB * T_a, TR_eV, dω_cb, dω_bH, dNeff)
            dxH = -dxlna / (1 + z)
        else
            C_H = (1 + K_H * _C.Λ_2s1s_H * n_1s) /
                  (1 + K_H * (_C.Λ_2s1s_H + βH) * n_1s)
            dxH = C_H * (x_e * x_H * nH * aH - β_ground_H * (1 - x_H)) / (Hz * (1 + z))
            w_lya = 1 - C_H
        end

        # ---- Exotic energy injection ----------------------------------------
        # Direct ionizations spend 13.6 eV each; Lyman-α excitations ionize only
        # the fraction w_lya that fails to decay back to the ground state. Same
        # structure as CLASS's wrap_recfast.c / wrap_hyrec.c, so the codes are
        # comparable term by term.
        if inj_on
            x = clamp(x_gas, 0.0, 1.0)
            dE = injection_rate(injection, c, z, t_of_z(z))     # J/m³/s
            χ_ion = (1 - x) / 3
            χ_lya = (1 - x) / 3
            χ_heat = min((1 + 2x) / 3, 1.0)
            dxH -= (χ_ion * dE / E_H_ion_J + χ_lya * dE * w_lya / E_H_lya_J) /
                   (nH * Hz * (1 + z))
            # what ionizes an atom is spent, and the new electron takes its share of the heat of the gas
            du_inj = (χ_heat * dE / (1.5 * _C.k_B_SI) - T_m * χ_ion * dE / E_H_ion_J) /
                     (nH * (1 + fHe + x_gas) * Hz * (1 + z))
        else
            du_inj = 0.0
        end

        # ---- Helium: singlet channel (2¹P₁ -> 1¹S₀) -------------------------
        # RECFAST also goes back to the plain rate below x_HeII = 5e-9. Nothing happens there
        # physically, and a jump in the rate holds the solution at the threshold: 270 000 steps
        # instead of 2 600.
        # The factor 4 = 2·g_HeII/g_HeI is the Saha degeneracy ratio detailed
        # balance ties β to. Hydrogen's happens to be 1; helium's is not.
        aHe = α_He(T_a)
        βHe = 4 * α_He(T_i) * Adb * exp(-K_2s_He1 / T_i)
        β_ground_He = βHe * exp(-K_2s1s_He1 / T_i)

        # 2s and 2p are split in helium (unlike hydrogen, where they are
        # degenerate), so the escape term must be reweighted between them.
        He_Boltz = exp(-K_2p2s_He1 / T_i)

        if !sobolev_He || x_HeII > 0.98
            K_He = CK_He / Hz
        else
            # Sobolev escape probability: correct in *both* the optically thick
            # limit (where it reduces to λ³/8πH) and the thin limit.
            τ_He_s = _C.A2P_s * CK_He * 3 * n_He1 / Hz
            p_He_s = iszero(τ_He_s) ? one(τ_He_s) : -expm1(-τ_He_s) / τ_He_s
            A_esc = _C.A2P_s * p_He_s

            if x_H < 0.9999999
                # Continuum opacity from neutral hydrogen. Once any H I exists
                # it soaks up the He I resonance photons that would otherwise
                # re-ionize helium, opening an escape route the pure-helium
                # calculation does not have. This is the dominant He correction.
                doppler = _C.c_SI * _C.L_He_2p *
                          sqrt(2 * _C.k_B_SI * T_a / (m_He * _C.c_SI^2))
                γ_2Ps = 3 * _C.A2P_s * fHe * (1 - x_HeII) * _C.c_SI^2 /
                        (sqrt(π) * _C.σ_He_2Ps * 8π * doppler * (1 - x_H)) /
                        (_C.c_SI * _C.L_He_2p)^2
                A_Hcon = _C.A2P_s / (1 + 0.36 * γ_2Ps^fudge_He)   # pb = 0.36, KIV 2007
                A_esc += A_Hcon
            end
            K_He = 1 / (A_esc * 3)                    # times n_He1 below
        end

        K_n = sobolev_He && x_HeII <= 0.98 ? K_He : K_He * n_He1
        C_He = (He_Boltz + K_n * _C.Λ_2s1s_He1) / (He_Boltz + K_n * (_C.Λ_2s1s_He1 + βHe))
        dxHe = C_He * (x_e * x_HeII * nH * aHe - β_ground_He * (1 - x_HeII)) /
               (Hz * (1 + z))

        # ---- Helium: triplet channel (2³P₁ -> 1¹S₀) -------------------------
        if triplets && x_HeII < 0.98
            α_trip, α_trip_r = (_verner_ferland(T, _C.a_trip, _C.b_trip) for T in (T_a, T_i))
            β_trip = α_trip_r * Adb * exp(-K_2St_ion / T_i) * (4 / 3)

            τ_He_t = _C.A2P_t * n_He1 * 3 / (8π * Hz * _C.L_He_2Pt^3)
            p_He_t = iszero(τ_He_t) ? one(τ_He_t) : -expm1(-τ_He_t) / τ_He_t
            A_esc_t = _C.A2P_t * p_He_t

            if x_H < 0.99999
                doppler_t = _C.c_SI * _C.L_He_2Pt *
                            sqrt(2 * _C.k_B_SI * T_a / (m_He * _C.c_SI^2))
                γ_2Pt = 3 * _C.A2P_t * fHe * (1 - x_HeII) * _C.c_SI^2 /
                        (sqrt(π) * _C.σ_He_2Pt * 8π * doppler_t * (1 - x_H)) /
                        (_C.c_SI * _C.L_He_2Pt)^2
                A_esc_t += _C.A2P_t / (1 + 0.66 * γ_2Pt^0.9) / 3   # KIV 2007
            end

            # A e^{-K₁/T} / (β + A e^{-K₁/T}), with one exponential so that cold gas gives no 0/0
            Cf_t = 1 / (1 + α_trip_r * Adb * (4 / 3) * exp((K_2Pt2St - K_2St_ion) / T_i) / A_esc_t)
            dxHe += (x_e * x_HeII * nH * α_trip -
                     (1 - x_HeII) * 3 * β_trip * exp(-K_2St1s / T_i)) *
                    Cf_t / (Hz * (1 + z))
        end

        # ---- Matter temperature --------------------------------------------
        # Compton scattering off the CMB drags T_m toward T_r; adiabatic
        # expansion cools it as (1+z)². The competition thermally decouples the
        # gas a little after it decouples chemically. Evolved in log to keep it
        # positive -- by z = 0 it has fallen four orders of magnitude and a bare
        # T_m would step straight through zero and poison the rate fits.
        Γ_C = 8 * _C.σ_T_SI * _C.a_rad_SI * T_r^4 /
              (3 * _C.m_e_SI * _C.c_SI) * x_gas / (1 + fHe + x_gas)
        dTm = Γ_C * (T_m - T_r) / (Hz * (1 + z)) + 2 * T_m / (1 + z) - du_inj

        if scattering !== nothing
            T_χ = u[4] * T_r                       # zero without scattering
            Γχ = _heat_exchange(scattering, c, z, T_m, T_χ)
            μ_b = _C.m_H_SI * (1 + 3.9715 * fHe) / (1 + fHe + x_gas) * _C.c_SI^2 / _GeV_SI
            share = μ_b * Ω_c(c) / (scattering.m * Ω_b(c))       # n_χ/n_gas
            dTm += share * Γχ * (T_m - T_χ) / (1 + z)
            du[4] = (u[4] - Γχ * (T_m / T_r - u[4])) / (1 + z)
        end

        if reio.enabled
            first_, again, d_again, spread = _ultraviolet_heating(reio, c, z, T_m, x_e, x_gas, nH, Hz)
            dTm -= (first_ + again - spread * T_m) / (Hz * (1 + z))
            # δT/T = β δρ/ρ, for matter that grows at the rate f = dln δ/dln a
            β, f = u[end-1], u[end]
            du[end-1] = -((2 / 3 - β) * f + (again * (1 + (d_again - 1) * β) -
                                             β * (first_ + Γ_C * T_r)) / (T_m * Hz)) / (1 + z)
            dlnH = Interpolations.gradient(lnH_of, log(1 + z))[1]
            du[end] = (f^2 + (2 - dlnH) * f - 1.5 * _ρ_cb(c, scale_factor(z)) * (H0 / Hz)^2) / (1 + z)
        end

        du[1] = dxH
        du[2] = dxHe
        du[3] = dTm / T_m
        nothing
    end

    st = saha_state(c, z_start)
    # every parameter the right-hand side depends on decides the number type
    R = typeof(H_SI(c, z_start) * n_H_of_z(c, z_start) * Tr(z_start) * fHe * float(fudge_H) *
               fudge_He * injection_rate(injection, c, z_start, 0.0) * injection.f_eff *
               (scattering === nothing ? 1.0 : scattering.m * scattering.σ0 * scattering.σ_He))
    u0 = R[st.x_H, st.x_HeII + st.x_HeIII, log(Tr(z_start))]      # helium that has lost an electron or two
    if scattering !== nothing
        x_early, r_early = _early_dm_temperature(scattering, c, z_start)
        push!(u0, r_early[end])
    end

    prob = ODEProblem(rhs!, u0, (z_start, z_end), (no_reionization, nothing))
    sol = _finished(solve(prob, Rodas5P(); reltol, abstol, internalnorm=_value_norm),
        "recombination")

    # Resample onto a log(1+z) grid: x_e varies over five decades and a linear
    # z grid wastes almost all its points where nothing happens.
    lz = range(log(1 + z_end), log(1 + z_start); length=4000)
    zs = expm1.(lz)
    tms = zeros(eltype(sol.u[1]), length(zs))
    xes_rec = similar(tms)
    xes = zeros(typeof(reionization_x_e(reionization, c, 0.0, tms[1])), length(zs))
    for (i, z) in enumerate(zs)
        uu = sol(z)
        x_rec = clamp(uu[1], 0.0, 1.0) + fHe * clamp(uu[2], 0.0, 1.0)
        # the last He²⁺, in Saha equilibrium: 2e-4 of x_e at z = 5000
        z > 3000 && (x_rec += fHe * saha_state(c, z).x_HeIII)
        # Reionization is layered on top of the recombination history rather than
        # evolved: the astrophysics driving it -- when the first stars light up,
        # how their ionizing photons escape -- is not something the atomic-physics
        # ODE above knows about. It is parameterised, not derived.
        xes_rec[i] = x_rec
        xes[i] = reionization_x_e(reionization, c, z, x_rec)
        tms[i] = exp(uu[3])
    end

    # Once reionization starts, the temperature follows from the same equations with its electrons.
    tms_rec, late = tms, nothing
    first_on = findlast(i -> _value(xes[i] - xes_rec[i]) > 1e-8, eachindex(zs))
    if first_on !== nothing && first_on < length(zs)
        z_on = zs[first_on+1]
        u = sol(z_on)
        dlnT = -sol(z_on, Val{1})[3] * (1 + z_on)           # dlnT/dln a
        # reionization may carry derivatives that the history before it does not
        start = [u; -dlnT / 3; one(dlnT)] .* one(reionization.z_reio)
        after = _finished(solve(ODEProblem(rhs!, start, (z_on, z_end), (reionization, z -> exp(sol(z)[3]))),
                Rodas5P(); reltol, abstol, internalnorm=_value_norm), "reionization")
        tms = [z < z_on ? exp(after(z)[3]) : T for (z, T) in zip(zs, tms)]
        late = (; z=z_on, slope=_smooth_table(range(log(1 + z_end), log(1 + z_on); length=first_on + 1),
            [after(z)[end-1] for z in zs[1:first_on+1]]))
        if scattering !== nothing
            χ_late = [after(z)[4] for z in zs[1:first_on]]
        end
    end

    # Accumulate the two optical depths once, on the same grid, by a fourth-order
    # rule in log(1+z). Recomputing τ from scratch inside every visibility() call is a
    # nested quadrature and turns any sweep over redshift into an O(N²) crawl --
    # and the perturbation layer evaluates τ and g at every step of every mode.
    #
    #   dτ/dz      = n_e σ_T / [(1+z) H]        (Thomson)
    #   dτ_drag/dz = n_e σ_T / [(1+z) H R]      (baryon drag: R scatterings
    #                                            are needed to move one baryon)
    # and with x = log(1+z), dz = (1+z) dx, so the (1+z) cancels.
    dτ, dτd, dτr = similar(xes), similar(xes), similar(xes)
    for (i, z) in enumerate(zs)
        a = scale_factor(z)
        pre = nH0 * (1 + z)^3 * _C.Mpc_SI^3 * _C.σ_T_Mpc2 / H_Mpc(c, a)  # dτ/dlog(1+z) per x_e
        dτ[i] = xes[i] * pre
        dτd[i] = xes[i] * pre / R_baryon(c, a)
        dτr[i] = xes_rec[i] * pre
    end

    τs, τds, τrs = _cumulative.((dτ, dτd, dτr), step(lz))

    table(y) = _smooth_table(lz, y)
    dm = nothing
    if scattering !== nothing
        # T_χ/T_γ over ln(1+z), the early solution joined to the coupled one
        l_early = -reverse(collect(x_early))
        keep = findall(>(last(lz) + 1e-9), l_early)
        l = vcat(collect(lz), l_early[keep])
        dm = (; model=scattering,
            ratio=_smooth_table(l, vcat([late !== nothing && z < late.z ? χ_late[i] : sol(z)[4]
                                         for (i, z) in enumerate(zs)], reverse(r_early)[keep])))
    end
    RecombinationSolution(c, table(xes), table(tms), table(τs), table(τds), table(τrs),
        float(z_end), float(z_start), dm, injection,
        (; hydrogen, fudge_H=float(fudge_H), gaussian_H=Bool(gaussian_H)), table(xes_rec), table(tms_rec), reionization, late)
end

"""
    T_dark_matter(r, z)

Temperature (K) of dark matter that scatters on the gas; see [`DarkMatterScattering`](@ref).
"""
function T_dark_matter(r::RecombinationSolution, z)
    r.dm === nothing && throw(ArgumentError("this history has no dark-matter scattering"))
    r.dm.ratio(clamp(log(1 + z), 0.0, log(1e10))) * r.cosmo.Tcmb * (1 + z)
end

"""
    x_e(r, z)

Free-electron fraction x_e = n_e/n_H.

Above the ODE start redshift this falls back to full Saha equilibrium, which is
exact there: the reaction rates beat the expansion by many orders of magnitude,
so the gas has no choice but to sit in equilibrium. Extrapolating the
interpolant instead would be both slower and wrong.
"""
function x_e(r::RecombinationSolution, z)
    z > r.z_max && return saha_x_e(r.cosmo, z)
    r.x_e_interp(log(1 + z))
end

"""
    T_matter(r, z)

Baryon temperature in K. Locked to T_cmb while Compton scattering is efficient,
then falls as (1+z)² once the gas decouples thermally.
"""
function T_matter(r::RecombinationSolution, z)
    z > r.z_max && return r.cosmo.Tcmb * (1 + z)
    r.T_m_interp(log(1 + z))
end

"Free-electron number density in m⁻³."
n_e(r::RecombinationSolution, z) = x_e(r, z) * n_H_of_z(r.cosmo, z)

# --- Optical depth and visibility -------------------------------------------

"""
    τ_dot(r, a)

dτ/dη = -a n_e σ_T, in 1/Mpc. Negative because τ is measured backward from the
observer. This is the quantity the Boltzmann hierarchy actually consumes: it is
the photon scattering rate, and its magnitude relative to k sets whether the
photons are tightly coupled to the baryons or free-streaming.
"""
function τ_dot(r::RecombinationSolution, a)
    z = redshift(a)
    ne_Mpc3 = n_e(r, z) * _C.Mpc_SI^3          # m⁻³ -> Mpc⁻³
    -a * ne_Mpc3 * _C.σ_T_Mpc2
end

"""
    optical_depth(r, z)

Thomson optical depth back to redshift z,

    τ(z) = ∫₀^z  n_e σ_T c  dz'/[(1+z') H(z')]

Dimensionless; τ(z_*) = 1 defines the surface of last scattering. Precomputed
at construction, so this is an interpolation lookup.
"""
optical_depth(r::RecombinationSolution, z) = r.τ_interp(log(1 + z))

"""
    dτ_dz(r, z)

dτ/dz, the differential scattering probability per unit redshift.
"""
function dτ_dz(r::RecombinationSolution, z)
    c = r.cosmo
    ne_Mpc3 = n_e(r, z) * _C.Mpc_SI^3
    ne_Mpc3 * _C.σ_T_Mpc2 / ((1 + z) * H_Mpc(c, scale_factor(z)))
end

"""
    visibility(r, z)

The visibility function g(z) = (dτ/dz)·e^{-τ}, normalised so ∫g dz = 1.

This is the probability density that a CMB photon we see today last scattered
at redshift z. Its peak *is* the last-scattering surface, and its finite width
is why that surface has a thickness rather than being a sharp shell -- which in
turn is what damps the high-ℓ acoustic peaks.
"""
visibility(r::RecombinationSolution, z) = dτ_dz(r, z) * exp(-optical_depth(r, z))

"""
    τ_reio(r)

Optical depth to reionization: the Thomson depth from today to the start of reionization,
z_reio + 8Δz, where the tanh has risen by 1e-7. This is the τ of CAMB, CLASS and Planck. The
electrons left over from recombination add 0.0002 more by z = 50; [`optical_depth`](@ref)
gives the full depth to any redshift.

This is one of the six parameters of ΛCDM, and it is almost entirely degenerate
with the amplitude A_s in the CMB -- both scale C_ℓ, and only the large-scale
polarization breaks the degeneracy. Planck 2018: τ = 0.0544 ± 0.0073.
"""
τ_reio(r::RecombinationSolution) =
    optical_depth(r, r.reionization.z_reio + 8r.reionization.Δz)

"""
    z_reio_from_τ(c, τ_target; kws...)

Invert τ(z_reio) to find the reionization redshift giving a target optical depth.
CAMB and CLASS both offer this, because τ is what the CMB measures and z_reio is
what the model is parameterised by.
"""
function z_reio_from_τ(c::Cosmology, τ_target; kws...)
    f(zr) = τ_reio(recombination(c; reionization=Reionization(z_reio=zr), kws...)) - τ_target
    _root(f, (2.0, 25.0); method=A42(), xatol=1e-9)
end

"""
    recombination_optical_depth(r, z)

Optical depth back to `z` counting only the electrons left free by recombination,
excluding those liberated again by reionization.
"""
recombination_optical_depth(r::RecombinationSolution, z) = r.τrec_interp(log(1 + z))

"""
    z_star(r)

Redshift of last scattering, defined by τ(z_*) = 1.

Deliberately measured against the *recombination* optical depth, not the total.
Reionization contributes τ ≈ 0.054 of its own, and counting it would push the
τ = 1 crossing down to z ≈ 1085 -- but those low-redshift scatterings are not what
"last scattering" means. The surface that stamps the acoustic peaks onto the CMB
is the recombination one, and this is the convention Planck's 1089.92 uses.
"""
function z_star(r::RecombinationSolution)
    _root(z -> recombination_optical_depth(r, z) - 1, (500.0, 2000.0))
end

# --- Sound horizon and the drag epoch ---------------------------------------

"""
    R_baryon(c, a)

Baryon-to-photon momentum density ratio, R = 3ρ_b/(4ρ_γ). It is what makes the
photon-baryon fluid heavy: the sound speed is c/√(3(1+R)), so R suppresses the
oscillation frequency and is directly responsible for the alternating peak
heights in the CMB.
"""
R_baryon(c::Cosmology, a) = 3 * Ω_b(c) * a / (4 * Ω_γ(c))

"Sound speed of the photon-baryon fluid, in units of c."
sound_speed(c::Cosmology, a) = 1 / sqrt(3 * (1 + R_baryon(c, a)))

"""
    sound_horizon(c, z)

Comoving distance a sound wave has travelled by redshift z, in Mpc:

    r_s(z) = ∫_z^∞  c_s(z') dz' / H(z')  =  ∫₀^a  c_s da'/(a'² H)

Evaluated at the drag epoch this is *the* standard ruler: it sets the BAO scale
and the CMB acoustic peak spacing.
"""
function sound_horizon(c::Cosmology, z; rtol=1e-10)
    a_end = scale_factor(z)
    integrand(a) = sound_speed(c, a) / (a^2 * E(c, a))
    hubble_distance(c) * _integral(integrand, 0.0, a_end; rtol)
end

"""
    z_drag(r)

The baryon drag epoch, where the *baryons* stop being dragged by the photons.
Defined by τ_drag(z_d) = 1 with

    τ_drag(z) = ∫₀^z  (dτ/dz') / R  dz'

The 1/R weighting is the whole point, and it is why z_drag ≈ 1060 differs from
z_* ≈ 1090: what decouples a photon is one scattering, but to change a baryon's
momentum takes R scatterings, since the baryons carry R times the momentum. In
our universe R ≈ 0.6 at recombination, so the baryons are released slightly
*after* the photons.
"""
drag_optical_depth(r::RecombinationSolution, z) = r.τd_interp(log(1 + z))

function z_drag(r::RecombinationSolution)
    _root(z -> drag_optical_depth(r, z) - 1, (500.0, 2000.0))
end

"Sound horizon at the drag epoch, in Mpc -- the BAO standard ruler."
r_drag(r::RecombinationSolution) = sound_horizon(r.cosmo, z_drag(r))

"Sound horizon at last scattering, in Mpc."
r_star(r::RecombinationSolution) = sound_horizon(r.cosmo, z_star(r))

"""
    θ_star(r)

Angular size of the sound horizon at last scattering, θ_* = r_s(z_*)/D_M(z_*).
The single best-measured number in cosmology (Planck: 100θ_* = 1.04109 ± 0.00030).
"""
function θ_star(r::RecombinationSolution)
    zs = z_star(r)
    sound_horizon(r.cosmo, zs) / transverse_comoving_distance(r.cosmo, zs)
end
