"""
Energy components of the universe.

Everything the background knows about a component is captured by one function,
`ρ_over_ρc0(species, a)`: the energy density at scale factor `a` in units of
today's critical density. The expansion rate is then just a sum over species,

    E(a)² = Σ_s ρ_over_ρc0(s, a)

Adding a new component -- early dark energy, a sterile neutrino, a scalar
field, an unusual equation of state -- means adding one method, not touching
the rest of the package. This is why the old FlatLCDM/OpenWCDM/... struct
zoo, which baked Ω_m/Ω_r/Ω_Λ in as fields, is gone.

Pressure `w(species, a)` is supplied where it is well defined; the
perturbation equations need it, and the massive-neutrino case is the one that
actually earns its keep.
"""

using QuadGK: quadgk

abstract type Species end

"""
    ρ_over_ρc0(s::Species, a)

Energy density of `s` at scale factor `a`, in units of the critical density
today. Every species must implement this.
"""
function ρ_over_ρc0 end

"""
    w(s::Species, a)

Equation-of-state parameter P/ρ.
"""
function w end

"Density parameter today, Ω_s = ρ_s(a=1)/ρ_c0."
Ω0(s::Species) = ρ_over_ρc0(s, one(Float64))

# --- Pressureless matter ----------------------------------------------------

"""
    ColdDarkMatter(Ω_c)

Collisionless, pressureless matter. ρ ∝ a⁻³.
"""
struct ColdDarkMatter{T<:Real} <: Species
    Ω::T
end
ρ_over_ρc0(s::ColdDarkMatter, a) = s.Ω / a^3
w(::ColdDarkMatter, a) = 0

"""
    Baryons(Ω_b)

Baryonic matter. Dynamically identical to CDM in the background (ρ ∝ a⁻³) but
tracked separately: it is tightly coupled to the photons before recombination,
and the thermodynamics and perturbation layers need Ω_b on its own.
"""
struct Baryons{T<:Real} <: Species
    Ω::T
end
ρ_over_ρc0(s::Baryons, a) = s.Ω / a^3
w(::Baryons, a) = 0

# --- Radiation --------------------------------------------------------------

"""
    Photons(Ω_γ)

The CMB. ρ ∝ a⁻⁴, w = 1/3. Construct from the CMB temperature with
`photons_from_Tcmb` rather than guessing Ω_γ.
"""
struct Photons{T<:Real} <: Species
    Ω::T
end
ρ_over_ρc0(s::Photons, a) = s.Ω / a^4
w(::Photons, a) = 1 // 3

photons_from_Tcmb(Tcmb, h) = Photons(Constants.Ω_γ(Tcmb, h))

"""
    MasslessNeutrinos(Ω_ν)

A relativistic neutrino background, or any other relativistic relic. ρ ∝ a⁻⁴.

The standard normalisation for `N` effectively-massless species is
Ω_ν = N · (7/8) · (4/11)^(4/3) · Ω_γ, which [`massless_neutrinos`](@ref)
applies for you.
"""
struct MasslessNeutrinos{T<:Real,X<:Tuple,E} <: Species
    Ω::T
    ξ_slots::X
    ξ_νe::E
end
MasslessNeutrinos(Ω::Real) = MasslessNeutrinos(Ω, (), nothing)
MasslessNeutrinos(Ω::Real, ξ_slots::Tuple) =
    MasslessNeutrinos(Ω, ξ_slots, nothing)
ρ_over_ρc0(s::MasslessNeutrinos, a) = s.Ω / a^4
w(::MasslessNeutrinos, a) = 1 // 3

"Ω_ν for `N_eff` massless species given the photon density."
function massless_neutrinos(N_eff, Ω_γ; ξ_slots=(), ξ_νe=nothing)
    MasslessNeutrinos(
        N_eff * (7 / 8) * Constants.T_ν_over_T_γ^4 * Ω_γ,
        Tuple(float.(ξ_slots)),
        ξ_νe === nothing ? nothing : float(ξ_νe),
    )
end

# --- Massive neutrinos ------------------------------------------------------

# --- neutrino phase-space distribution --------------------------------------

"""
    NeutrinoDistribution

The momentum distribution f₀(q) (q = p/T_ν in units of the present neutrino
temperature) that a neutrino species is born with. The default is a Fermi–Dirac
gas; a nonzero degeneracy parameter ξ = μ/T encodes a lepton asymmetry, and
[`TabulatedNu`](@ref) carries an arbitrary numerically-specified f₀. Everything
downstream — the background ρ, p and the free-streaming perturbation hierarchy —
is built from `nu_f0` and `nu_dlnf0`, so the distribution enters the physics in
exactly one place.
"""
abstract type NeutrinoDistribution end

"""
    FermiDirac(ξ = 0)

Pair-averaged neutrino plus antineutrino Fermi–Dirac distribution

    f₀(q) = 1/2 [1/(e^{q−ξ}+1) + 1/(e^{q+ξ}+1)]

with degeneracy parameter ξ = μ/T. The antineutrino chemical potential is −μ,
so this is the distribution whose energy integral obeys the standard exact
even-in-ξ density enhancement. ξ = 0 is the standard case.
"""
struct FermiDirac{T<:Real} <: NeutrinoDistribution
    ξ::T
end
FermiDirac() = FermiDirac(0.0)
# 1/(eᵘ + 1) without the overflow of eᵘ, whose derivative would be NaN
@inline _fermi(u) = u > 0 ? exp(-u) / (1 + exp(-u)) : 1 / (1 + exp(u))
@inline function nu_f0(d::FermiDirac, q)
    fp, fm = _fermi(q - d.ξ), _fermi(q + d.ξ)
    (fp + fm) / 2
end
@inline function nu_dlnf0(d::FermiDirac, q)
    fp, fm = _fermi(q - d.ξ), _fermi(q + d.ξ)
    den = fp + fm
    iszero(den) && return -q  # exact exponential-tail limit, avoids 0/0
    -q * (fp * (1 - fp) + fm * (1 - fm)) / den
end

"""
    TabulatedNu(f0, dlnf0)

Arbitrary neutrino distribution given by callables `f0(q)` and its logarithmic
derivative `dlnf0(q) = dln f₀/dln q` (non-thermal relics, sterile mixtures, …).
"""
struct TabulatedNu{F,G} <: NeutrinoDistribution
    f0::F
    dlnf0::G
end
@inline nu_f0(d::TabulatedNu, q) = d.f0(q)
@inline nu_dlnf0(d::TabulatedNu, q) = d.dlnf0(q)

"""
    WarmRelic(dist)

Marks a massive species as (warm) dark matter rather than a neutrino. The momentum
distribution is `dist`, so its background and hierarchy are those of any other massive
species; the mark only tells the matter power spectrum to count it with the cold matter
and the halo models not to count it in the neutrino fraction f_ν.
"""
struct WarmRelic{D<:NeutrinoDistribution} <: NeutrinoDistribution
    dist::D
end
_is_warm(m) = m.dist isa WarmRelic
@inline nu_f0(d::WarmRelic, q) = nu_f0(d.dist, q)
@inline nu_dlnf0(d::WarmRelic, q) = nu_dlnf0(d.dist, q)

"""
    nu_ρ_integral(y, dist = FermiDirac())

The dimensionless energy integral

    F(y) = ∫₀^∞ dx  x² √(x² + y²) f₀(x),     y = m c² / kT_ν(a),

which controls how a massive neutrino's density evolves. For Fermi–Dirac with
ξ = 0, F(0) = 7π⁴/120 ≈ 5.6822 (relativistic, ρ ∝ a⁻⁴) and
F(y→∞) → y·(3/2)ζ(3) (ρ → m·n, ρ ∝ a⁻³). Neutrinos are the one
component that crosses between the two,
so no ρ ∝ a⁻ⁿ power law describes them. A generic `dist` (degenerate or tabulated)
just replaces f₀.
"""
nu_ρ_integral(y, dist::NeutrinoDistribution=FermiDirac()) = _energy_integral((x², y²) -> sqrt(x² + y²), y, dist)

"Same integral with √(x²+y²) → x²/√(x²+y²): gives the pressure."
nu_P_integral(y, dist::NeutrinoDistribution=FermiDirac()) = _energy_integral((x², y²) -> x² / sqrt(x² + y²), y, dist) / 3

"∫₀^∞ dx x² g(x², y²) f₀(x)"
function _energy_integral(g::G, y, dist) where {G}
    f(u) = (x = u / (1 - u); x^2 * g(x^2, y^2) * nu_f0(dist, x) / (1 - u)^2)
    quadgk(f, 0.0, 1.0; rtol=1e-12)[1]
end
_energy_integral(g::G, y, d::WarmRelic) where {G} = _energy_integral(g, y, d.dist)

# For a Fermi-Dirac spectrum the sum over equal steps h of ln x converges as h^(-9/2) exp(-2πδ/h), where δ is the distance
# of the nearest singularity from the real axis: π/2 for √(x²+y²) at any y, atan(π/|ξ|) for f₀. Here the error is 1e-15.
_fermi_nodes(d::FermiDirac, h) = (x = exp.(-12.5:h:log(45 + 2abs(_value(d.ξ)))); (x .^ 2, h .* x .^ 3 .* nu_f0.(Ref(d), x)))
const _FERMI_NODES = _fermi_nodes(FermiDirac(), 0.2)
function _energy_integral(g::G, y, d::FermiDirac) where {G}
    ξ, y² = _value(d.ξ), y^2
    X², W = d.ξ isa Float64 && iszero(ξ) ? _FERMI_NODES : _fermi_nodes(d, 0.4 / π * atan(π, abs(ξ)))
    s = zero(eltype(W)) * zero(g(one(y²), y²))
    @inbounds @simd for i in eachindex(X², W)
        s += W[i] * g(X²[i], y²)
    end
    s
end

const F_massless = 7 * π^4 / 120   # nu_ρ_integral(0, FermiDirac(0)), exactly

# thin backward-compatible wrappers (standard Fermi–Dirac)
fermi_dirac_ρ(y) = nu_ρ_integral(y, FermiDirac())
fermi_dirac_P(y) = nu_P_integral(y, FermiDirac())

"""
    degenerate_Neff_factor(ξ)

Radiation-density enhancement of a degenerate neutrino relative to ξ = 0,
ρ_ν(ξ)/ρ_ν(0) = 1 + (30/7)(ξ/π)² + (15/7)(ξ/π)⁴ (exact for Fermi–Dirac). A
single non-zero ξ therefore adds ΔN_eff = (this − 1) per affected species.
"""
degenerate_Neff_factor(ξ) = 1 + (30 / 7) * (ξ / π)^2 + (15 / 7) * (ξ / π)^4

"""
    MassiveNeutrinos(Ω_rel, y1)

One massive neutrino species. `Ω_rel` is the density parameter it *would* have
if it stayed massless, and `y1 = m c²/(k T_ν,0)` is its mass in units of the
neutrino temperature today.

Density and pressure follow from the phase-space integral:

    ρ(a)/ρ_c0 = Ω_rel · F(y1·a) / F(0) / a⁴

The species behaves as radiation while y1·a ≪ 1 and as matter once y1·a ≫ 1,
with the transition handled exactly rather than by interpolating between two
power laws.
"""
struct MassiveNeutrinos{T<:Real,D<:NeutrinoDistribution} <: Species
    Ω_rel::T   # density it would have if massless (with the ξ enhancement folded in)
    y1::T      # m c² / (k T_ν,0)
    dist::D    # momentum distribution f₀(q)
    F_norm::T  # nu_ρ_integral(0, dist) -- the massless normalisation for this f₀
end
function MassiveNeutrinos(Ω_rel::Real, y1::Real, dist::NeutrinoDistribution=FermiDirac())
    Ωr, y = promote(float(Ω_rel), float(y1))
    Fn = (dist isa FermiDirac && iszero(dist.ξ)) ? F_massless : nu_ρ_integral(0.0, dist)
    MassiveNeutrinos(Ωr, y, dist, oftype(Ωr, Fn))
end

ρ_over_ρc0(s::MassiveNeutrinos, a) = s.Ω_rel * nu_ρ_integral(s.y1 * a, s.dist) / s.F_norm / a^4
P_over_ρc0(s::MassiveNeutrinos, a) = s.Ω_rel * nu_P_integral(s.y1 * a, s.dist) / s.F_norm / a^4
w(s::MassiveNeutrinos, a) = P_over_ρc0(s, a) / ρ_over_ρc0(s, a)

"""
    massive_neutrino(m_eV, Tcmb, h; N_eff_share = 1.0, ξ = 0, dist = nothing)

Build a massive neutrino species of mass `m_eV`.

`N_eff_share` is how much of N_eff this species carries (1.0 for one of three
standard neutrinos). It rescales the effective temperature by
`N_eff_share^(1/4)`, folding the non-instantaneous decoupling correction
(N_eff = 3.044, not 3) into a per-species temperature.

`ξ` is a degeneracy parameter (μ/T, a lepton asymmetry): it uses a
[`FermiDirac`](@ref)`(ξ)` distribution and enhances the relativistic density by
[`degenerate_Neff_factor`](@ref)`(ξ)`. Pass a custom [`TabulatedNu`](@ref) as
`dist` for a fully arbitrary phase space (then `ξ` is ignored).
"""
function massive_neutrino(m_eV, Tcmb, h; N_eff_share=1.0, ξ=0.0, dist=nothing)
    Ωγ = Constants.Ω_γ(Tcmb, h)
    d = dist === nothing ? FermiDirac(ξ) : dist
    # ρ_rel enhanced by the distribution relative to the standard Fermi–Dirac gas.
    enh = (d isa FermiDirac) ? degenerate_Neff_factor(d.ξ) :
          nu_ρ_integral(0.0, d) / F_massless
    Ω_rel = N_eff_share * (7 / 8) * Constants.T_ν_over_T_γ^4 * Ωγ * enh
    # Neutrino temperature today in eV, including the N_eff rescaling.
    T_ν0_eV = Constants.T_ν_over_T_γ * Tcmb * Constants.K_to_eV * N_eff_share^(1 / 4)
    MassiveNeutrinos(Ω_rel, m_eV / T_ν0_eV, d)
end

"""
    warm_dark_matter(m_keV, Ω_wdm, Tcmb, h; T_ratio = nothing, dist = FermiDirac())

Warm dark matter: a species with a momentum distribution, cold enough today to be the
dark matter (or part of it) and warm enough that its free streaming erases small-scale
structure. It has the phase-space physics of a massive neutrino, the full
momentum-resolved Boltzmann hierarchy, with momenta in units of its own temperature T_w.

By default it is a thermal relic: a fermion with two degrees of freedom that froze out
relativistic, whose temperature β = T_w/T_ν follows from its abundance,

    Ω_wdm h² ≈ β³ · m / (93.14 eV).

With `T_ratio` the temperature T_w/T_ν is given, and the abundance fixes the number of
particles instead. `T_ratio = 1` is a sterile neutrino produced by oscillations without
resonance (Dodelson–Widrow), which at equal mass is much warmer than the thermal relic.
`dist` is the momentum distribution, for example a [`TabulatedNu`](@ref) for resonant
production; without `T_ratio` its normalisation counts, with `T_ratio` only its shape.
"""
function warm_dark_matter(m_keV, Ω_wdm, Tcmb, h; T_ratio=nothing, dist::NeutrinoDistribution=FermiDirac(0.0))
    m_eV = 1e3 * float(m_keV)
    T_ν0_eV = Constants.T_ν_over_T_γ * Tcmb * Constants.K_to_eV
    if T_ratio !== nothing
        T_ratio > 0 || throw(ArgumentError("the temperature ratio T_w/T_ν must be positive"))
        s = MassiveNeutrinos(one(Ω_wdm * h), m_eV / (T_ratio * T_ν0_eV), WarmRelic(dist))
        return MassiveNeutrinos(Ω_wdm / ρ_over_ρc0(s, 1.0), s.y1, s.dist)
    end
    # Today the relic is non-relativistic, ρ = m·n with n ∝ (βT_ν)³ ∫q²f₀dq. The integral is
    # 3ζ(3)/2 for Fermi–Dirac. The constants are the code's own; the 93.14 eV of the literature
    # assumes instantaneous decoupling and is about 1 % off.
    Ω_ν1 = (7 / 8) * Constants.T_ν_over_T_γ^4 * Constants.Ω_γ(Tcmb, h) / F_massless
    n = dist isa FermiDirac && iszero(dist.ξ) ? 1.5 * Constants.ζ3 : nu_ρ_integral(1e7, dist) / 1e7
    β = cbrt(Ω_wdm / (Ω_ν1 * n * m_eV / T_ν0_eV))
    β < 1 || error("warm_dark_matter: T_w/T_ν = $(round(_value(β), digits=3)) ≥ 1: a thermal relic of " *
                   "this mass and abundance would be hotter than the neutrinos; lower Ω_wdm, raise m, " *
                   "or give the temperature with T_wdm.")
    MassiveNeutrinos(β^4 * Ω_ν1 * nu_ρ_integral(0.0, dist), m_eV / (β * T_ν0_eV), WarmRelic(dist))
end

# --- Decaying dark matter ----------------------------------------------------

"""
    LightAxion

A scalar field of mass `m` (eV) in the potential m²φ²/2, as `cosmology(Ω_axion = ..., m_axion = ...)` builds it. The field stands still while H > m. Later it swings, and its density
falls as a⁻³ like that of cold matter, but it does not gather on scales below its Jeans length. The Klein-Gordon equation is solved until m = 100 H, for the background and
for the perturbations; from there on both are averaged over the swings.
"""
struct LightAxion{T<:Real,I1,I2} <: Species
    m::T            # eV
    Ω::T            # today
    B::T            # (ρ/ρ_c0)/(f² + p²), with f = φ/φ_start and p = φ̇/(m φ_start)
    x_fluid::Float64    # ln a at m = 100 H; Inf if this has not happened yet
    shift::T        # zero; carries the derivative of that moment
    f::I1           # ln a -> f
    p::I2
end
_is_field(s::LightAxion, a) = log(_value(a)) < s.x_fluid
_field(s::LightAxion, a) = (x = log(a); (s.f(x), s.p(x)))
function ρ_over_ρc0(s::LightAxion, a)
    _is_field(s, a) || return s.Ω / a^3
    f, p = _field(s, a)
    s.B * (f^2 + p^2)
end
function w(s::LightAxion, a)
    _is_field(s, a) || return zero(s.Ω)
    f, p = _field(s, a)
    (p^2 - f^2) / (p^2 + f^2)
end
_is_matter(s::LightAxion) = s.x_fluid < 0

"""
    DecayingCDM(Γ, lnρ) / DecayRadiation(lnρ)

Cold dark matter decaying into a relativistic dark radiation with rate Γ (in
1/Mpc, per proper time). Unlike every other species these have no closed-form
density: ρ_dcdm ∝ a⁻³ e^{−Γt} needs t(a), which depends on the full expansion
history — including the decay products themselves. `cosmology()` therefore
solves the coupled system

    d ln ρ_dcdm/dx = −3 − aΓ/ℋ
    d ln ρ_dr/dx   = −4 + (aΓ/ℋ) ρ_dcdm/ρ_dr,      x = ln a, ℋ = aH,

self-consistently (fixed-point in the dark-energy closure) and stores the two
histories as interpolants carried by this species pair.
"""
struct DecayingCDM{T<:Real,I} <: Species
    Γ::T            # decay rate, 1/Mpc
    lnρ::I                # x = ln a  ↦  ln(ρ/ρ_c0)
end
struct DecayRadiation{I} <: Species
    lnρ::I
end
ρ_over_ρc0(s::DecayingCDM, a) = exp(s.lnρ(log(a)))
ρ_over_ρc0(s::DecayRadiation, a) = exp(s.lnρ(log(a)))
w(::DecayingCDM, a) = 0
w(::DecayRadiation, a) = 1 // 3

# --- Curvature --------------------------------------------------------------

"""
    Curvature(Ω_k)

Not a fluid, but it enters E(a)² the same way, with ρ_eff ∝ a⁻². Sign
convention: Ω_k > 0 is an open (negatively curved) universe.
"""
struct Curvature{T<:Real} <: Species
    Ω::T
end
ρ_over_ρc0(s::Curvature, a) = s.Ω / a^2
w(::Curvature, a) = -1 // 3

# --- Dark energy ------------------------------------------------------------

abstract type AbstractDarkEnergy <: Species end

"""
    CosmologicalConstant(Ω_Λ)

w = -1 exactly, ρ constant.
"""
struct CosmologicalConstant{T<:Real} <: AbstractDarkEnergy
    Ω::T
end
ρ_over_ρc0(s::CosmologicalConstant, a) = s.Ω
w(::CosmologicalConstant, a) = -1

"""
    W0WaDarkEnergy(Ω_de, w0, wa)

CPL / Chevallier-Polarski-Linder parameterisation, w(a) = w0 + wa(1 - a).
Integrating the continuity equation gives

    ρ(a)/ρ₀ = a^(-3(1 + w0 + wa)) · exp(-3 wa (1 - a))
"""
struct W0WaDarkEnergy{T<:Real} <: AbstractDarkEnergy
    Ω::T
    w0::T
    wa::T
end
function W0WaDarkEnergy(Ω::Real, w0::Real, wa::Real)
    W0WaDarkEnergy(promote(float(Ω), float(w0), float(wa))...)
end

function ρ_over_ρc0(s::W0WaDarkEnergy, a)
    s.Ω * a^(-3 * (1 + s.w0 + s.wa)) * exp(-3 * s.wa * (1 - a))
end
w(s::W0WaDarkEnergy, a) = s.w0 + s.wa * (1 - a)

"""
    GeneralDarkEnergy(Ω_de, w_func)

Dark energy with an arbitrary equation of state `w_func(a)`. The density comes
from integrating the continuity equation numerically,

    ρ(a)/ρ₀ = exp( 3 ∫_a^1 [1 + w(a')] da'/a' )

which is slower than the closed forms above but imposes no restriction on the
shape of w(a) -- early dark energy, quintessence tracker fields, oscillating
models all just work.
"""
struct GeneralDarkEnergy{T<:Real,F} <: AbstractDarkEnergy
    Ω::T
    w_func::F
end

function ρ_over_ρc0(s::GeneralDarkEnergy, a)
    integrand(x) = (1 + s.w_func(x)) / x
    s.Ω * exp(3 * _integral(integrand, a, one(a); rtol=1e-10))
end
w(s::GeneralDarkEnergy, a) = s.w_func(a)

"""
    QuintessenceDE(Ω, lnρ, w_itp, field)

Dark energy from a canonical scalar field rolling in a potential V(φ). The
background Klein–Gordon equation is solved in `cosmology()` (with the potential
amplitude shot to close the budget) and the resulting ρ(a), w(a) histories are
carried here as interpolants in x = ln a. `field` holds φ(x) in reduced Planck units, its speed
φ̇/H₀ and dV/dφ in units of ρ_c0, for the second order.

Perturbations come for free and **exactly**: a canonical scalar field is
precisely a fluid with rest-frame sound speed ĉ_s² = 1 (e.g. arXiv:1004.5509
§2), so the validated `fld` machinery in `perturbations.jl` — which picks up
any non-Λ `AbstractDarkEnergy` with cs2_de = 1 by default — evolves the exact
quintessence perturbations with no Klein–Gordon perturbation block needed.
"""
struct QuintessenceDE{T<:Real,I1,I2,F} <: AbstractDarkEnergy
    Ω::T            # realised Ω today
    lnρ::I1               # x = ln a ↦ ln(ρ/ρ_c0)
    w_itp::I2             # x = ln a ↦ w(a)
    field::F
end
ρ_over_ρc0(s::QuintessenceDE, a) = exp(s.lnρ(log(a)))
w(s::QuintessenceDE, a) = s.w_itp(log(a))
