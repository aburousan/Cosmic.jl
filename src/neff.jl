"""
N_eff from first principles: finite-temperature QED and neutrino decoupling.

N_eff = 3.044 is the last hardcoded number in the code, and it is not a free parameter --
it is a *prediction*, and one that took the field twenty years to nail down (Mangano 2005:
3.046; Bennett et al. 2021: 3.0440). It is bigger than 3 for two reasons, and both are
computable:

  * **Neutrinos do not decouple instantaneously.** When e± annihilate, most of their
    entropy goes to the photons -- but the neutrinos have not *quite* finished decoupling,
    so a little of it leaks into them instead. The neutrinos come out slightly hotter than
    (4/11)^{1/3} T_γ, and since N_eff is *defined* against that ratio, the excess shows up
    as N_eff > 3.

  * **The QED plasma is not an ideal gas.** Photons and electrons interact, so the pressure
    of the e±γ plasma is not the free-field one. That changes how much entropy the
    annihilation has to dump, and therefore the final temperature ratio.

Both are calculated: the plasma here, and the decoupling, momentum by momentum with flavour
oscillations, in neutrino_decoupling.jl.

# The QED plasma pressure

This part is closed-form, and is thermal field theory in the strict sense. With x = m_e/T,

    δP = δP_a + δP_b  [O(e²)]  +  δP_e3  [O(e³)]

    δP_a(T)  = (α/π) T⁴ [ -(2/3) I₀₁(x) - (2/π²) I₀₁(x)² ]
    δP_e3(T) = α^{3/2} (4/3) √(2π) T⁴ [ (I₀₁(x) + I₂₋₁(x)) / π² ]^{3/2}
    δP_b(T)  = (α/π³) T⁴ ∫∫ dp₁dp₂  x² p₁p₂/(e₁e₂) · ln|(p₁+p₂)/(p₁-p₂)| / [(e^{e₁}+1)(e^{e₂}+1)]

with e_i = √(p_i² + x²) and the two Fermi integrals

    I₀₁(x)  = ∫₀^∞ dp  p² / [ √(p²+x²) (e^{√(p²+x²)} + 1) ]
    I₂₋₁(x) = ∫₀^∞ dp  √(p²+x²) / (e^{√(p²+x²)} + 1)

δP_a is the one-loop Frenkel-Galitskii-Migdal term and is *negative* -- the interaction
lowers the pressure below the ideal gas. δP_e3 is the ring/plasmon resummation
(Blaizot-Zinn-Justin): it is O(e³) because the soft-photon loop needs Debye
resummation, and a naive perturbative expansion in α misses it entirely. It is positive and
about ten times smaller. δP_b is the logarithmic part of the same O(e²) diagram as δP_a. It is left out
in most codes because it is a hundred times smaller; it lowers N_eff by 4e-5.

The energy density follows from the pressure by the standard thermodynamic identity, with
no extra input:

    δρ = T ∂(δP)/∂T - δP
"""

using QuadGK: quadgk, gauss

# --- the two Fermi integrals ------------------------------------------------

"I₀₁(x) = ∫₀^∞ dp p²/[√(p²+x²)(e^{√(p²+x²)}+1)]"
function _I01(x)
    quadgk(p -> begin
            e = sqrt(p^2 + x^2)
            e > 300 ? 0.0 : p^2 / (e * (exp(e) + 1))
        end, 0.0, 60 + 5x; rtol=1e-11)[1]
end

"I₂₋₁(x) = ∫₀^∞ dp √(p²+x²)/(e^{√(p²+x²)}+1)"
function _I2m1(x)
    quadgk(p -> begin
            e = sqrt(p^2 + x^2)
            e > 300 ? 0.0 : e / (exp(e) + 1)
        end, 0.0, 60 + 5x; rtol=1e-11)[1]
end

# --- the pressure corrections -----------------------------------------------

"O(e²) one-loop interaction pressure (Frenkel, Galitskii & Migdal). Negative."
function δP_e2(T)
    x = _ME_MEV / T
    I = _I01(x)
    (_ALPHA_FS / π) * T^4 * (-(2 / 3) * I - (2 / π^2) * I^2)
end

"""
O(e³) ring / plasmon pressure (Blaizot & Zinn-Justin).

The soft-photon loop is infrared-divergent order by order and has to be
Debye-resummed, which promotes it to half-integer order in α. A straight perturbative
expansion in α never produces this term.
"""
function δP_e3(T)
    x = _ME_MEV / T
    m_D2 = (_I01(x) + _I2m1(x)) / π^2      # Debye mass² in units of T², up to 2α
    _ALPHA_FS^1.5 * (4 / 3) * sqrt(2π) * T^4 * m_D2^1.5
end

"Logarithmic part of the O(e²) pressure, about 1% of `δP_e2`."
function δP_e2_log(T; n=96)
    # The integrand is symmetric, so integrate p₂ = p₁t over t < 1 and double. Then
    # t = 1 - v⁴ turns the logarithm at p₁ = p₂ into v³·ln v, and fixed Gauss rules
    # converge. Do not write this as quadgk inside quadgk: inferring the nested closure
    # types takes the compiler many minutes.
    x = _ME_MEV / T
    g(p) = (e = sqrt(p^2 + x^2); e > 300 ? 0.0 : p / (e * (exp(e) + 1)))
    nodes, weights = _gauss_rule(n)
    # The occupation numbers fall as exp(-(√(p²+x²) - x)): p ~ √(80x + 1600) is e⁻⁴⁰.
    hi = sqrt(80x + 1600)
    acc = 0.0
    @inbounds for i in eachindex(nodes)
        p1 = hi * (nodes[i] + 1) / 2
        inner = 0.0
        for j in eachindex(nodes)
            v = (nodes[j] + 1) / 2
            t = 1 - v^4
            inner += weights[j] / 2 * 4v^3 * g(p1 * t) * log((1 + t) / v^4)
        end
        acc += weights[i] * hi / 2 * g(p1) * p1 * inner
    end
    2 * (_ALPHA_FS / π^3) * x^2 * T^4 * acc
end

"""
    qed_pressure(T; order = 3)

Total QED interaction pressure of the e±γ plasma, in MeV⁴, for T in MeV.
`order = 2` or `3` selects how far the expansion in e is carried.
"""
function qed_pressure(T; order=3)
    p = δP_e2(T) + δP_e2_log(T)
    order >= 3 ? p + δP_e3(T) : p
end

"""
    qed_energy_density(T; order = 3)

δρ = T ∂(δP)/∂T - δP, the thermodynamic identity. Nothing new goes in here: given the
pressure, the energy density is fixed.
"""
function qed_energy_density(T; order=3, h=1e-5)
    dP = (qed_pressure(T * (1 + h); order) - qed_pressure(T * (1 - h); order)) / (2 * h * T)
    T * dP - qed_pressure(T; order)
end

"Plasma energy density and pressure: photons + e± + the QED interaction terms."
_ρ_plasma(T; order=3) = (π^2 / 15) * T^4 + _ρ_epm(T) + qed_energy_density(T; order)
_P_plasma(T; order=3) = (π^2 / 45) * T^4 + _P_epm(T) + qed_pressure(T; order)

# --- new particles that heat the plasma ----------------------------------------------------------
#
# Anything that gives its energy to the photons and electrons after the neutrinos have decoupled lowers N_eff.

"""
    ThermalRelic(m, g; boson = true)

A particle of mass `m` (MeV) with `g` internal states that stays in equilibrium with photons and electrons while it
becomes non-relativistic, and gives them its entropy. For [`neutrino_decoupling`](@ref)`(relics = (…,))`. A complex scalar
has g = 2, a massive vector g = 3, a Dirac fermion g = 4. Its final abundance is neglected, and it does not
couple to neutrinos.
"""
struct ThermalRelic
    m::Float64
    g::Float64
    boson::Bool
    function ThermalRelic(m, g; boson=true)
        _check_range("m", m, 0, Inf; open=true)
        _check_range("g", g, 0, Inf; open=true)
        new(m, g, boson)
    end
end

"""
    DecayingRelic(mY, τ)

A non-relativistic particle X that decays to e⁺e⁻ or photons with lifetime `τ` (s), far from equilibrium.
`mY` = m n_X/s (MeV) is its mass times its number per entropy long before the decay. For
[`neutrino_decoupling`](@ref)`(relics = (…,))`. The products thermalise at once, and decays to muons, mesons or neutrinos are
not included: the mass should be between about 30 and 210 MeV, or the other channels negligible.
"""
struct DecayingRelic
    mY::Float64
    τ::Float64
    function DecayingRelic(mY, τ)
        _check_range("mY", mY, 0, Inf)
        _check_range("τ", τ, 0, Inf; open=true)
        new(mY, τ)
    end
end

"(ρ, P)/T⁴ of a relic in equilibrium with the photons at temperature `T` (MeV)."
function _relic_gas(r::ThermalRelic, T)
    m, s = r.m / T, r.boson ? -1 : 1
    m > 600 && return (0.0, 0.0)
    occupation(E) = exp(-E) / (1 + s * exp(-E))
    ρ = quadgk(u -> (E = sqrt(u^2 + m^2); u^2 * E * occupation(E)), 0.0, 60 + 10m; rtol=1e-10)[1]
    P = quadgk(u -> (E = sqrt(u^2 + m^2); u^4 / 3E * occupation(E)), 0.0, 60 + 10m; rtol=1e-10)[1]
    (ρ, P) .* (r.g / 2π^2)
end

# --- the decoupling history ----------------------------------------------------------------------
#
# Nucleosynthesis, g_*(T) and the weak rates need a(T_γ) and T_ν(T_γ) through e± annihilation.

const _LogTable = typeof(_smooth_table(range(0.0, 1.0; length=6), zeros(6)))
const _TCMB_REF = 2.7255      # K

"""
    DecouplingHistory(x, Tγ, Tν, ρX = nothing)

ln x (x = mₑa) and the logarithms of the neutrino temperatures as splines in ln T_γ. `Tν[j, α]` is the
temperature of the Fermi-Dirac spectrum with the energy density of flavour α at `x[j]`. Outside the nodes
all temperatures fall as 1/a. `ρX[j]` is the energy density (MeV⁴) of new particles, kept as a spline of ρX/T⁴.
"""
struct DecouplingHistory
    lnx::_LogTable
    lnTν::Vector{_LogTable}
    ends::NTuple{2,Float64}
    relics::Union{Nothing,_LogTable}
end
function DecouplingHistory(x::AbstractVector, Tγ::AbstractVector, Tν::AbstractMatrix, ρX=nothing)
    all(<(0), diff(Tγ)) || throw(ArgumentError("the photon temperature must decrease with time"))
    lnT, n = log.(reverse(Tγ)), min(6, length(x))
    grid = range(first(lnT), last(lnT); length=max(1000, 3length(x)))
    function table(v, f=log)
        y = f.(reverse(v))
        _smooth_table(grid, map(grid) do t
            idx, w = _lagrange(lnT, t, Val(n))
            sum(w[m] * y[idx[m]] for m in 1:n)
        end)
    end
    DecouplingHistory(table(x), [table(Tν[:, α]) for α in axes(Tν, 2)], (first(grid), last(grid)),
        ρX === nothing ? nothing : table(ρX ./ Tγ .^ 4, identity))
end

@inline _solved_part(h::DecouplingHistory, lnT) = lnT < h.ends[1] ? oftype(lnT, h.ends[1]) :
                                                  lnT > h.ends[2] ? oftype(lnT, h.ends[2]) : lnT
"ln(mₑa) with a normalized to a T = 1 for massless electrons."
_lnx(h::DecouplingHistory, lnT) = (l = _solved_part(h, lnT); h.lnx(l) + l - lnT)
_nu_temperatures(h::DecouplingHistory, lnT) =
    (l = _solved_part(h, lnT); map(t -> exp(t(l) + lnT - l), h.lnTν))

"Energy density (MeV⁴) of the new particles of a history. None is left after its last node."
function _ρ_relics(h::DecouplingHistory, Tγ)
    lnT = log(Tγ)
    (h.relics === nothing || lnT < h.ends[1]) && return zero(Tγ)
    lnT > h.ends[2] && throw(ArgumentError("the history of the new particles starts at T = $(exp(h.ends[2])) MeV, below $Tγ MeV"))
    h.relics(lnT) * Tγ^4
end

"""
    nu_temperatures(T_γ)

(T_νe, T_νμ, T_ντ) in MeV at photon temperature `T_γ` (MeV), from the solved decoupling history: the
temperatures of the thermal spectra with the same energy densities.
"""
nu_temperatures(T_γ) = (T = _nu_temperatures(_STANDARD_QKE.decoupling, log(T_γ)); (T[1], T[2], T[3]))

"Energy density of neutrinos and antineutrinos (MeV⁴) with temperatures `Tν`."
_ρ_nu(Tν) = 7 / 8 * π^2 / 15 * sum(T -> T^4, Tν)

"""
    scale_factor_at(T_γ)

Scale factor (a = 1 today) at photon temperature `T_γ` (MeV), from the decoupling solve.
Normalised by a·T_γ = const *after* e± annihilation, which is the only epoch in which
that statement is exactly true. `Tcmb` is the photon temperature today, which fixes that
constant; the baryon density at a given T_γ goes as Tcmb⁻³.
"""
scale_factor_at(T_γ; Tcmb=_TCMB_REF) = _scale_factor_at(_STANDARD_QKE.decoupling, T_γ, Tcmb)
_scale_factor_at(h::DecouplingHistory, T_γ, Tcmb) =
    exp(_lnx(h, log(T_γ)) - _lnx(h, log(Tcmb * Constants.K_to_eV * 1e-6)))

"""
    neff(; kwargs...)

N_eff of the Standard Model, from [`neutrino_decoupling`](@ref) with the same keywords. It takes about a
minute on many cores; [`N_eff_sm`](@ref) is the stored result for the default parameters.
"""
neff(; kwargs...) = qke_neff(neutrino_decoupling(; kwargs...))

"""
    N_eff_sm()

The Standard-Model prediction for N_eff calculated by [`neff`](@ref).

    cosmology(N_eff = :derived)

uses this instead of the literature value.
"""
N_eff_sm() = qke_neff(_STANDARD_QKE)
