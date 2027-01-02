# Axions as dark matter from misalignment: the field starts at rest at some angle and begins to roll when the
# expansion has slowed down to its mass. Equation of motion, lattice QCD mass and plasma as they are; no estimate of
# the temperature at which the oscillation starts.

using SpecialFunctions: besselk
using Interpolations: FritschButlandMonotonicInterpolation

const _ħc_MeVfm = 197.3269804

# -log₁₀ χ and its error, χ in fm⁻⁴, T in MeV: Borsanyi et al. (2016), arXiv:1606.07494, table S7.
# The heading of the table there has a minus sign too many: the entries are log₁₀ χ, as χ(T → 0) shows.
const _CHI_LATTICE = (
    T=[140.0, 170, 200, 240, 290, 350, 420, 500, 600, 720, 860, 1000, 1200, 1500, 1800, 2100, 2500, 3000],
    log10χ=-[1.75, 2.18, 2.72, 3.39, 4.11, 4.74, 5.34, 5.90, 6.49, 7.08, 7.67, 8.17, 8.79, 9.56, 10.20, 10.75, 11.38, 12.05],
    σ=[0.09, 0.05, 0.06, 0.06, 0.06, 0.06, 0.07, 0.08, 0.09, 0.11, 0.13, 0.15, 0.17, 0.20, 0.23, 0.26, 0.28, 0.33])
const _CHI_0 = 75.44^4                      # MeV⁴, chiral perturbation theory to two loops with QED: arXiv:1812.01008
const _DIGA_EXPONENT = 8.16                 # dilute instantons, which the lattice confirms above 1 GeV

# χ(T)/χ(0) = 1 - 3/2 T²/f_π² J₁(m_π²/T²) below the transition, arXiv:1511.02867 eq. (55)
function _chi_chiral(T)
    T < 5 && return one(T)
    x = 134.9768 / T
    J1 = sum(n -> x * besselk(1, n * x) / n, 1:40) / (2π^2)
    1 - 1.5 * (T / 92.21)^2 * J1
end
const _CHI_JOIN = 120.0                     # MeV; up to here the chiral expansion is the more precise one

# ln(χ/χ₀) and its error against ln T: monotone cubic between the nodes
const _CHI = let
    T = [_CHI_JOIN / 1.05, _CHI_JOIN, _CHI_LATTICE.T...]
    y = [log(_chi_chiral(T[1])), log(_chi_chiral(T[2])), (log(10) .* _CHI_LATTICE.log10χ .+ log(_ħc_MeVfm^4 / _CHI_0))...]
    σ = [0.0, 0.0, (log(10) .* _CHI_LATTICE.σ)...]
    (; y=interpolate(log.(T), y, FritschButlandMonotonicInterpolation()), σ=linear_interpolation(log.(T), σ), last=log(T[end]))
end

"""
    topological_susceptibility(T; nσ = 0)

Topological susceptibility of QCD in MeV⁴ at the temperature `T` in MeV: chiral perturbation theory up to 120 MeV, the
lattice result of Borsanyi et al. (2016) from 140 MeV to 3 GeV, and the power of dilute instantons above. It is the mass of the axion,
`m_a(T)² f_a² = χ(T)`. `nσ` moves the lattice values by that many of their standard deviations.
"""
function topological_susceptibility(T; nσ=0)
    T <= _CHI_JOIN && return _CHI_0 * _chi_chiral(T)
    t = min(log(T), _CHI.last)
    _CHI_0 * exp(_CHI.y(t) + nσ * _CHI.σ(t) - _DIGA_EXPONENT * (log(T) - t))
end

"""
    axion_mass(f_a), axion_decay_constant(m_a)

Mass of the QCD axion today (eV) for a decay constant in GeV, and the reverse: `m_a f_a = (75.44 MeV)²`.
"""
axion_mass(f_a) = sqrt(_CHI_0) / (f_a * 1e3) * 1e6
@doc (@doc axion_mass)
axion_decay_constant(m_a) = sqrt(_CHI_0) / (m_a * 1e-6) * 1e-3

# dln a/dln T, and H in MeV
_dlna_dlnT(T) = -(1 + Interpolations.gradient(_GSTAR.s, log(T))[1] / 3)
_H_MeV(c, T) = _H_plasma(c, T) * _ħc_MeVcm / (Constants.Mpc_SI * 100)

"""
    axion_density(c; m_a, θ, f_a = axion_decay_constant(m_a), mass = :qcd, nσ = 0) -> Ω_a h²

Density today of an axion of mass `m_a` (eV) whose field had the angle `θ` after inflation and sits in the potential
`m(T)² f_a² (1 - cos θ)`. Solved is

    θ'' + 3Hθ' + m(T)² sin θ = 0

in the plasma of the Standard Model, until the action of the oscillation, which counts the axions, is conserved.
`mass = :qcd` takes `m(T)` from [`topological_susceptibility`](@ref); `mass = :constant` is an axion-like particle, whose `f_a` (GeV)
has to be given; a function of T in MeV returns m(T)/m_a, which is 1 today. The potential is never expanded, so `θ` may come close to π.

The field is taken to be the same everywhere, which holds if the symmetry broke before or during inflation. If it broke later,
[`axion_density_after_inflation`](@ref) averages over the angle, and the axions from strings and walls, which need a simulation, come on top.
"""
function axion_density(c::Cosmology; m_a, θ, f_a=nothing, mass=:qcd, nσ=0)
    _check_range("m_a", m_a, 0, Inf; open=true, hint="in eV")
    _check_range("θ", θ, -π, π; hint="in radians")
    f_a === nothing && mass !== :qcd && throw(ArgumentError("only the QCD axion has a fixed f_a; give f_a in GeV"))
    f = f_a === nothing ? axion_decay_constant(m_a) : f_a
    _check_range("f_a", f, 0, Inf; open=true, hint="in GeV")
    π - abs(_value(θ)) > 1e-12 || throw(ArgumentError("at θ = π the field stays on top of the potential"))
    shape = mass === :qcd ? (T -> sqrt(topological_susceptibility(T; nσ) / _CHI_0)) :
            mass === :constant ? (T -> 1.0) :
            mass isa Symbol ? throw(ArgumentError("mass is :qcd, :constant or a function of T in MeV, not :$mass")) : mass
    m(T) = m_a * 1e-6 * shape(T)                                            # MeV
    ratio(t) = m(exp(t)) / _H_MeV(c, exp(t))
    at(r) = _root(t -> log(ratio(t) / r), (log(1e-9), log(1e9)))
    abs(_value(shape(1e-9)) - 1) < 1e-3 || throw(ArgumentError("the function for the mass returns m(T)/m_a, and has to be 1 today"))
    _value(ratio(log(1e-9))) > 1e6 || throw(ArgumentError("an axion this light is not dark matter yet at T = 1 meV"))
    t_start = at(1e-3)

    # variables: θ and p = dθ/dt / H
    function rhs(u, _, t)
        T = exp(t)
        N = _dlna_dlnT(T)
        dlnH = ForwardDiff.derivative(s -> log(_H_MeV(c, exp(s))), t)
        [N * u[2], -N * 3u[2] - dlnH * u[2] - N * ratio(t)^2 * sin(u[1])]
    end
    R = typeof(float(ratio(t_start) * θ))
    u, t = [R(θ), R(-ratio(t_start)^2 * sin(θ) / 5)], t_start
    k2 = one(R)
    abstol = 1e-13 * clamp(abs(_value(θ)), 1e-200, 1.0)                      # a small angle only scales the solution
    for r in (300.0, 1e3, 1e4)                                              # a field from close to π swings widely for longer
        sol = _finished(solve(ODEProblem(rhs, u, (t, at(r))), Vern9(); reltol=1e-10, abstol, maxiters=10^7,
                save_everystep=false, internalnorm=_value_norm), "axion field")
        u, t = sol.u[end], sol.t[end]
        k2 = sin(u[1] / 2)^2 + (u[2] / ratio(t))^2 / 4                       # sin² of half the amplitude
        _value(k2) < 0.05 && break
    end
    _value(k2) < 0.05 || error("the axion field still swings widely when the mass is 10⁴ H")
    T, (θ1, p) = exp(t), u
    H, mT = _H_MeV(c, T), m(T)
    action = 2mT * k2 * evalpoly(k2, (1, 1 / 8, 3 / 64, 25 / 1024))          # ∮θ̇dθ/2π of the pendulum
    # the slow change of a³ and m moves the action by this much within one swing
    dlnm = ForwardDiff.derivative(s -> log(m(exp(s))), t) / _dlna_dlnT(T)
    action += (3 + dlnm) / 2 * H * θ1 * p * H / mT
    n_over_s = (f * 1e3)^2 * action / (2π^2 / 45 * g_star_s(T) * T^3)
    m_a * 1e-6 * n_over_s * _entropy_today(c) / _ρ_crit_h2
end

const _ρ_crit_h2 = Constants.ρ_crit_SI(1.0) * Constants.c_SI^2 / 1.602176634e-13 * 1e-6       # MeV/cm³, h = 1
_entropy_today(c) = 2π^2 / 45 * _g_s_today * _T_γ0_MeV(c)^3 / _ħc_MeVcm^3                       # cm⁻³

"""
    axion_density_after_inflation(c; m_a, kwargs...) -> Ω_a h²

[`axion_density`](@ref) averaged over all angles, for a symmetry that broke after inflation. Axions from strings and domain walls are not
included, so this is a lower limit.
"""
function axion_density_after_inflation(c::Cosmology; m_a, kwargs...)
    # the density diverges like a logarithm at θ = π: nodes in y with π - θ = π(1 - y)⁴
    y, w = gauss(24, 0.0, 1.0)
    sum(w .* 4 .* (1 .- y) .^ 3 .* [axion_density(c; m_a, θ=π * (1 - (1 - v)^4), kwargs...) for v in y])
end

"""
    axion_isocurvature(c; m_a, θ, H_inf, kwargs...) -> A

Power ``A`` of the fluctuations of the dark matter against the light that an axion present during inflation brings, with the expansion rate `H_inf` (GeV) at that
time. A light field fluctuates by ``H_{\\rm inf}/2\\pi``, the angle by ``δθ = H_{\\rm inf}/2\\pi f_a``, and the density by ``\\partial\\ln Ω_a/\\partial θ\\;δθ``, where the derivative is
that of [`axion_density`](@ref) itself. The rest of the cold dark matter does not take part:

```math
A = \\left(\\frac{Ω_a}{Ω_c}\\,\\frac{\\partial\\ln Ω_a}{\\partial θ}\\,\\frac{H_{\\rm inf}}{2\\pi f_a}\\right)^2
```

These fluctuations know nothing of those of the inflaton, and their spectrum is almost flat:

```julia
A = axion_isocurvature(c; m_a=1e-6, θ=0.3, H_inf=1e8)
cmb_spectra(c, r, PrimordialMatrix([:adiabatic, :cdi]; amp=[c.A_s 0; 0 A], tilt=[c.n_s 1; 1 1]))
```
"""
function axion_isocurvature(c::Cosmology; m_a, θ, H_inf, f_a=nothing, kwargs...)
    _check_range("m_a", m_a, 0, Inf; open=true, hint="in eV")
    _check_range("H_inf", H_inf, 0, Inf; hint="in GeV")
    f = f_a === nothing ? axion_decay_constant(m_a) : f_a
    H_inf < 2π * f || throw(ArgumentError("with H_inf above 2π f_a the symmetry is restored during inflation, and the angle is not the same everywhere"))
    Ω_a = axion_density(c; m_a, θ, f_a, kwargs...)
    _value(Ω_a) <= _value(Ω_c(c) * c.h^2) || throw(ArgumentError("these axions have Ω_a h² = $(_value(Ω_a)), more than all the dark matter of the cosmology"))
    min(abs(θ), π - abs(θ)) > H_inf / f || throw(ArgumentError("the fluctuations H_inf/2πf_a are not small against the angle, or its distance from π"))
    slope = ForwardDiff.derivative(t -> axion_density(c; m_a, θ=t, f_a, kwargs...), θ)
    (slope / (Ω_c(c) * c.h^2) * H_inf / (2π * f))^2
end
