# Thermal relic abundance of dark matter that annihilates into the plasma, with the Standard
# Model g_*(T): the Boltzmann equation dn/dt + 3Hn = −⟨σv⟩(n² − n_eq²), integrated as it is.

using SpecialFunctions: besselkx

const _ħc_MeVcm = 197.3269804e-13

"Expansion rate (1/Mpc) at the temperature `T` (MeV): the plasma when it is hot, and all species of `c` below 10 keV."
_H_plasma(c, T) = (a = _a_of_T(c, T); T < 1e-2 ? H_Mpc(c, a) : _aH_radiation(c, T) / a)

"""
    relic_density(c; m, σv, g = 2) -> Ω_χ h²

Density today of a particle of mass `m` (MeV), its own antiparticle with `g` spin states, that
was in equilibrium with the plasma and annihilates with thermally averaged `σv` (cm³/s), a
number or a function of T in MeV. With Y = n/s and x = m/T,

    dY/dx = −s⟨σv⟩/(Hx) (1 + ⅓ dln g_s/dln T)(Y² − Y_eq²).

For a particle that differs from its antiparticle, with equal densities of the two, this is the density of each of
them, with `g` its own spin states.
"""
function relic_density(c::Cosmology; m, σv, g=2)
    σv isa Number && _check_range("σv", σv, 0, Inf; open=true, hint="in cm³/s")
    rate = σv isa Number ? (T -> float(σv)) : σv
    T_end = max(m / 1e5, 1e-2)
    m / 5 < exp(last(_GSTAR.lnT)) && T_end < m / 100 ||
        throw(ArgumentError("m must lie between 1 MeV and the end of the g_* table"))
    s(T) = 2π^2 / 45 * g_star_s(T) * T^3                                    # MeV³
    Y_eq(x) = 45 / (4π^4) * g / g_star_s(m / x) * x^2 * besselkx(2, x) * exp(-x)
    slope(T) = Interpolations.gradient(_GSTAR.s, log(T))[1]
    # s⟨σv⟩/H; below 10 keV the expansion is that of the cosmology, with matter and dark energy
    H(T) = _H_plasma(c, T)
    Γ_H(T) = s(T) * rate(T) / (_ħc_MeVcm^2 * Constants.c_SI * 100) /
             (H(T) * _ħc_MeVcm / (Constants.Mpc_SI * 100))
    function rhs(u, _, lnx)
        x = exp(lnx)
        T = m / x
        Y = exp(u[1])
        [-Γ_H(T) * (1 + slope(T) / 3) * (Y - Y_eq(x)^2 / Y)]
    end
    x0 = max(0.1, 1.001m / exp(last(_GSTAR.lnT)))
    sol = _finished(solve(ODEProblem(rhs, [log(Y_eq(x0)) * one(Γ_H(m / x0))], (log(x0), log(m / T_end))),
            Rodas5P(); reltol=1e-9, abstol=1e-10, maxiters=10^6,
            internalnorm=_step_norm(m, Γ_H(m / x0))), "freeze-out")
    # what still annihilates after T_end, without Y_eq
    T0 = _T_γ0_MeV(c)
    late = _integral(lnT -> (T = exp(lnT); Γ_H(T) * (1 + slope(T) / 3)), log(T0), log(1e-2); rtol=1e-8)
    T_end > 1e-2 && (late += _integral(lnT -> (T = exp(lnT); Γ_H(T) * (1 + slope(T) / 3)), log(1e-2), log(T_end); rtol=1e-8))
    Y = 1 / (exp(-sol.u[end][1]) + late)
    s0 = 2π^2 / 45 * _g_s_today * T0^3 / _ħc_MeVcm^3                        # cm⁻³
    ρ_crit = Constants.ρ_crit_SI(1.0) * Constants.c_SI^2 / 1.602176634e-13 * 1e-6       # MeV/cm³, h = 1
    m * Y * s0 / ρ_crit
end

"""
    thermal_cross_section(c; m, g = 2) -> ⟨σv⟩ in cm³/s

The constant annihilation cross section for which a thermal relic of mass `m` (MeV) makes up
all the cold dark matter of `c`.
"""
function thermal_cross_section(c::Cosmology; m, g=2)
    target = Ω_c(c) * c.h^2
    σv = 2.5e-26
    for _ in 1:30                                        # Ω ∝ 1/σv up to logarithms
        r = _value(relic_density(c; m, σv, g) / target)
        σv *= r
        abs(r - 1) < 1e-6 && return _implicit(s -> relic_density(c; m, σv=s, g) / target, σv)
    end
    error("the cross section did not converge")
end

"""
    Injection(m, σv; f_eff = 1, kwargs...)

[`Injection`](@ref) from annihilation of a self-conjugate particle of mass `m` (MeV) with
`σv` in cm³/s.
"""
Injection(m::Real, σv::Real; f_eff=1.0, kwargs...) =
    Injection(; p_ann=σv * 1e-6 / (m * 1.602176634e-13 / Constants.c_SI^2), f_eff, kwargs...)
