# Thermal relic abundance of dark matter that annihilates into the plasma, with the Standard
# Model g_*(T): the Boltzmann equation dn/dt + 3Hn = −⟨σv⟩(n² − n_eq²), integrated as it is.

using SpecialFunctions: besselkx

const _ħc_MeVcm = 197.3269804e-13

"""
    relic_density(c; m, σv, g = 2) -> Ω_χ h²

Density today of a particle of mass `m` (MeV), its own antiparticle with `g` spin states, that
was in equilibrium with the plasma and annihilates with thermally averaged `σv` (cm³/s), a
number or a function of T in MeV. With Y = n/s and x = m/T,

    dY/dx = −s⟨σv⟩/(Hx) (1 + ⅓ dln g_s/dln T)(Y² − Y_eq²).

For a particle that differs from its antiparticle this is the density of each of the two if
σv is replaced by half its value.
"""
function relic_density(c::Cosmology; m, σv, g=2)
    rate = σv isa Number ? (T -> float(σv)) : σv
    T_end = max(m / 1e5, 1e-2)
    m / 5 < exp(last(_GSTAR.lnT)) && T_end < m / 100 ||
        throw(ArgumentError("m must lie between 1 MeV and the end of the g_* table"))
    s(T) = 2π^2 / 45 * g_star_s(T) * T^3                                    # MeV³
    Y_eq(x) = 45 / (4π^4) * g / g_star_s(m / x) * x^2 * besselkx(2, x) * exp(-x)
    slope(T) = Interpolations.gradient(_GSTAR.s, log(T))[1]
    # s⟨σv⟩/H
    Γ_H(T) = s(T) * rate(T) / (_ħc_MeVcm^2 * Constants.c_SI * 100) /
             (_aH_radiation(c, T) / _a_of_T(c, T) * _ħc_MeVcm / (Constants.Mpc_SI * 100))
    function rhs(u, _, lnx)
        x = exp(lnx)
        T = m / x
        Y = exp(u[1])
        [-Γ_H(T) * (1 + slope(T) / 3) * (Y - Y_eq(x)^2 / Y)]
    end
    x0 = 5.0
    sol = _finished(solve(ODEProblem(rhs, [log(Y_eq(x0))], (log(x0), log(m / T_end))),
            Rodas5P(autodiff=AutoFiniteDiff()); reltol=1e-9, abstol=1e-10, maxiters=10^6), "freeze-out")
    # what still annihilates after T_end, where s⟨σv⟩/H ∝ T
    Y = 1 / (exp(-sol.u[end][1]) + Γ_H(T_end))
    T0 = _T_γ0_MeV(c)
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
        r = relic_density(c; m, σv, g) / target
        σv *= r
        abs(r - 1) < 1e-6 && return σv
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
