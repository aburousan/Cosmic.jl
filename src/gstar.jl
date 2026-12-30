# Effective degrees of freedom of the Standard Model plasma, and the horizon they imply.
#
# Below 10 MeV they are calculated: photons and e± with their QED interaction, neutrinos with
# the temperatures of the decoupling solve that BBN also runs on (neff.jl), and the last muons
# and pions as free gases.
#
# Above, they are the table of Saikawa & Shirai, JCAP 05 (2018) 035 (arXiv:1803.01038,
# ancillary file standardmodel2018.dat). It joins the hadron gas, the lattice QCD equation of
# state and the electroweak crossover, none of which can be computed here. The table is not
# used below 10 MeV because it does not follow the decoupling there: it adjusts the
# instantaneous-decoupling formulas to the right end values (their eqs. 3.26-3.32), and is
# up to 0.5% low in g_ρ near 0.3 MeV. The decoupling solve of PRyMordial agrees with the one
# used here to 0.03%. Their fitting formulas (Appendix C) are not used
# either: they depart from the table by up to 4% near 0.2 GeV.

using DelimitedFiles: readdlm
using Interpolations: cubic_spline_interpolation, Flat, Line
using QuadGK: quadgk
using Roots: find_zero, Bisection

const _T_CALCULATED = 10.0        # MeV, where the decoupling solve starts
const _T_TABLE = 20.0             # MeV, from here on the table is used as it stands

"(ρ, s) of a free gas of `g` states of mass `m`, in units of (π²/30) T⁴ and (2π²/45) T³."
function _free_gas_dof(T, m, g, sign)
    x = m / T
    x > 200 && return 0.0, 0.0
    I(f) = quadgk(q -> (e = sqrt(q^2 + x^2); f(q, e) * exp(-e) / (1 + sign * exp(-e))),
        0, 1, 5, 20, 60; rtol=1e-10)[1] * g / (2π^2)
    ρ, P = I((q, e) -> q^2 * e), I((q, e) -> q^4 / 3e)
    30 / π^2 * ρ, 45 / (2π^2) * (ρ + P)
end

# μ±, π±, π⁰ (masses in MeV: PDG)
_light_hadrons_and_muons(T) = reduce((a, b) -> a .+ b,
    (_free_gas_dof(T, 105.6583755, 4, 1), _free_gas_dof(T, 139.57039, 2, -1),
        _free_gas_dof(T, 134.9768, 1, -1)))

# (g_ρ, g_s) at the temperatures exp.(lnT) ≤ 10 MeV. g_s is defined by the expansion,
# g_s (aT)³ = const, and equals the entropy density at 10 MeV. The two definitions part by
# the entropy that is produced while the neutrinos decouple.
function _calculated_gstar(lnT)
    isfile(_DECOUP_CACHE) || decoupling_history()
    include_dependency(_DECOUP_CACHE)
    d = readdlm(_DECOUP_CACHE; comments=true, comment_char='#')
    # the solve ends at a temperature, so its last step is uneven
    n = findlast(i -> isapprox(d[i, 1], (i - 1) * _DECOUP_STEP; atol=1e-9), axes(d, 1))
    lna = range(d[1, 1], d[n, 1]; length=n)
    lnTγ, lnTe, lnTμ = (cubic_spline_interpolation(lna, log.(Float64.(d[1:n, j]));
        extrapolation_bc=Line()) for j in 2:4)
    ρν(Te, Tμ) = 7 / 8 * π^2 / 15 * (Te^4 + 2Tμ^4)
    T1 = _T_CALCULATED
    s1 = (_ρ_plasma(T1) + _P_plasma(T1) + 4 / 3 * ρν(T1, T1)) / T1
    gs1 = 45 / (2π^2) * s1 / T1^3
    y1 = first(lna) + lnTγ(first(lna))
    rows = map(lnT) do t
        # after e± annihilation all temperatures fall as 1/a
        u = t <= lnTγ(last(lna)) ? last(lna) + lnTγ(last(lna)) - t :
            t >= lnTγ(first(lna)) ? first(lna) :
            find_zero(u -> lnTγ(u) - t, (first(lna), last(lna)), Bisection())
        shift = u > last(lna) ? last(lna) - u : 0.0
        v = min(u, last(lna))
        T = exp(t)
        g = _light_hadrons_and_muons(T)
        ρ = _ρ_plasma(T) + ρν(exp(lnTe(v) + shift), exp(lnTμ(v) + shift))
        30 / π^2 * ρ / T^4 + g[1], gs1 * exp(3(y1 - u - t)) + g[2]
    end
    first.(rows), last.(rows)
end

# Cubic splines of ln g_ρ and ln g_s in ln T. The nodes of the table are uniform in ln T to
# the eight digits of the file; T is recomputed from the end points so the grid is exactly
# uniform. Between 10 and 20 MeV the remaining difference (2e-4) is faded out.
const _GSTAR = let
    d = readdlm(joinpath(@__DIR__, "..", "data", "gstar", "standardmodel2018.dat");
        comments=true, comment_char='#')
    lnT = range(log(1e3 * d[1, 1]), log(1e3 * d[end, 1]); length=size(d, 1))
    n = searchsortedlast(lnT, log(_T_CALCULATED))
    calculated = _calculated_gstar(lnT[1:n])
    function join(j)
        g = log.(Float64.(d[:, j+1]))
        gap = log(calculated[j][n]) - g[n]
        for i in n+1:length(g)
            y = clamp((lnT[i] - lnT[n]) / (log(_T_TABLE) - lnT[n]), 0, 1)
            g[i] += gap * (1 - y^3 * (10 - 15y + 6y^2))
        end
        g[1:n] .= log.(calculated[j])
        cubic_spline_interpolation(lnT, g; extrapolation_bc=Flat())
    end
    (; lnT, ρ=join(1), s=join(2))
end

"""
    g_star_ρ(T), g_star_s(T)

Effective degrees of freedom of the Standard Model in energy density,
ρ = (π²/30) g_ρ T⁴, and in entropy density, s = (2π²/45) g_s T³, at photon temperature `T`
in MeV. Below 10 MeV they are calculated from the QED plasma and the solved neutrino
decoupling. Above, up to 10¹⁷ GeV, they come from the table of Saikawa & Shirai (2018), which
contains the lattice QCD equation of state. Neutrinos are counted as massless, so
g_ρ → 3.382 and g_s → 3.930 at late times. `g_star_s` is defined so that g_s (aT)³ is constant.
"""
g_star_ρ(T) = (_check_T(T); exp(_GSTAR.ρ(log(T))))

@doc (@doc g_star_ρ)
g_star_s(T) = (_check_T(T); exp(_GSTAR.s(log(T))))

_check_T(T) = 0 < T || throw(DomainError(T, "temperature must be positive"))

const _g_s_today = g_star_s(exp(first(_GSTAR.lnT)))
const _T_γ0_MeV(c) = Constants.k_B_SI * c.Tcmb / Constants.eV_SI * 1e-6

"Scale factor at photon temperature `T` (MeV), from entropy conservation."
_a_of_T(c::Cosmology, T) = _T_γ0_MeV(c) / T * cbrt(_g_s_today / g_star_s(T))

_H0_Mpc(c::Cosmology) = H_Mpc(c, 1.0) / E(c, 1.0)

# ρ_r(T) a⁴ / ρ_c0: what the radiation present at T would amount to today had it only
# redshifted. Any fraction of ρ_r(T) that redshifts as a⁻⁴ afterwards is that fraction of
# this number now.
_Ω_radiation_at(c::Cosmology, T) =
    Ω_γ(c) * g_star_ρ(T) / 2 * (_g_s_today / g_star_s(T))^(4 / 3)

"""
    horizon_temperature(c, k)

Photon temperature (MeV) at which the comoving wavenumber `k` (1/Mpc) equals aH during
radiation domination, with the Standard Model g_*(T). Matter is neglected, so `k` must be
well above the equality scale (≈ 0.01/Mpc).
"""
function horizon_temperature(c::Cosmology, k)
    aH(T) = _H0_Mpc(c) * sqrt(_Ω_radiation_at(c, T)) / _a_of_T(c, T)
    exp(find_zero(lnT -> log(aH(exp(lnT)) / k), (log(1e-6), log(1e22)), Bisection()))
end
