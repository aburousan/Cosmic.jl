"""
Linear Horndeski gravity in the EFT-of-DE stable basis.

The α-parametrisation of Bellini & Sawicki (arXiv:1404.3713) describes every
linear-order Horndeski model through four functions of time — the kineticity α_K,
braiding α_B, Planck-mass run-rate α_M = d ln M*²/d ln a and the excess of the speed
of gravitational waves α_T = c_T² − 1 — plus the background. Sampling the α's directly is unstable territory:
most choices violate the no-ghost/no-gradient conditions somewhere, and c_s²
computed from them suffers catastrophic cancellation (mochi_class,
arXiv:2407.11968, Fig. 1). The stable basis of Kennedy, Lombriser & Taylor
(arXiv:1804.04582) inverts the logic: the user supplies

    D_kin(x) > 0,  M*²(x) > 0,  c_s²(x) > 0,  α_T(x) > −1,  α_B0 = α_B(z=0)

as functions of x = ln a, all positivity conditions become input
constraints satisfied by construction, and the braiding follows by integrating
the Riccati equation that the exact c_s² expression (B&S eq. 3.13)

    c_s² = −[(2−α_B)(Ḣ − ½H²α_B(1+α_T) − H²(α_M−α_T)) − H·α̇_B + ρ̃_m + p̃_m] / (H² D_kin)

defines for α_B once c_s² is prescribed (overdots: coordinate time; tildes:
divided by M*²; units 3H² = ρ_tot). In d/d ln a form, integrated backward
from α_B(0) = α_B0:

    dα_B/dx = c_s² D_kin + (2−α_B)(d ln H/dx − ½α_B(1+α_T) − α_M + α_T) + (ρ̃_m+p̃_m)/H²

The kineticity is then α_K = D_kin − (3/2)α_B². The background is Cosmic's
own (the designer approach: H(a) is whatever the species bag gives, and the
scalar's energy is defined by the Friedmann closure) — matching mochi_class's
default of fixing the expansion history and modifying only the perturbations.
"""

using OrdinaryDiffEq: ODEProblem, solve, Vern9

export HorndeskiEFT, HorndeskiFunctions, stable_basis_solve

"""
    HorndeskiEFT(; D_kin, M_star2, c_s2, α_B0 = 0.0, α_T = 0)

Stable-basis specification of a linear Horndeski model. `D_kin`,
`M_star2`, `c_s2` and `α_T` are callables of x = ln a, for any real number type since they
are differentiated with ForwardDiff, returning the de-mixed kinetic
term D = α_K + 3α_B²/2, the effective Planck mass squared, and the scalar
sound speed squared; all three must be positive at every x (this IS the
no-ghost + no-gradient stability requirement, imposed by construction).
`α_B0` is the braiding today. `α_T = c_T² - 1` is the excess of the squared speed of gravitational
waves over that of light, above -1. GW170817 found |α_T| < 1e-15 today, for waves of 100 Hz; at earlier times, or
if the theory changes at such high frequencies, it is free.
"""
struct HorndeskiEFT{FD,FM,FC,FT,T<:Real}
    D_kin::FD
    M_star2::FM
    c_s2::FC
    α_T::FT
    α_B0::T
end

HorndeskiEFT(; D_kin, M_star2=x -> 1.0, c_s2=x -> 1.0, α_B0=0.0, α_T=zero) =
    HorndeskiEFT(D_kin, M_star2, c_s2, α_T, float(α_B0))

"""
    HorndeskiFunctions

Solved α-functions on an x = ln a grid: callables `α_B(x)`, `α_K(x)`,
`α_M(x)`, `α_T(x)`, `M_star2(x)`, their x-derivatives `α_Bx`, `α_Kx`, `α_Mx`, `α_Tx` (needed by
the scalar equation of motion, which carries α̇ terms), plus the grid and the
spec that generated them. Produced by [`stable_basis_solve`](@ref); consumed
by the perturbation layer. `α_Bx` is exact — it is the Riccati right-hand
side evaluated on the solution, not a numerical derivative.
"""
struct HorndeskiFunctions{I1,I2,I3,I4,I5,I6,I7,I8,FM,S}
    xs::Vector{Float64}
    α_B::I1
    α_K::I2
    α_M::I3
    α_Bx::I4
    α_Kx::I5
    α_Mx::I6
    α_T::I7
    α_Tx::I8
    M_star2::FM
    spec::S
    # activation point: the scalar is frozen (v_X = v̇_X = 0, GR equations)
    # for x < x_on. Before x_on the braiding dominates the kinetic term
    # (α_B² > D_kin, D_kin at its numerical floor): the true D_kin of a
    # late-time spec dies like Ω_DE(a) while the Riccati decaying mode of
    # α_B only falls like a, so the early-time system is singularly braided
    # and integrating it amplifies noise at rate ≫ H — the same reason
    # mochi_class activates modifications only below a threshold redshift.
    x_on::Float64
end

# (ρ + p)/H² in units 3H² = ρ_tot, of the matter (every species except dark energy) and of
# everything: 3 Σ (1 + w_s) Ω_s(a). Since the total energy is conserved, the second one is
# -2 d ln H/dx. The perturbation equations use the same sums, and terms that nearly cancel
# there need them to agree. Curvature is geometry, not a fluid — the Newtonian-gauge system here
# is derived for flat space, so its presence is rejected in stable_basis_solve rather than summed.
function _enthalpy_over_H2(c::Cosmology, a)
    E2 = zero(a)
    matter = zero(a)
    total = zero(a)
    for s in c.species
        ρ = ρ_over_ρc0(s, a)
        h = (1 + w(s, a)) * ρ
        E2 += ρ
        total += h
        s isa AbstractDarkEnergy || (matter += h)
    end
    3matter / E2, 3total / E2
end

# 1 in the number type of a modified gravity, which may carry derivatives
_mg_one(::Nothing) = 1.0
_mg_one(m::HorndeskiFunctions) = one(m.α_B(0.0) * m.α_K(0.0) * m.α_M(0.0) * m.M_star2(0.0) * m.α_T(0.0))

"α_M, also before the first node of the table, where gravitational waves already evolve."
_planck_mass_run(m::HorndeskiFunctions, x) =
    x < m.xs[1] ? ForwardDiff.derivative(y -> log(m.M_star2(y)), x) : m.α_M(x)

"""
    stable_basis_solve(c, spec; x_min = log(1e-6), nx) -> HorndeskiFunctions

Integrate the braiding Riccati equation backward from `spec.α_B0` at x = 0 and
assemble the α-functions. Errors if the cosmology is curved, or if any of the
stability inputs fails its condition on the grid (which can only happen
through a user callable that changes sign — the point of the basis is that
stability is an input).

Early times: for any spec whose D_kin, ΔM*² and α_M vanish as x → x_min the
source of the Riccati equation vanishes and α_B → 0 dynamically — the ΛCDM
limit is reached by construction rather than imposed by hand.
"""
function stable_basis_solve(c::Cosmology, spec::HorndeskiEFT;
    x_min=log(1e-6), nx=get_species(c, LightAxion) === nothing ? 1200 : 12000)

    any(s -> s isa Curvature, c.species) &&
        throw(ArgumentError("stable-basis Horndeski requires a flat cosmology"))

    αM(x) = ForwardDiff.derivative(y -> log(spec.M_star2(y)), x)
    αTx(x) = ForwardDiff.derivative(spec.α_T, x)
    try
        αM(0.0) + ForwardDiff.derivative(spec.D_kin, 0.0) + αTx(0.0)
    catch err
        err isa MethodError || rethrow()
        throw(ArgumentError("M_star2, D_kin and α_T are differentiated automatically and have to accept any " *
            "real number. An integral up to x can be written over a fixed interval, " *
            "∫₀¹ (x - x₀) f(x₀ + (x - x₀)t) dt. The call failed with: " * first(sprint(showerror, err), 300)))
    end

    function rhs(u, p, x)
        α_B = u
        a = exp(x)
        cs2 = spec.c_s2(x)
        D = spec.D_kin(x)
        M2 = spec.M_star2(x)
        αT = spec.α_T(x)
        (cs2 > 0 && D > 0 && M2 > 0 && αT > -1) || error(
            "stability input violated at x=$x: c_s²=$cs2, D_kin=$D, M*²=$M2, α_T=$αT")
        matter, total = _enthalpy_over_H2(c, a)
        cs2 * D - (2 - α_B) * (total / 2 + α_B / 2 * (1 + αT) + αM(x) - αT) + matter / M2
    end
    αB0 = oftype(float(rhs(spec.α_B0, nothing, 0.0)), spec.α_B0)
    sol = _finished(solve(ODEProblem(rhs, αB0, (0.0, x_min)), Vern9(); reltol=1e-12, abstol=1e-14),
        "the braiding of this Horndeski model")

    xs = range(x_min, 0.0; length=nx)
    αBv = [sol(x) for x in xs]
    αMv = [αM(x) for x in xs]
    αKv = [spec.D_kin(x) - 1.5 * sol(x)^2 for x in xs]
    # α_B' from the ODE, α_K' = D_kin' − 3 α_B α_B' by the defining relation
    αBxv = [rhs(sol(x), nothing, x) for x in xs]
    αKxv = [ForwardDiff.derivative(spec.D_kin, x) - 3 * sol(x) * rhs(sol(x), nothing, x) for x in xs]
    αMxv = [ForwardDiff.derivative(αM, x) for x in xs]
    itp(v) = _smooth_table(xs, v)
    # Activation floor is RELATIVE to the spec's own peak kinetic term: the
    # scalar stays frozen (GR equations) until D_kin exceeds 1e-4 of its
    # maximum. An absolute floor (1e-8) let the scalar switch on while D_kin
    # was still ~3e-8, and the 1/D_kin in the second-order EOM then amplified
    # any α-function noise into a blow-up. The frozen
    # window carries no scalar dynamics, so raising the floor shifts nothing
    # physical — validated: the hi_class propto_omega φ ratio is unchanged.
    Dv = [spec.D_kin(x) for x in xs]
    Dfloor = max(1e-8, 1e-4 * maximum(Dv))
    i_on = findfirst(i -> Dv[i] > Dfloor && αBv[i]^2 <= Dv[i], eachindex(xs))
    i_on === nothing && error(
        "stable-basis spec never reaches a dynamically meaningful regime " *
        "(needs D_kin > $(Dfloor) with α_B² ≤ D_kin somewhere)")
    HorndeskiFunctions(collect(xs), itp(αBv), itp(αKv), itp(αMv),
        itp(αBxv), itp(αKxv), itp(αMxv), spec.α_T, αTx, spec.M_star2, spec, xs[i_on])
end
