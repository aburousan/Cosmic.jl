"""
The second-order Einstein-Boltzmann system, solved.

`second_order.jl` holds the quadratic sources and the angular algebra; this file puts them
together into the evolution equations of Pettinari's thesis (arXiv:1405.2280, chapters 3-5)
and integrates them.

At second order a mode k is driven by every pair (k₁, k₂) with **k₁ + k₂ = k**, so the unknown
is a function of three wavenumbers. What makes the problem tractable is that the *linear* part
of the equations is the first-order operator for the wavenumber k and helicity m. It does not
know about k₁ and k₂, which appear only in the source:

    dy/dx = A(x; k, m)·y + S(x; k₁, k₂, k, m),        x = ln a.

The solver therefore treats one (k, m) at a time and carries all its triangles as the columns
of one matrix. The implicit time step (Radau IIA, three stages, fifth order, stiffly accurate)
needs one LU factorization per step, shared by every triangle. The first-order modes are
integrated by the same operator on the same nodes, so the quadratic sources are evaluated at
the collocation points themselves and nothing is interpolated in time.

There is no tight-coupling, radiation-streaming or fluid approximation: the full hierarchies
are integrated from the radiation era to today. What remains is numerical and is controlled by
the arguments of [`second_order_evolution`](@ref)
and [`intrinsic_bispectrum`](@ref): the length of the hierarchies, the time step
and the wavenumber grid.

Perturbations are expanded as X = X̄ + X⁽¹⁾ + X⁽²⁾/2, and every solution is per unit primordial
curvature perturbation ℛ (first order) or per ℛ(k₁)ℛ(k₂) (second order).

Scope: flat space, adiabatic scalar initial conditions, photons, baryons, cold dark matter,
massless and massive neutrinos, and a cosmological constant or a scalar field with any w(a) on one side of -1.
Anything else is refused, not approximated.
"""

using LinearAlgebra: dot, Diagonal, eigen, SymTridiagonal, Symmetric, cholesky
using QuadGK: gauss

# --- time nodes ---------------------------------------------------------------------------

# Radau IIA, three stages, order 5: Σ b c^(q-1) = 1/q for q ≤ 5 and stage order 3.
const _RADAU_C = ((4 - sqrt(6)) / 10, (4 + sqrt(6)) / 10, 1.0)
const _RADAU_A = [(88-7sqrt(6))/360 (296-169sqrt(6))/1800 (-2+3sqrt(6))/225
    (296+169sqrt(6))/1800 (88+7sqrt(6))/360 (-2-3sqrt(6))/225
    (16-sqrt(6))/36 (16+sqrt(6))/36 1/9]

"""
Dark energy with w ≠ -1 as the scalar field that has this w(a), at the same points as the other quantities: 8πG = 1 and
ℒ = -ϵ(∂φ)²/2 - V with ϵ = -1 if w < -1. Its sound speed is 1. Empty for a cosmological constant.

With U = ϵV the background obeys φ″ + 2ℋφ′ + a²U′(φ) = 0. The slopes of U follow from w(a) alone: with s = d ln φ′/d ln a and q = d ln ℋ/d ln a

    a²U′ = -ℋφ′(s + 2),   a²U″ = ℋ²B,   a²U‴ = ℋ³(dB/d ln a + 2(q - 1)B)/φ′,   B = -(s + 2)(s + q - 2) - ds/d ln a.

A field whose potential was given ([`QuintessenceDE`](@ref)) uses that potential, and may stand still or swing.
"""
struct DarkEnergyField{T}
    ϵ::Float64
    v::Matrix{T}                   # φ′
    U1::Matrix{T}                  # a²U′, a²U″, a²U‴
    U2::Matrix{T}
    U3::Matrix{T}
    w1::Matrix{T}                  # ℋφ_xx and ℋφ_xxx with x = ln a; ℋφ_x is v
    w2::Matrix{T}
end
DarkEnergyField(ϵ, v...) = DarkEnergyField{promote_type(eltype.(v)...)}(ϵ, v...)
Base.isempty(f::DarkEnergyField) = isempty(f.v)

function DarkEnergyField(c::Cosmology, xs::AbstractMatrix)
    de = _fld_species(c)
    de === nothing && return DarkEnergyField(1.0, ntuple(_ -> zeros(0, 0), 6)...)
    slope(f, x) = ForwardDiff.derivative(f, x)
    q(x) = slope(y -> log(ℋ(c, exp(y))), x)
    table(ϵ, rows) = DarkEnergyField(ϵ, ntuple(i -> getindex.(rows, i), 6)...)
    if de isa QuintessenceDE
        H0, dV = Constants.H0_in_invMpc(c.h), de.field.dV
        d2V(φ) = slope(dV, φ)
        return table(1.0, map(xs) do x
            φ, h, unit = de.field.φ(x), ℋ(c, exp(x)), 3 * (exp(x) * H0)^2
            v = exp(x) * H0 * de.field.speed(x)
            U1, U2, U3 = unit * dV(φ), unit * d2V(φ), unit * slope(d2V, φ)
            w1 = -(2 + q(x)) * v - U1 / h
            (v, U1, U2, U3, w1, -slope(q, x) * v - (2 + q(x)) * w1 - (2 - 2q(x)) * U1 / h - U2 * v / h^2)
        end)
    end
    above(x) = 1 + w(de, exp(x))
    ϵ = _value(above(0.0)) < 0 ? -1.0 : 1.0
    all(x -> ϵ * _value(above(x)) > 1e-8, xs) || throw(ArgumentError(
        "second order takes dark energy as a scalar field, and w(a) then has to stay on one side of -1"))
    s(x) = 1 + slope(log ∘ (y -> ϵ * above(y)), x) / 2 - 3 / 2 * above(x)
    B(x) = -(s(x) + 2) * (s(x) + q(x) - 2) - slope(s, x)
    r(x) = s(x) - q(x)
    table(ϵ, map(xs) do x
        h, v = ℋ(c, exp(x)), exp(x) * Constants.H0_in_invMpc(c.h) * sqrt(3ϵ * above(x) * ρ_over_ρc0(de, exp(x)))
        (v, -h * v * (s(x) + 2), h^2 * B(x), h^3 * (slope(B, x) + 2 * (q(x) - 1) * B(x)) / v, v * r(x), v * (slope(r, x) + r(x)^2))
    end)
end

"Background quantities at the collocation points `[stage, step]` and at the step ends."
struct SecondOrderTimes{T,N<:NeutrinoTimes}
    x::Vector{Float64}             # step edges in ln a
    h::Vector{Float64}
    xs::Matrix{Float64}            # stage points
    τ::Matrix{T}
    a::Matrix{Float64}
    ℋ::Matrix{T}
    κ̇::Matrix{T}
    # 8πG a² ρ_s, in 1/Mpc²
    ργ::Matrix{T}
    ρν::Matrix{T}
    ρb::Matrix{T}
    ρc::Matrix{T}
    cb²::Matrix{T}                 # baryon sound speed squared, the one of the first-order code
    de::DarkEnergyField{T}
    ν::N                           # massive neutrinos
end
function SecondOrderTimes(x, h, xs, τ, a, rest...)
    (values..., de, ν) = rest
    T = promote_type(eltype(τ), eltype.(values)..., eltype(de.v))
    m(v) = convert(Matrix{T}, v)
    field = DarkEnergyField{T}(de.ϵ, (m(getfield(de, n)) for n in fieldnames(DarkEnergyField)[2:end])...)
    SecondOrderTimes{T,typeof(ν)}(x, h, xs, m(τ), a, m.(values)..., field, ν)
end

"Number type of the perturbations on these times."
_number(t::SecondOrderTimes) = promote_type(eltype(t.ℋ), eltype(t.ν.ρ))

"The background at the starting time alone, in the same form."
function _start_time(bg::BackgroundCache, t::SecondOrderTimes)
    x0 = t.x[1]
    a, w = exp(x0), 3 * Constants.H0_in_invMpc(bg.cosmo.h)^2
    one1(v) = fill(float(v), 1, 1)
    SecondOrderTimes([x0], Float64[], one1(x0), one1(bg.η(x0)), one1(a), one1(bg.ℋ(x0)),
        one1(bg.κ̇(x0)), one1(w * bg.Ω.γ / a^2), one1(w * bg.Ω.ν / a^2), one1(w * bg.Ω.b / a),
        one1(w * bg.Ω.c / a), one1(bg.c_s2(x0)), DarkEnergyField(bg.cosmo, one1(x0)),
        NeutrinoTimes(t.ν.nodes, x0, bg.η(x0), one1(x0), Float64[], one1(bg.ℋ(x0))))
end

"""
Steps in conformal time: a fixed fraction `early` of τ while τ is small, `dτ` across
recombination, and growing by the factor `growth` per step after `τ_free`, when only the slow
evolution of the potentials is left to follow. Massive neutrinos get `nq` momentum nodes.
"""
function SecondOrderTimes(bg::BackgroundCache; a_start=1e-8, dτ=1.5, early=0.08,
    τ_free=650.0, growth=1.04, step_max=Inf, nq=14)
    c = bg.cosmo
    0 < a_start < 1 && 0 < dτ < Inf && early > 0 && growth >= 1 && step_max > 0 || throw(ArgumentError(
        "the time steps need 0 < a_start < 1, dτ > 0, early > 0, growth ≥ 1 and step_max > 0"))
    ν = NeutrinoNodes(c, nq)
    all(a_start * y < 0.01q for (y, q) in zip(ν.y, ν.q)) || throw(ArgumentError(
        "a massive species is not relativistic at a_start = $a_start"))
    # in the radiation era τ = 1/ℋ; before the background table begins it is not
    isapprox(_value(bg.η(log(a_start)) * bg.ℋ(log(a_start))), 1; rtol=1e-2) || throw(ArgumentError(
        "the background does not reach back to a_start = $a_start in the radiation era: start later, or give BackgroundCache an earlier x_min"))
    de = _fld_species(c)
    de === nothing || ρ_over_ρc0(de, a_start) < 1e-3 * E(c, a_start)^2 || throw(ArgumentError(
        "second order starts from radiation, and this dark energy is not negligible at a_start = $a_start"))
    H0 = Constants.H0_in_invMpc(c.h)
    edges = [log(a_start)]
    step = dτ
    while edges[end] < 0
        x = edges[end]
        τ = _value(bg.η(x))
        want = τ < τ_free ? min(early * τ, dτ) : min(growth * step, step_max)
        step = want
        # dτ = dx/ℋ, corrected once for the change of ℋ over the step
        dx = want * _value(bg.ℋ(x))
        dx = want * _value(bg.ℋ(min(x + dx / 2, 0.0)))
        push!(edges, min(x + dx, 0.0))
    end
    # do not end on a sliver
    if length(edges) > 2 && edges[end] - edges[end-1] < 0.3 * (edges[end-1] - edges[end-2])
        deleteat!(edges, length(edges) - 1)
    end
    n = length(edges) - 1
    h = diff(edges)
    xs = [min(edges[j] + _RADAU_C[i] * h[j], 0.0) for i in 1:3, j in 1:n]
    f(g) = map(g, xs)
    a = exp.(xs)
    three_H0² = 3 * H0^2
    SecondOrderTimes(edges, h, xs, f(bg.η), a, f(bg.ℋ), f(bg.κ̇),
        three_H0² * bg.Ω.γ ./ a .^ 2, three_H0² * bg.Ω.ν ./ a .^ 2,
        three_H0² * bg.Ω.b ./ a, three_H0² * bg.Ω.c ./ a, f(bg.c_s2), DarkEnergyField(c, xs),
        NeutrinoTimes(ν, edges[1], bg.η(edges[1]), xs, h, f(bg.ℋ)))
end

# --- the linear operator ------------------------------------------------------------------

"Position of every variable in the state vector of helicity m ≥ 0; 0 means absent."
struct HelicityLayout
    m::Int
    lmax_I::Int
    lmax_E::Int
    lmax_N::Int
    iI::Int      # I_ℓ sits at iI + ℓ
    iE::Int
    iB::Int
    iN::Int
    b0::Int
    b1::Int
    c0::Int
    c1::Int
    g::Int       # Φ (m = 0), ω (m = 1), γ (m = 2)
    gdot::Int    # γ̇ (m = 2)
    # 8πGa² × energy, momentum and stress of the massive neutrinos, multipoles 0, 1 and 2
    mE::Int
    mJ::Int
    mS::Int
    # dark energy: the field χ = δφ and its momentum p, the perturbation of φ′(1-2Φ)^{3/2}/(1+2Ψ)^{1/2} (m = 0)
    χ::Int
    p::Int
    n::Int
end

_moment_slots(L::HelicityLayout) = (L.mE, L.mJ, L.mS)

function HelicityLayout(m::Int, lmax_I::Int, lmax_E::Int, lmax_N::Int; massive=false, field=false)
    0 <= m <= min(lmax_I, lmax_E, lmax_N) - 2 && lmax_E >= 3 || throw(ArgumentError("hierarchy too short for m = $m"))
    n = 0
    block(lo, hi) = (i = n - lo + 1; n += hi - lo + 1; i)
    iI = block(m, lmax_I)
    lp = max(2, m)
    iE = block(lp, lmax_E)
    iB = m == 0 ? 0 : block(lp, lmax_E)
    iN = block(m, lmax_N)
    single(present) = present ? (n += 1) : 0
    b0, c0 = single(m == 0), single(m == 0)
    b1, c1 = single(m <= 1), single(m <= 1)
    g = single(m <= 2)
    gdot = single(m == 2)
    mE, mJ, mS = single(massive && m == 0), single(massive && m <= 1), single(massive && m <= 2)
    χ, p = single(field && m == 0), single(field && m == 0)
    HelicityLayout(m, lmax_I, lmax_E, lmax_N, iI, iE, iB, iN, b0, b1, c0, c1, g, gdot, mE, mJ, mS, χ, p, n)
end

"""
Φ′ and Ψ (m = 0), ω′ and ω (m = 1) or γ′ (m = 2) as linear functions of the state, in the columns of `U`.
Ψ is eliminated through the anisotropic-stress constraint.
"""
function _metric_rows!(U, L::HelicityLayout, k, t::SecondOrderTimes, i, j)
    fill!(U, 0.0)
    ℋ = t.ℋ[i, j]
    ργ, ρν, ρb, ρc = t.ργ[i, j], t.ρν[i, j], t.ρb[i, j], t.ρc[i, j]
    if L.m == 0
        φ̇, ψ = view(U, :, 1), view(U, :, 2)
        ψ[L.g] = 1
        for (v, ρ) in ((L.iI + 2, ργ), (L.iN + 2, ρν), (L.mS, 1.0))
            v == 0 || (ψ[v] = -ρ / (5k^2))
        end
        φ̇ .= -ℋ .* ψ
        φ̇[L.g] -= k^2 / (3ℋ)
        for (v, ρ) in ((L.iI, ργ), (L.iN, ρν), (L.b0, ρb), (L.c0, ρc), (L.mE, 1.0))
            v == 0 || (φ̇[v] -= ρ / (6ℋ))
        end
        if L.χ != 0
            f = t.de
            φ̇[L.χ] -= f.ϵ * f.U1[i, j] / (6ℋ)
            φ̇[L.p] -= f.ϵ * f.v[i, j] / (6ℋ)
            φ̇[L.g] -= f.ϵ * f.v[i, j]^2 / (2ℋ)
        end
    elseif L.m == 1
        U[L.g, 1] = -2ℋ
        for (v, ρ) in ((L.iI + 2, ργ), (L.iN + 2, ρν), (L.mS, 1.0))
            v == 0 || (U[v, 1] = 2sqrt(3) / (15k) * ρ)
        end
        U[L.g, 2] = 1
    elseif L.m == 2
        U[L.gdot, 1] = 1
    end
    U
end

"""
    _so_operator!(A, U, L, k, t, i, j)

Fill `A` with the linear operator of dy/dτ at collocation point `(i, j)` and `U` with
[`_metric_rows!`](@ref): Pettinari's thesis (4.144)-(4.147) for the radiation, (5.16) for the
matter, and the Einstein equations (5.2)-(5.5). The hierarchies are closed with the free-streaming
relations (5.10) (Pitrou, Uzan & Bernardeau, arXiv:1003.0481, appendix D).
"""
function _so_operator!(A::Matrix, U, L::HelicityLayout, k, t::SecondOrderTimes, i, j)
    fill!(A, 0.0)
    _metric_rows!(U, L, k, t, i, j)
    m = L.m
    ℋ, κ̇, τ = t.ℋ[i, j], t.κ̇[i, j], t.τ[i, j]
    ργ, ρν, ρb = t.ργ[i, j], t.ρν[i, j], t.ρb[i, j]
    cot = 1 / τ

    # free streaming
    for (i0, lmax) in ((L.iI, L.lmax_I), (L.iN, L.lmax_N))
        for l in m:lmax-1
            A[i0+l, i0+l+1] -= k * _Cplus(l, m, m)
            l > m && (A[i0+l, i0+l-1] += k * _Cminus(l, m, m))
        end
        l = lmax
        A[i0+l, i0+l-1] += k * sqrt((l + m) / (l - m)) * (2l + 1) / (2l - 1)
        A[i0+l, i0+l] -= (l + 1 + m) * cot
    end
    lp = max(2, m)
    for (i0, other, s) in ((L.iE, L.iB, -1), (L.iB, L.iE, 1))
        i0 == 0 && continue
        for l in lp:L.lmax_E-1
            A[i0+l, i0+l+1] -= k * _Dplus(l, m, m)
            l > lp && (A[i0+l, i0+l-1] += k * _Dminus(l, m, m))
            other == 0 || (A[i0+l, other+l] += s * k * _Dzero(l, m, m))
        end
        l = L.lmax_E
        A[i0+l, i0+l-1] += k * sqrt((1 - (m / l)^2) * (l + 2) / (l - 2)) * (2l + 1) / (2l - 1)
        A[i0+l, i0+l] -= (l + 3) * cot
        other == 0 || (A[i0+l, other+l] += s * k * m / l)
    end

    # Thomson scattering
    for l in m:L.lmax_I
        l == 0 || (A[L.iI+l, L.iI+l] -= κ̇)
    end
    for l in lp:L.lmax_E
        A[L.iE+l, L.iE+l] -= κ̇
        L.iB == 0 || (A[L.iB+l, L.iB+l] -= κ̇)
    end
    if m <= 2
        i2, e2 = L.iI + 2, L.iE + 2
        A[i2, i2] += κ̇ / 10
        A[i2, e2] -= κ̇ * sqrt(6) / 10
        A[e2, i2] -= κ̇ * sqrt(6) / 10
        A[e2, e2] += κ̇ * 6 / 10
    end
    if m <= 1
        i1 = L.iI + 1
        r = ργ / ρb
        A[i1, L.b1] += κ̇ * 4 / 3
        A[L.b1, L.b1] -= ℋ + r * κ̇ * 4 / 3
        A[L.b1, i1] += r * κ̇
        A[L.c1, L.c1] -= ℋ
    end

    # metric
    row!(to, from, f) = @views A[to, :] .+= f .* from
    if m == 0
        φ̇, ψ = view(U, :, 1), view(U, :, 2)
        row!(L.g, φ̇, 1)
        for (v, w0, v1, w1) in ((L.iI, 4, L.iI + 1, 4), (L.iN, 4, L.iN + 1, 4),
            (L.b0, 3, L.b1, 3), (L.c0, 3, L.c1, 3))
            row!(v, φ̇, w0)
            row!(v1, ψ, w1 * k)
        end
        A[L.b0, L.b1] -= k / 3
        A[L.b1, L.b0] += 3k * t.cb²[i, j]                # pressure gradient
        A[L.c0, L.c1] -= k / 3
        if L.χ != 0
            f = t.de
            A[L.χ, L.p] += 1
            A[L.χ, L.g] += 3f.v[i, j]
            row!(L.χ, ψ, f.v[i, j])
            A[L.p, L.p] -= 2ℋ
            A[L.p, L.χ] -= k^2 + f.U2[i, j]
            A[L.p, L.g] += 3f.U1[i, j]
            row!(L.p, ψ, -f.U1[i, j])
        end
    elseif m == 1
        ω̇ = view(U, :, 1)
        row!(L.g, ω̇, 1)
        row!(L.iI + 1, ω̇, -4)
        row!(L.iN + 1, ω̇, -4)
        for v in (L.b1, L.c1)
            row!(v, ω̇, -3)
            A[v, L.g] -= 3ℋ
        end
    elseif m == 2
        A[L.g, L.gdot] = 1
        A[L.gdot, L.gdot] = -2ℋ
        A[L.gdot, L.g] = -k^2
        A[L.gdot, L.iI+2] = -2 / 15 * ργ
        A[L.gdot, L.iN+2] = -2 / 15 * ρν
        L.mS == 0 || (A[L.gdot, L.mS] = -2 / 15)
        A[L.iI+2, L.gdot] += 4
        A[L.iN+2, L.gdot] += 4
    end
    A
end

"""
Assemble and factorize the stage system of one step,

    Z_i - h Σ_j a_ij f_j A_j Z_j = y₀ + h Σ_j a_ij f_j S_j,      f = 1/ℋ,

whose solution is the state at the three collocation points; the last one is the step end. The
moments of the massive neutrinos have equations without a derivative, see [`_couple_nodes!`](@ref).
`U[:, :, q]` returns [`_metric_rows!`](@ref) at the three points.
"""
function _so_factorize!(M, A, U, N, L::HelicityLayout, k, t::SecondOrderTimes, j)
    n, h = L.n, t.h[j]
    for q in 1:3
        _so_operator!(A, view(U, :, :, q), L, k, t, q, j)
        for p in 1:3
            w = h * _RADAU_A[p, q] / t.ℋ[q, j]
            @views M[(p-1)*n+1:p*n, (q-1)*n+1:q*n] .= .-w .* A
        end
    end
    @inbounds for d in 1:3n
        M[d, d] += 1
    end
    if N !== nothing
        _factorize_nodes!(N, k, t, j)
        _couple_nodes!(M, N, L, U)
    end
    _factorize!(M)
end

# --- first order --------------------------------------------------------------------------

"""
First-order modes on the wavenumber grid `k` at every collocation point.

`f[v, ik, i, j]` holds the variables that the quadratic sources use, with v from
[`_first_order_slots`](@ref).
"""
struct FirstOrderModes{T}
    k::Vector{Float64}
    lmax::Int                       # multipoles kept for the sources
    f::Array{T,4}
    f0::Array{T,4}                  # the same at the starting time, `[v, ik, 1, 1]`
end

const _FO_φ, _FO_ψ, _FO_φ̇, _FO_δb, _FO_δe, _FO_vb, _FO_δc, _FO_vc, _FO_vγ, _FO_ρd, _FO_χ, _FO_p = 1:12
const _FO_HEAD = 12
"""
Slots of I_ℓ, E_ℓ and N_ℓ (ℓ = 0:lmax) after the scalar variables, then F_ℓ and its slope DF_ℓ for each of the
`nodes` of the massive neutrinos, from `M` on.
"""
_first_order_slots(lmax, nodes=0) = (I=_FO_HEAD + 1, E=_FO_HEAD + 2 + lmax, N=_FO_HEAD + 3 + 2lmax,
    M=_FO_HEAD + 1 + 3 * (lmax + 1), n=_FO_HEAD + (3 + 2nodes) * (lmax + 1))

"Share of the neutrinos, massless and massive, in the radiation before any of them slows down."
function _neutrino_fraction(bg, ν::NeutrinoNodes)
    w = 3 * Constants.H0_in_invMpc(bg.cosmo.h)^2
    ρν = w * bg.Ω.ν + sum(ν.weight .* ν.q .* ν.f0; init=0.0)
    ρν / (w * bg.Ω.γ + ρν)
end

"A mixture of kinds of waves, such as `(adiabatic = 1, cdi = 0.1)`: matter entropy that is 0.1 times ℛ everywhere."
_so_first_initial(L::HelicityLayout, k, bg, t::SecondOrderTimes, ic::NamedTuple) =
    sum(w .* _so_first_initial(L, k, bg, t, kind) for (kind, w) in pairs(ic))

"Initial state of a first-order mode: adiabatic per unit ℛ (Ma & Bertschinger eq. 98), or `:cdi` or `:bi` per unit entropy of that matter."
function _so_first_initial(L::HelicityLayout, k, bg, t::SecondOrderTimes, ic=:adiabatic)
    ν = t.ν.nodes
    fν = _neutrino_fraction(bg, ν)
    τ = bg.η(t.x[1])
    ψ = 10 / (15 + 4fν)
    y = zeros(_number(t), L.n)
    y[L.g] = (1 + 0.4fν) * ψ
    y[L.iI] = y[L.iN] = -2ψ
    y[L.b0] = y[L.c0] = -1.5ψ
    u = k * τ * ψ / 2
    y[L.iI+1] = y[L.iN+1] = 4u
    y[L.b1] = y[L.c1] = 3u
    y[L.iN+2] = 2 / 3 * (k * τ)^2 * ψ
    if ic !== :adiabatic
        # leading order in the matter of this species, ωτ = ρ_X/ρ_r, for S = 1. In this gauge nothing is divided by k²
        ωτ = (ic === :cdi ? bg.Ω.c : bg.Ω.b) * exp(t.x[1]) / bg.Ω.γ * (1 - fν)
        e = 4fν / 15
        φ, ψ = -ωτ * (1 + e) / (4 * (2 + e)), -ωτ * (1 - e) / (4 * (2 + e))
        fill!(y, 0.0)
        y[L.g] = φ
        y[L.iI] = y[L.iN] = 4φ
        y[L.c0], y[L.b0] = 3φ + (ic === :cdi), 3φ + (ic === :bi)
        v = k * τ * (φ + ψ) / 2
        y[L.iI+1] = y[L.iN+1] = 4v
        y[L.b1], y[L.c1] = 3v, k * τ * ψ
        y[L.iN+2] = 4 / 9 * (k * τ)^2 * (φ + ψ)
    end
    for i in 1:length(ν)
        v = _speed(ν, i, exp(t.x[1]))
        ρ = ν.weight[i] * ν.q[i] / v / exp(2t.x[1])
        for (l, slot) in enumerate(_moment_slots(L))
            y[slot] -= ρ * v^(l - 1) * ν.d[i] / 4 * y[L.iN+l-1]
        end
    end
    if L.χ != 0
        # the field of a region that is ahead by N = -δ_γ/4 in ln a
        f = DarkEnergyField(bg.cosmo, fill(t.x[1], 1, 1))
        N = -y[L.iI] / 4
        y[L.χ] = f.v[1] / bg.ℋ(t.x[1]) * N
        y[L.p] = f.w1[1] * N - f.v[1] * (ψ + 3y[L.g])
    end
    y
end

"""
Integrate one first-order mode; returns the state at every collocation point `[v, stage, step]`.
`nodes`, if given, receives F_ℓ and DF_ℓ of the massive neutrinos in the order of the slots from
`M` on, see [`_first_order_slots`](@ref).
"""
function _so_first_mode(L::HelicityLayout, k, bg, t::SecondOrderTimes; nodes=nothing, ic=:adiabatic)
    n, nt, ν = L.n, length(t.h), t.ν.nodes
    isempty(ν) == (L.mS == 0) || throw(ArgumentError("the layout and the times disagree on massive neutrinos"))
    T = _number(t)
    out = Array{T}(undef, n, 3, nt)
    M, A, U = zeros(T, 3n, 3n), zeros(T, n, n), zeros(T, n, 2, 3)
    y = _so_first_initial(L, k, bg, t, ic)
    Z = zeros(T, 3n)
    top, nν = L.lmax_N, length(ν)
    N = nν == 0 ? nothing : NodeStep(T, 0, top, nν)
    N0 = [l <= 2 ? y[L.iN+l] : zero(T) for l in 0:top]
    F0, H0 = -N0 .* ν.d' ./ 4, -N0 .* ν.e' ./ 4
    base, F, H = (zeros(SVector{3,T}, top + 1, nν) for _ in 1:3)
    for j in 1:nt
        LU = _so_factorize!(M, A, U, N, L, k, t, j)
        for p in 0:2
            Z[p*n+1:(p+1)*n] .= y
        end
        if N !== nothing
            for i in 1:nν
                base[:, i] .= (SVector(x, x, x) for x in view(F0, :, i))
                _solve_node!(view(base, :, i), N, i)
            end
            for (l, slot) in enumerate(_moment_slots(L)), p in 1:3
                Z[(p-1)*n+slot] = sum(t.ν.ρ[i, p, j] * t.ν.v[i, p, j]^(l - 1) * base[l, i][p] for i in 1:nν)
            end
        end
        _solve!(LU, Z)
        out[:, :, j] .= reshape(Z, n, 3)
        y .= @view Z[2n+1:3n]
        N === nothing && continue
        u = ntuple(r -> _at_stages(p -> dot(view(U, :, r, p), view(out, :, p, j))), 2)
        _advance_first_order_nodes!(F, H, F0, H0, base, N, u, k, t, j)
        nodes === nothing && continue
        lmax = size(nodes, 1) ÷ 2nν - 1
        for i in 1:nν, l in 0:lmax, p in 1:3
            nodes[2(i-1)*(lmax+1)+l+1, p, j] = F[l+1, i][p]
            nodes[(2i-1)*(lmax+1)+l+1, p, j] = H[l+1, i][p]
        end
    end
    out
end

"""
Ψ and Φ̇ of a first-order (or, with the quadratic parts added by the caller, second-order)
scalar state.
"""
@inline function _so_potentials(y, L::HelicityLayout, k, t::SecondOrderTimes, i, j, qψ=0.0, QTT=0.0)
    @inbounds begin
        ℋ = t.ℋ[i, j]
        E, S = L.mS == 0 ? (0.0, 0.0) : (y[L.mE], y[L.mS])
        ψ = y[L.g] - (t.ργ[i, j] * y[L.iI+2] + t.ρν[i, j] * y[L.iN+2] + S) / (5k^2) + qψ
        ρδ = t.ργ[i, j] * y[L.iI] + t.ρν[i, j] * y[L.iN] + t.ρb[i, j] * y[L.b0] + t.ρc[i, j] * y[L.c0] + E
        if L.χ != 0
            f, v = t.de, t.de.v[i, j]
            ρδ += f.ϵ * (v * y[L.p] + 3v^2 * y[L.g] + f.U1[i, j] * y[L.χ])
        end
        φ̇ = -ℋ * ψ - k^2 / (3ℋ) * y[L.g] - (ρδ + QTT) / (6ℋ)
    end
    ψ, φ̇
end

"3 × the momentum along the mode, 8πGa² Σ(ρ + P)θ/k, of all species."
_momentum_dipole(y, L::HelicityLayout, k, t::SecondOrderTimes, i, j) =
    t.ργ[i, j] * y[L.iI+1] + t.ρν[i, j] * y[L.iN+1] + t.ρb[i, j] * y[L.b1] + t.ρc[i, j] * y[L.c1] +
    (L.mJ == 0 ? 0.0 : y[L.mJ]) + (L.χ == 0 ? 0.0 : 3k * t.de.ϵ * t.de.v[i, j] * y[L.χ])

"""
    first_order_modes(bg, t; ks, lmax = 14, lmax_ν = 17, lmax_src = 9, with_δe = true, ic = :adiabatic)

First-order modes for the quadratic sources, on the collocation points of `t`.
`with_δe` adds the perturbation of the free-electron density (`perturbed_recombination`);
without it δ_e = δ_b.
"""
function first_order_modes(bg::BackgroundCache, t::SecondOrderTimes; ks, lmax=14, lmax_ν=17,
    lmax_src=9, with_δe=true, ic=:adiabatic)
    ν = t.ν.nodes
    L = HelicityLayout(0, lmax, lmax, lmax_ν; massive=!isempty(ν), field=!isempty(t.de))
    lmax_src <= min(lmax, lmax_ν) || throw(ArgumentError("lmax_src exceeds the hierarchy"))
    s = _first_order_slots(lmax_src, length(ν))
    nt = length(t.h)
    t0 = _start_time(bg, t)
    T = _number(t)
    f = Array{T}(undef, s.n, length(ks), 3, nt)
    f0 = Array{T}(undef, s.n, length(ks), 1, 1)
    function record!(o, y, k, t, i, j, δe)
        ψ, φ̇ = _so_potentials(y, L, k, t, i, j)
        o[_FO_φ], o[_FO_ψ], o[_FO_φ̇] = y[L.g], ψ, φ̇
        o[_FO_δb], o[_FO_δc], o[_FO_δe] = y[L.b0], y[L.c0], δe
        # velocity potentials: u = -k·v
        o[_FO_vb], o[_FO_vc] = -y[L.b1] / 3k, -y[L.c1] / 3k
        o[_FO_vγ] = -y[L.iI+1] / 4k
        o[_FO_ρd] = _momentum_dipole(y, L, k, t, i, j)
        o[_FO_χ], o[_FO_p] = L.χ == 0 ? (0.0, 0.0) : (y[L.χ], y[L.p])
        for l in 0:lmax_src
            o[s.I+l] = y[L.iI+l]
            o[s.E+l] = l < 2 ? 0.0 : y[L.iE+l]
            o[s.N+l] = y[L.iN+l]
        end
    end
    _with_serial_blas() do
        Threads.@threads :greedy for ik in length(ks):-1:1
            k = ks[ik]
            nodes = zeros(T, s.n - s.M + 1, 3, nt)
            Y = _so_first_mode(L, k, bg, t; nodes, ic)
            δe = with_δe ? _so_electron_density(L, Y, k, bg, t, ic) : view(Y, L.b0, :, :)
            y0 = _so_first_initial(L, k, bg, t, ic)
            record!(view(f0, :, ik, 1, 1), y0, k, t0, 1, 1, y0[L.b0])
            for i in 1:length(ν), l in 0:lmax_src
                N0 = l <= 2 ? y0[L.iN+l] : 0.0
                f0[s.M+2(i-1)*(lmax_src+1)+l, ik] = -ν.d[i] * N0 / 4
                f0[s.M+(2i-1)*(lmax_src+1)+l, ik] = -ν.e[i] * N0 / 4
            end
            for j in 1:nt, i in 1:3
                record!(view(f, :, ik, i, j), view(Y, :, i, j), k, t, i, j, δe[i, j])
                f[s.M:end, ik, i, j] .= @view nodes[:, i, j]
            end
        end
    end
    FirstOrderModes(collect(float.(ks)), lmax_src, f, f0)
end

"""
δ_e = δn_e/n_e of one first-order mode at the collocation points. The inputs of the
recombination equations are read between the points with the collocation polynomial.
"""
function _so_electron_density(L::HelicityLayout, Y, k, bg, t::SecondOrderTimes, ic=:adiabatic)
    nt = length(t.h)
    y0 = _so_first_initial(L, k, bg, t, ic)
    fb = Ω_b(bg.cosmo) / (Ω_b(bg.cosmo) + Ω_c(bg.cosmo))
    pick(y, ψ, φ̇) = (y[L.b0], k * y[L.b1] / 3, y[L.iI], ψ, φ̇, fb * y[L.b0] + (1 - fb) * y[L.c0])
    V = Array{eltype(Y)}(undef, 6, 4, nt)             # values at 0, c₁, c₂, 1 of every step
    t0 = _start_time(bg, t)
    for j in 1:nt
        V[:, 1, j] .= j == 1 ? pick(y0, _so_potentials(y0, L, k, t0, 1, 1)...) : V[:, 4, j-1]
        for i in 1:3
            y = @view Y[:, i, j]
            V[:, i+1, j] .= pick(y, _so_potentials(y, L, k, t, i, j)...)
        end
    end
    nodes = (0.0, _RADAU_C...)
    function inputs(x)
        j = clamp(searchsortedlast(t.x, x), 1, nt)
        s = (x - t.x[j]) / t.h[j]
        w = ntuple(p -> prod(q == p ? 1.0 : (s - nodes[q]) / (nodes[p] - nodes[q]) for q in 1:4), 4)
        v = ntuple(c -> sum(w[p] * V[c, p, j] for p in 1:4), 6)
        (; a=exp(x), ℋ_=bg.ℋ(x), δ_b=v[1], θ_b=v[2], δ_γ=v[3], ψ=v[4], φ̇=v[5], δ_m=v[6])
    end
    pr = _perturbed_recombination(bg.cosmo, bg.rec, k, inputs; x_early=t.x[1])
    # helium recombines before the photons that are seen today last scatter
    [t.a[i, j] * 3500 < 1 ? Y[L.b0, i, j] : pr.δ_e(t.xs[i, j]) for i in 1:3, j in 1:nt]
end

# --- triangles ----------------------------------------------------------------------------

"""
Everything about a set of triangles (k₁, k₂, k) that does not depend on time: the rotated
harmonics and the angular couplings of the quadratic sources for helicity m.

`C₋[t, l, p]`, `C₊`, `D₀` are Σ_{m₂} of (rotated wave vector)×(rotated multipole)×(coupling) for the
pairs p = 1:4 ≡ (vector leg, multipole leg) = (1,1), (2,2), (1,2), (2,1).
"""
struct TriangleSet
    k::Float64
    m::Int
    k1::Vector{Float64}
    k2::Vector{Float64}
    index1::Matrix{Int32}           # [4, t] reading rule on the first-order grid
    weight1::Matrix{Float64}
    index2::Matrix{Int32}
    weight2::Matrix{Float64}
    lmax::Int
    ξ1::Vector{Float64}             # ξ_[m]·k₁ (m ≤ 1)
    ξ2::Vector{Float64}
    ζ1::Vector{Float64}             # ξ_[0]·k₁
    ζ2::Vector{Float64}
    t11::Vector{Float64}
    t12::Vector{Float64}
    t22::Vector{Float64}
    r1::Matrix{Float64}             # [t, l+1] rotated scalar harmonics
    r2::Matrix{Float64}
    Cm::Array{Float64,3}
    Cp::Array{Float64,3}
    D0::Array{Float64,3}
    product_terms::Vector{NTuple{3,Int}}
    products::Matrix{Float64}       # [t, term], for first-order multipoles up to `lmax_product`
    # products of intensity and polarization, `(L, l₁, l₂, polarized leg, 1 for E or 2 for B)`
    spin_terms::Vector{NTuple{5,Int}}
    spin_products::Matrix{Float64}
end

"Four-point Lagrange rule that reads the first-order grid at the wavenumbers `ks`."
function _cubic_rule(kgrid, ks)
    index, weight = zeros(Int, 4, length(ks)), zeros(4, length(ks))
    for (q, k) in enumerate(ks)
        kgrid[1] * (1 - 1e-10) <= k <= kgrid[end] * (1 + 1e-10) || throw(ArgumentError(
            "k = $k lies outside the first-order grid"))
        idx, w = _lagrange(kgrid, k, Val(4))
        index[:, q] .= idx
        weight[:, q] .= w
    end
    index, weight
end

const _LEG_PAIRS = ((1, 1), (2, 2), (1, 2), (2, 1))

function TriangleSet(k::Real, m::Int, k1::AbstractVector, k2::AbstractVector, kgrid, lmax::Int;
    lmax_los::Int=0, polarized=false, lmax_product=2)
    nt = length(k1)
    i1, w1 = _cubic_rule(kgrid, k1)
    i2, w2 = _cubic_rule(kgrid, k2)
    v() = zeros(nt)
    products = lmax_los > 0 ? _product_terms(lmax_los, lmax_product, m) : NTuple{3,Int}[]
    spin_terms = lmax_los > 0 && polarized ? _spin_product_terms(lmax_los, lmax_product, m) : NTuple{5,Int}[]
    s = TriangleSet(float(k), m, collect(float.(k1)), collect(float.(k2)),
        Int32.(i1), w1, Int32.(i2), w2, lmax, v(), v(), v(), v(), v(), v(), v(),
        zeros(nt, lmax + 2), zeros(nt, lmax + 2),
        (zeros(nt, lmax + 1, 4) for _ in 1:3)..., products, zeros(nt, length(products)),
        spin_terms, zeros(nt, length(spin_terms)))
    rot = zeros(lmax + 2, 2lmax + 5, 2)
    μs = m == 0 || !isempty(products) ? (-lmax-1:lmax+1) : (-1:m+1)
    off = lmax + 3
    first_weight, weights = _product_weights(products, m)
    first_spin, spin_weights = _product_weights(spin_terms, m)
    sines1, sines2 = zeros(lmax + 1), zeros(lmax + 1)
    for q in 1:nt
        a, b = s.k1[q], s.k2[q]
        abs(a - b) <= k * (1 + 1e-12) && k <= (a + b) * (1 + 1e-12) ||
            throw(DomainError((a, b, k), "the wavenumbers do not form a triangle"))
        # cosines of the angles to k
        c1, c2, area = _triangle_angles(a, b, k)
        s11 = min(area / (2k * a)^2, 1.0)              # sin²θ₁
        s12 = s11 * a / b                              # sinθ₁ sinθ₂: a sinθ₁ = b sinθ₂
        s22 = s12 * a / b
        s1, s2 = sqrt(max(s11, 0.0)), sqrt(max(s22, 0.0))
        sines = (s11, s22, s12, s12)
        s.ζ1[q], s.ζ2[q] = a * c1, b * c2
        if m <= 1
            s.ξ1[q] = m == 0 ? a * c1 : -a * s1 / sqrt(2)
            s.ξ2[q] = m == 0 ? b * c2 : b * s2 / sqrt(2)
        end
        if m == 0
            s.t11[q], s.t22[q] = a^2 * (c1^2 - 1 / 3), b^2 * (c2^2 - 1 / 3)
            s.t12[q] = a * b * c1 * c2 - (k^2 - a^2 - b^2) / 6
        elseif m <= 2
            t = SecondOrderTriangle(a, b, k)
            s.t11[q], s.t12[q], s.t22[q] =
                _tensor_product(t, 1, 1, m), _tensor_product(t, 1, 2, m), _tensor_product(t, 2, 2, m)
        end
        # rotations without their factor sin^|μ|
        for (leg, c) in ((1, c1), (2, c2)), μ in μs, l in abs(μ):lmax+1
            rot[l+1, μ+off, leg] = _reduced_rotation(l, μ, c) * (leg == 2 && isodd(μ) ? -1 : 1)
        end
        sin_of(leg) = leg == 1 ? s1 : s2
        for l in m:lmax+1
            s.r1[q, l+1] = rot[l+1, m+off, 1] * s1^m
            s.r2[q, l+1] = rot[l+1, m+off, 2] * s2^m
        end
        for (p, (u, w)) in enumerate(_LEG_PAIRS), m2 in -1:1
            μ = m - m2
            powers = m == 0 ? (m2 == 0 ? 1.0 : sines[p]) : sin_of(u)^abs(m2) * sin_of(w)^abs(μ)
            va = rot[2, m2+off, u] * powers
            for l in m:lmax
                l >= 1 && abs(μ) <= l - 1 &&
                    (s.Cm[q, l+1, p] += va * rot[l, μ+off, w] * _Cminus(l, μ, m))
                abs(μ) <= l + 1 && (s.Cp[q, l+1, p] += va * rot[l+2, μ+off, w] * _Cplus(l, μ, m))
                abs(μ) <= l && (s.D0[q, l+1, p] += va * rot[l+1, μ+off, w] * _Dzero(l, μ, m))
            end
        end
        isempty(products) && continue
        for μ in 0:lmax
            sines1[μ+1], sines2[μ+1] = s1^μ, s2^μ
        end
        _rotated_products!(view(s.products, q, :), products, first_weight, weights, rot, off, m, sines1, sines2)
        _rotated_products!(view(s.spin_products, q, :), spin_terms, first_spin, spin_weights, rot, off, m, sines1, sines2)
    end
    s
end

"sqrt(4π/(2l+1)) Y_lm(θ, 0) / sin^|m| θ, a polynomial in cos θ."
function _reduced_rotation(l::Int, m::Int, x::Float64)
    m < 0 && return (isodd(m) ? -1 : 1) * _reduced_rotation(l, -m, x)
    # sqrt((l-m)!/(l+m)!) P_l^m, normalized on the way up
    p = 1.0
    for j in 1:m
        p *= -sqrt((2j - 1) / 2j)
    end
    prev = 0.0
    for j in m:l-1
        p, prev = ((2j + 1) * x * p - sqrt((j + m) * (j - m)) * prev) /
                  sqrt((j + 1 + m) * (j + 1 - m)), p
    end
    p
end

"Azimuthal numbers of the first factor of a product of helicity m."
_product_range(l1, l2, m) = max(-l1, m - l2):min(l1, m + l2)

"""
Angular weights of the terms (L, l₁, l₂) of a product of helicity m, for the azimuthal numbers
[`_product_range`](@ref) of the first factor; those of term `n` start at `first_weight[n]`.
"""
function _product_weights(terms, m)
    first_weight = cumsum([1; [length(_product_range(term[2], term[3], m)) for term in terms]])
    weights = zeros(first_weight[end] - 1)
    for (n, term) in enumerate(terms)
        L, l1, l2 = term
        whole = (2L + 1) * (isodd(m) ? -1.0 : 1.0) * _product_spin_weight(term)
        for (i, μ) in enumerate(_product_range(l1, l2, m))
            weights[first_weight[n]+i-1] = whole * _wigner3j(l1, l2, L, μ, m - μ, -m)
        end
    end
    first_weight, weights
end

"Phase and 3j symbol of the product of two intensities, or of intensity and polarization."
_product_spin_weight((L, l1, l2)::NTuple{3,Int}) =
    (isodd((L - l1 - l2) ÷ 2) ? -1.0 : 1.0) * _wigner3j(l1, l2, L, 0, 0, 0)
function _product_spin_weight((L, l1, l2, leg, part)::NTuple{5,Int})
    # E even and B odd in l₁+l₂+L
    phase = isodd((l1 + l2 - L + part - 1) ÷ 2) ? -1.0 : 1.0
    phase * (leg == 1 ? _wigner3j(l1, l2, L, 2, 0, -2) : _wigner3j(l1, l2, L, 0, 2, -2))
end

"The product of the two rotated harmonics of one triangle, projected on every term."
function _rotated_products!(out, terms, first_weight, weights, rot, off, m, sines1, sines2)
    for (n, term) in enumerate(terms)
        _, l1, l2 = term
        acc = 0.0
        for (i, μ) in enumerate(_product_range(l1, l2, m))
            acc += weights[first_weight[n]+i-1] * rot[l1+1, μ+off, 1] * rot[l2+1, m-μ+off, 2] *
                   sines1[abs(μ)+1] * sines2[abs(m - μ)+1]
        end
        out[n] = acc
    end
end

"Pairs of first-order multipoles that contribute to multipole L of a product, `(L, l₁, l₂)`."
_product_terms(Lmax, lmax, m) = [(L, l1, l2) for L in m:Lmax for l1 in 0:lmax for l2 in 0:lmax
                              if iseven(L + l1 + l2) && abs(l1 - l2) <= L <= l1 + l2]

"The same for a product of intensity and polarization, see [`TriangleSet`](@ref)."
_spin_product_terms(Lmax, lmax, m) =
    [(L, l1, l2, leg, isodd(L + l1 + l2) ? 2 : 1) for L in max(2, m):Lmax for l1 in 0:lmax
     for l2 in 0:lmax for leg in 1:2
     if (leg == 1 ? l1 : l2) >= 2 && abs(l1 - l2) <= L <= l1 + l2 && (m > 0 || iseven(L + l1 + l2))]

"First-order variables of both legs at one collocation point, `[t, v]`."
function _read_legs!(g1, g2, s::TriangleSet, f1::Array{<:Real,4}, f2, i, j)
    @inbounds for v in axes(f1, 1)
        for (g, f, index, weight) in ((g1, f1, s.index1, s.weight1), (g2, f2, s.index2, s.weight2))
            @simd for q in axes(g, 1)
                g[q, v] = weight[1, q] * f[v, index[1, q], i, j] + weight[2, q] * f[v, index[2, q], i, j] +
                          weight[3, q] * f[v, index[3, q], i, j] + weight[4, q] * f[v, index[4, q], i, j]
            end
        end
    end
end

"""
Quadratic part of the Einstein equations for every triangle: Q_TT, Q_ST[0] (without the
tetrad term) and Q_SS[m]. Same expressions as `_einstein_quadratic_sources`.
"""
@inline function _einstein_kernels(q, s::TriangleSet, g1, g2, ℋ)
    @inbounds begin
        k1, k2, k = s.k1[q], s.k2[q], s.k
        k1k2 = (k^2 - k1^2 - k2^2) / 2
        p1, p2, s1, s2 = g1[q, _FO_φ], g2[q, _FO_φ], g1[q, _FO_ψ], g2[q, _FO_ψ]
        d1, d2 = g1[q, _FO_φ̇], g2[q, _FO_φ̇]
        QTT = 2 * (-12s1 * s2 * ℋ^2 + p1 * p2 * (3k1k2 + 4k1^2 + 4k2^2) +
                   6ℋ * (d2 * (p1 - s1) + d1 * (p2 - s2)) - 3d1 * d2)
        t11, t12, t22 = s.t11[q], s.t12[q], s.t22[q]
        QSS = 2 * (p1 * p2 * (-3t12 - 2t11 - 2t22) - s1 * s2 * (t12 + t11 + t22) +
                   s1 * p2 * (t12 + t11) + s2 * p1 * (t12 + t22))
    end
    QTT, QSS
end

"""
Products of two first-order fields in the equations of the dark energy field: in χ′, in p′, in 8πG a²δρ, and in three times the
momentum along the mode. They follow from expanding

    P = φ′B³/N,   P′ + 2ℋP = ∇·(NB∇φ) - a²NB³U′(φ),   a²ρ = ϵ[P²/(2B⁶) + (∇φ)²/(2B²) + a²U],   a²T_0i = ϵP∂ᵢφ/B⁴

with N² = 1 + 2Ψ and B² = 1 - 2Φ.
"""
@inline function _field_products(q, s::TriangleSet, g1, g2, f::DarkEnergyField, i, j)
    @inbounds begin
        k1, k2 = s.k1[q], s.k2[q]
        k1k2 = (s.k^2 - k1^2 - k2^2) / 2
        φ1, φ2, ψ1, ψ2 = g1[q, _FO_φ], g2[q, _FO_φ], g1[q, _FO_ψ], g2[q, _FO_ψ]
        χ1, χ2, p1, p2 = g1[q, _FO_χ], g2[q, _FO_χ], g1[q, _FO_p], g2[q, _FO_p]
        v, U1, U2, U3 = f.v[i, j], f.U1[i, j], f.U2[i, j], f.U3[i, j]
        mixed = ψ1 * φ2 + ψ2 * φ1
        χ̇ = (ψ1 + 3φ1) * p2 + (ψ2 + 3φ2) * p1 + v * (-ψ1 * ψ2 + 3mixed + 15φ1 * φ2)
        ṗ = -(ψ1 - φ1) * (k2^2 + k1k2) * χ2 - (ψ2 - φ2) * (k1^2 + k1k2) * χ1 -
            U2 * (χ1 * (ψ2 - 3φ2) + χ2 * (ψ1 - 3φ1)) - U3 * χ1 * χ2 - U1 * (-ψ1 * ψ2 - 3mixed + 3φ1 * φ2)
        ρ = f.ϵ * (p1 * p2 + 6v * (φ1 * p2 + φ2 * p1) + 24v^2 * φ1 * φ2 + (U2 - k1k2) * χ1 * χ2)
        dipole = 3f.ϵ * ((p1 + 4v * φ1) * χ2 * s.ζ2[q] + (p2 + 4v * φ2) * χ1 * s.ζ1[q])
    end
    χ̇, ṗ, ρ, dipole
end

const _NO_COLLISION = zeros(0, 0)
const _NO_POLARIZED_COLLISION = zeros(0, 0, 0)

"""
    _so_sources!(S, s, L, g1, g2, t, i, j; aux)

Right-hand side of the second-order equations (dy/dτ) that is quadratic in first-order
quantities, for every triangle: `S[v, t]`. `aux[t, :]` returns the quadratic part of Ψ and
Q_TT with the products in the density of the dark energy, which are needed to rebuild the potentials from the state. `C[ℓ+1, t]`, if given, is the part of
the quadratic collision term per unit optical depth that ends at a low multipole, see
[`LineOfSightTimes`](@ref), and `CP[ℓ+1, t, 1:2]` that of the E and B modes.
"""
function _so_sources!(S::Matrix, s::TriangleSet, L::HelicityLayout, g1, g2,
    t::SecondOrderTimes, i, j; aux::Matrix, C::Matrix=_NO_COLLISION,
    CP::Array{<:Real,3}=_NO_POLARIZED_COLLISION, lmax_src=s.lmax - 1)
    fill!(S, 0.0)
    o = zero(eltype(S))
    keep, keep_P = length(C) > 0, length(CP) > 0
    m, k = s.m, s.k
    ℋ, κ̇ = t.ℋ[i, j], t.κ̇[i, j]
    ργ, ρν, ρb, ρc = t.ργ[i, j], t.ρν[i, j], t.ρb[i, j], t.ρc[i, j]
    r = ργ / ρb
    sl = _first_order_slots(s.lmax)
    r6 = sqrt(6)
    lp = max(2, m)
    @inbounds for q in eachindex(s.k1)
        k1, k2 = s.k1[q], s.k2[q]
        k1k2 = (k^2 - k1^2 - k2^2) / 2
        φ1, φ2, ψ1, ψ2 = g1[q, _FO_φ], g2[q, _FO_φ], g1[q, _FO_ψ], g2[q, _FO_ψ]
        φ̇1, φ̇2 = g1[q, _FO_φ̇], g2[q, _FO_φ̇]
        δb1, δb2, δe1, δe2 = g1[q, _FO_δb], g2[q, _FO_δb], g1[q, _FO_δe], g2[q, _FO_δe]
        vb1, vb2, vc1, vc2 = g1[q, _FO_vb], g2[q, _FO_vb], g1[q, _FO_vc], g2[q, _FO_vc]
        δc1, δc2, vγ1, vγ2 = g1[q, _FO_δc], g2[q, _FO_δc], g1[q, _FO_vγ], g2[q, _FO_vγ]
        w1, w2 = φ1 + ψ1, φ2 + ψ2
        u01, u02 = -k1 * vb1, -k2 * vb2                  # electron velocity along each leg
        ub1(l) = l == 1 ? -s.ξ1[q] * vb1 : o
        ub2(l) = l == 1 ? -s.ξ2[q] * vb2 : o
        fE1(l) = l > s.lmax || l < 0 ? o : g1[q, sl.E+l]
        fE2(l) = l > s.lmax || l < 0 ? o : g2[q, sl.E+l]

        # --- Liouville, intensity-like hierarchies (photons and neutrinos)
        for (slot, i0, top, photon) in ((sl.I, L.iI, L.lmax_I, true), (sl.N, L.iN, L.lmax_N, false))
            f1(l) = l > s.lmax || l < 0 ? o : g1[q, slot+l]
            f2(l) = l > s.lmax || l < 0 ? o : g2[q, slot+l]
            for l in m:min(top, lmax_src)
                a = l + 1
                up1, up2, dn1, dn2 = f1(l + 1), f2(l + 1), f1(l - 1), f2(l - 1)
                P11, P22, P12, P21 = s.Cp[q, a, 1], s.Cp[q, a, 2], s.Cp[q, a, 3], s.Cp[q, a, 4]
                M11, M22, M12, M21 = s.Cm[q, a, 1], s.Cm[q, a, 2], s.Cm[q, a, 3], s.Cm[q, a, 4]
                src = up2 * (P22 * k2 * w1 + P12 * k1 * (4ψ1 - (l + 2) * w1)) -
                      dn2 * (M22 * k2 * w1 + M12 * k1 * (4ψ1 + (l - 1) * w1)) +
                      up1 * (P11 * k1 * w2 + P21 * k2 * (4ψ2 - (l + 2) * w2)) -
                      dn1 * (M11 * k1 * w2 + M21 * k2 * (4ψ2 + (l - 1) * w2)) -
                      4φ̇1 * f2(l) * s.r2[q, a] - 4φ̇2 * f1(l) * s.r1[q, a]
                l == 0 && (src -= 8 * (φ1 * φ̇2 + φ2 * φ̇1))
                l == 1 && (src += 4 * (s.ξ1[q] * ψ1 * (ψ2 - φ2) + s.ξ2[q] * ψ2 * (ψ1 - φ1)))
                S[i0+l, q] = -src
            end
        end

        # --- Liouville, polarization
        for l in lp:min(L.lmax_E, lmax_src)
            a = l + 1
            dp = sqrt((l - 1) * (l + 3)) / (l + 1)
            dm = sqrt(max(0, l * l - 4)) / l
            up1, up2, dn1, dn2 = dp * fE1(l + 1), dp * fE2(l + 1), dm * fE1(l - 1), dm * fE2(l - 1)
            src = up2 * (s.Cp[q, a, 2] * k2 * w1 + s.Cp[q, a, 3] * k1 * (4ψ1 - (l + 2) * w1)) -
                  dn2 * (s.Cm[q, a, 2] * k2 * w1 + s.Cm[q, a, 3] * k1 * (4ψ1 + (l - 1) * w1)) +
                  up1 * (s.Cp[q, a, 1] * k1 * w2 + s.Cp[q, a, 4] * k2 * (4ψ2 - (l + 2) * w2)) -
                  dn1 * (s.Cm[q, a, 1] * k1 * w2 + s.Cm[q, a, 4] * k2 * (4ψ2 + (l - 1) * w2)) -
                  4φ̇1 * fE2(l) * s.r2[q, a] - 4φ̇2 * fE1(l) * s.r1[q, a]
            S[L.iE+l, q] = -src
            if L.iB > 0
                # K₀ = -D₀, so the lensing and redshift parts combine
                S[L.iB+l, q] = fE2(l) * (s.D0[q, a, 3] * k1 * (4ψ1 - w1) + s.D0[q, a, 2] * k2 * w1) +
                               fE1(l) * (s.D0[q, a, 4] * k2 * (4ψ2 - w2) + s.D0[q, a, 1] * k1 * w2)
            end
        end

        # --- Thomson scattering
        I1(l) = l > s.lmax || l < 0 ? o : g1[q, sl.I+l]
        I2(l) = l > s.lmax || l < 0 ? o : g2[q, sl.I+l]
        x1, x2 = ψ1 + δe1, ψ2 + δe2
        π1, π2 = I1(2) - r6 * fE1(2), I2(2) - r6 * fE2(2)
        c0 = (4 / 3) * k1k2 * (vb1 * (vγ2 - vb2) + vb2 * (vγ1 - vb1))
        m == 0 && (S[L.iI, q] += κ̇ * c0)
        # the monopole of V·(g - Δ) is c0 as well
        keep && (C[1, q] = 2c0)
        G1(l) = l == 0 ? I1(0) : l == 1 ? 4u01 : l == 2 ? π1 / 10 : o
        G2(l) = l == 0 ? I2(0) : l == 1 ? 4u02 : l == 2 ? π2 / 10 : o
        c1m = o
        for l in max(m, 1):min(L.lmax_I, lmax_src)
            a = l + 1
            e1 = l == 1 ? 4ub1(1) - I1(1) * s.r1[q, a] : -I1(l) * s.r1[q, a] + (l == 2) * π1 * s.r1[q, a] / 10
            e2 = l == 1 ? 4ub2(1) - I2(1) * s.r2[q, a] : -I2(l) * s.r2[q, a] + (l == 2) * π2 * s.r2[q, a] / 10
            M12, M21 = s.Cm[q, a, 3], s.Cm[q, a, 4]
            gain = l == 1 ? 3 * (M12 * u01 * I2(0) + M21 * u02 * I1(0)) - 4 * (δb1 * ub2(1) + δb2 * ub1(1)) :
                   l == 2 ? M12 * u01 * (7u02 - I2(1) / 2) + M21 * u02 * (7u01 - I1(1) / 2) :
                   l == 3 ? (M12 * u01 * π2 + M21 * u02 * π1) / 2 : o
            Cl = gain + x1 * e2 + x2 * e1 + u01 * (M12 * I2(l - 1) - s.Cp[q, a, 3] * I2(l + 1)) +
                u02 * (M21 * I1(l - 1) - s.Cp[q, a, 4] * I1(l + 1))
            S[L.iI+l, q] += κ̇ * Cl
            keep && l < size(C, 1) && (C[l+1, q] = gain +
                u01 * (M12 * G2(l - 1) - s.Cp[q, a, 3] * G2(l + 1)) +
                u02 * (M21 * G1(l - 1) - s.Cp[q, a, 4] * G1(l + 1)))
            l == 1 && (c1m = Cl)
        end
        for l in lp:min(L.lmax_E, lmax_src)
            a = l + 1
            dp = sqrt((l - 1) * (l + 3)) / (l + 1)
            dm = sqrt(max(0, l * l - 4)) / l
            e1 = -fE1(l) * s.r1[q, a] - (l == 2) * r6 / 10 * π1 * s.r1[q, a]
            e2 = -fE2(l) * s.r2[q, a] - (l == 2) * r6 / 10 * π2 * s.r2[q, a]
            M12, M21 = s.Cm[q, a, 3], s.Cm[q, a, 4]
            gain = l == 2 ? r6 / 2 * (M12 * u01 * (I2(1) - 2u02) + M21 * u02 * (I1(1) - 2u01)) :
                   l == 3 ? -r6 / 2 * dm * (M12 * u01 * π2 + M21 * u02 * π1) : o
            El = gain + x1 * e2 + x2 * e1 +
                 u01 * (dm * M12 * fE2(l - 1) - dp * s.Cp[q, a, 3] * fE2(l + 1)) +
                 u02 * (dm * M21 * fE1(l - 1) - dp * s.Cp[q, a, 4] * fE1(l + 1))
            S[L.iE+l, q] += κ̇ * El
            GE1(l) = l == 2 ? -r6 * π1 / 10 : o
            GE2(l) = l == 2 ? -r6 * π2 / 10 : o
            keep_P && l < size(CP, 1) && (CP[l+1, q, 1] = gain +
                u01 * (dm * M12 * GE2(l - 1) - dp * s.Cp[q, a, 3] * GE2(l + 1)) +
                u02 * (dm * M21 * GE1(l - 1) - dp * s.Cp[q, a, 4] * GE1(l + 1)))
            if L.iB > 0
                D12, D21 = s.D0[q, a, 3], s.D0[q, a, 4]
                bgain = l == 2 ? -r6 / 5 * (D12 * u01 * π2 + D21 * u02 * π1) : o
                Bl = bgain + D12 * u01 * fE2(l) + D21 * u02 * fE1(l)
                S[L.iB+l, q] += κ̇ * Bl
                keep_P && l < size(CP, 1) && (CP[l+1, q, 2] = bgain + D12 * u01 * GE2(l) + D21 * u02 * GE1(l))
            end
        end

        # --- baryons and cold dark matter: beta moments. The n = 2 moments of a pressureless
        # fluid are products of first-order velocities.
        if m <= 1
            for (δ1, δ2, v1, v2, i0, i1, ex) in ((δb1, δb2, vb1, vb2, L.b0, L.b1, r * κ̇),
                (δc1, δc2, vc1, vc2, L.c0, L.c1, 0.0))
                b200 = -2k1k2 * v1 * v2
                b22 = 15 * s.t12[q] * v1 * v2
                if m == 0
                    mono = 2k1k2 * (ψ1 - φ1) * v2 + k2^2 * w1 * v2 + 3φ̇1 * (δ2 + 2φ2) +
                           2k1k2 * (ψ2 - φ2) * v1 + k1^2 * w2 * v1 + 3φ̇2 * (δ1 + 2φ1)
                    S[i0, q] = mono - ℋ * b200 - ex * c0
                end
                dip = 3s.ξ1[q] * (δ2 * ψ1 - 4v1 * φ̇2 + φ2 * ψ1) +
                      3s.ξ2[q] * (δ1 * ψ2 - 4v2 * φ̇1 + φ1 * ψ2) - 3ψ1 * ψ2 * (s.ξ1[q] + s.ξ2[q])
                S[i1, q] = dip + k * ((m == 0) * b200 - _Cplus(1, m, m) * b22) - ex * c1m
            end
        end

        # --- metric. Σρ Δ₂ includes the quadratic stress of the cold species.
        if m <= 2
            QTT, QSS = _einstein_kernels(q, s, g1, g2, ℋ)
            ρ2 = 15 * s.t12[q] * (ρb * vb1 * vb2 + ρc * vc1 * vc2)
            isempty(t.de) || (ρ2 += 15 * s.t12[q] * t.de.ϵ * g1[q, _FO_χ] * g2[q, _FO_χ])
            if m == 0
                qψ = -3QSS / (2k^2) - ρ2 / (5k^2)
                if L.χ != 0
                    χ̇, ṗ, ρ, _ = _field_products(q, s, g1, g2, t.de, i, j)
                    S[L.χ, q] = χ̇ + t.de.v[i, j] * qψ
                    S[L.p, q] = ṗ - t.de.U1[i, j] * qψ
                    QTT += ρ
                end
                qφ̇ = -ℋ * qψ - QTT / (6ℋ)
                S[L.g, q] = qφ̇
                S[L.iI, q] += 4qφ̇
                S[L.iN, q] += 4qφ̇
                S[L.b0, q] += 3qφ̇
                S[L.c0, q] += 3qφ̇
                S[L.iI+1, q] += 4k * qψ
                S[L.iN+1, q] += 4k * qψ
                S[L.b1, q] += 3k * qψ
                S[L.c1, q] += 3k * qψ
                aux[q, 1], aux[q, 2] = qψ, QTT
            elseif m == 1
                qω̇ = 2sqrt(3) / (15k) * ρ2 + sqrt(3) / k * QSS
                S[L.g, q] = qω̇
                S[L.iI+1, q] -= 4qω̇
                S[L.iN+1, q] -= 4qω̇
                S[L.b1, q] -= 3qω̇
                S[L.c1, q] -= 3qω̇
                aux[q, 1], aux[q, 2] = qω̇, 0.0
            else
                S[L.gdot, q] = -2 / 15 * ρ2 - QSS
                aux[q, 1], aux[q, 2] = 0.0, 0.0
            end
        end
    end
    S
end

# --- second order -------------------------------------------------------------------------

"""
Second-order initial state deep in the radiation era and outside the horizon, for Gaussian
primordial curvature (Pettinari §5.4, with the factor two of X⁽²⁾/2). Vectors and tensors
start from zero: there are no primordial ones. Matter of the species X may have entropy of its own, ρ_X ∝ ρ_γ^{3/4}(1 + S_X) with
Gaussian S_X. It weighs nothing yet.
"""
function _so_initial!(Y, s::TriangleSet, L::HelicityLayout, g1, g2, t0::SecondOrderTimes, S, aux)
    fill!(Y, 0.0)
    L.m == 0 || return Y
    k, ℋ, τ = s.k, t0.ℋ[1], t0.τ[1]
    ργ, ρν, ρb, ρc = t0.ργ[1], t0.ρν[1], t0.ρb[1], t0.ρc[1]
    ρν += _background_density(t0.ν, 1, 1)
    fν = ρν / (ργ + ρν)
    ΩR, ΩM = (ργ + ρν) / (3ℋ^2), (ρb + ρc) / (3ℋ^2)
    sl = _first_order_slots(s.lmax)
    for q in eachindex(s.k1)
        k1, k2 = s.k1[q], s.k2[q]
        φ1, φ2, ψ1, ψ2 = g1[q, _FO_φ], g2[q, _FO_φ], g1[q, _FO_ψ], g2[q, _FO_ψ]
        v1, v2 = g1[q, _FO_vb], g2[q, _FO_vb]
        _, QSS = _einstein_kernels(q, s, g1, g2, ℋ)
        QA = -3QSS / (2k^2)
        # quadratic Liouville terms of the neutrinos, on the left-hand side
        L10, L20 = -S[L.iN+1, q] + 4k * aux[q, 1], -S[L.iN+2, q]
        I2 = 20 * s.t12[q] * v1 * v2
        QN2 = (k * τ)^2 * (8 / 3 * ψ1 * ψ2 - L10 / (3k) - L20 / (2k^2 * τ))
        QB = QA - 3 / 5 / (k * τ)^2 * ((1 - fν) * I2 + fν * QN2)
        ψ = 2 / 3 * (ψ1 * ψ2 - 2φ1 * φ2 + QB) / (1 + 4fν / 15)
        φ = (1 + 0.4fν) * ψ - QB
        I0 = -2ψ + 8ψ1 * ψ2
        δR1, δR2 = g1[q, sl.I], g2[q, sl.I]
        # 1 + δ_X = (1 + δ_R)^(3/4) (1 + S_X)
        matter(slot) = (x1 = g1[q, slot]; x2 = g2[q, slot];
            0.75 * (I0 - δR1 * δR2 / 4 + δR1 * (x2 - 0.75δR2) + δR2 * (x1 - 0.75δR1)))
        u1, u2 = -s.ζ1[q] * v1, -s.ζ2[q] * v2
        moved(slot) = u1 * g2[q, slot] + u2 * g1[q, slot]
        uδR, uδb, uδc = u1 * δR2 + u2 * δR1, moved(_FO_δb), moved(_FO_δc)
        ζ1, ζ2 = s.ζ1[q], s.ζ2[q]
        QST = 2 * (2ψ1 * ψ2 * ℋ * (ζ1 + ζ2) - 2ψ1 * φ2 * ℋ * ζ1 - 2ψ2 * φ1 * ℋ * ζ2) +
              ζ1 / k1 * g1[q, _FO_ρd] * (ψ2 + φ2) / 3 + ζ2 / k2 * g2[q, _FO_ρd] * (ψ1 + φ1) / 3
        u = (2k / ℋ * (ψ - QST / (2k * ℋ)) - (ρb * uδb + ρc * uδc) / ℋ^2 - 4ΩR * uδR) / (3ΩM + 4ΩR)
        Y[L.g, q] = φ
        Y[L.iI, q] = Y[L.iN, q] = I0
        Y[L.b0, q], Y[L.c0, q] = matter(_FO_δb), matter(_FO_δc)
        Y[L.iI+1, q] = Y[L.iN+1, q] = 4 * (u + uδR)
        Y[L.b1, q], Y[L.c1, q] = 3 * (u + uδb), 3 * (u + uδc)
        Y[L.iI+2, q] = I2
        Y[L.iN+2, q] = 2 / 3 * (k * τ)^2 * ψ + QN2
        if L.χ != 0
            # the field of a region that is ahead by N = -ln(1 + δ_γ)/4 in ln a
            f = t0.de
            N1, N2, N = -δR1 / 4, -δR2 / 4, -(I0 - δR1 * δR2) / 4
            Y[L.χ, q] = (f.v[1] * N + f.w1[1] * N1 * N2) / ℋ
            Y[L.p, q] = f.w1[1] * N + f.w2[1] * N1 * N2 - f.v[1] * (ψ + 3φ - 3 * (ψ1 * ψ2 + ψ1 * φ2 + ψ2 * φ1 + φ1 * φ2)) -
                        f.w1[1] * (N1 * (ψ2 + 3φ2) + N2 * (ψ1 + 3φ1))
        end
    end
    Y
end

"""
    _so_evolve(L, s, fo, bg, t; observe)

Integrate all triangles of `s` through all steps. `observe(j, i, Y, aux, g1, g2, C)` is called
at every collocation point with the state `Y[v, triangle]`. The second leg is read from `fo2`.
"""
function _so_evolve(observe, L::HelicityLayout, s::TriangleSet, fo::FirstOrderModes, bg,
    t::SecondOrderTimes; from=1, stop=length(t.h), lmax_src=s.lmax - 1, lmax_los=0, fo2=fo,
    CP=[_NO_POLARIZED_COLLISION for _ in 1:3])
    n, nt, ν = L.n, length(s.k1), t.ν.nodes
    slots = _first_order_slots(s.lmax, length(ν))
    T = eltype(fo.f)
    g1, g2 = [zeros(T, nt, slots.n) for _ in 1:3], [zeros(T, nt, slots.n) for _ in 1:3]
    S = [zeros(T, n, nt) for _ in 1:3]
    aux = [zeros(T, nt, 2) for _ in 1:3]
    C = [lmax_los > 0 ? zeros(T, lmax_los + 1, nt) : _NO_COLLISION for _ in 1:3]
    Z, y = zeros(T, 3n, nt), zeros(T, n, nt)
    if lmax_los > 0 && L.m > 2
        # the light that the second-order Thomson term scatters has no such helicity: only products are left
        for j in from:stop
            for i in 1:3
                _read_legs!(g1[i], g2[i], s, fo.f, fo2.f, i, j)
                _so_sources!(S[i], s, L, g1[i], g2[i], t, i, j; aux=aux[i], C=C[i], CP=CP[i], lmax_src)
                observe(j, i, view(Z, 1:n, :), aux[i], g1[i], g2[i], C[i])
            end
        end
        return
    end
    M, A, U = zeros(T, 3n, 3n), zeros(T, n, n), zeros(T, n, 2, 3)
    t0 = _start_time(bg, t)
    _read_legs!(g1[1], g2[1], s, fo.f0, fo2.f0, 1, 1)
    _so_sources!(S[1], s, L, g1[1], g2[1], t0, 1, 1; aux=aux[1], lmax_src)
    _so_initial!(y, s, L, g1[1], g2[1], t0, S[1], aux[1])
    # without a metric of this helicity the massive neutrinos have no effect
    N = L.mS == 0 ? nothing : NodeStep(T, L.m, L.lmax_N, length(ν))
    G = zeros(T, nt, L.lmax_N - L.m + 1, N === nothing ? 0 : length(ν))
    SG, base = [similar(G) for _ in 1:3], zeros(T, nt, 3, size(G, 2), size(G, 3))
    moments, u = zeros(T, 3, 3, nt), zeros(T, 2, 3, nt)
    N === nothing || _initial_nodes!(G, s, view(y, L.iN+L.m:L.iN+2, :), g1[1], g2[1], ν; slot=slots.N)
    for j in 1:stop
        for i in 1:3
            _read_legs!(g1[i], g2[i], s, fo.f, fo2.f, i, j)
            _so_sources!(S[i], s, L, g1[i], g2[i], t, i, j; aux=aux[i], C=C[i], CP=CP[i], lmax_src)
            N === nothing || _node_sources!(SG[i], s, N, g1[i], g2[i], t.ν, t.ℋ[i, j], i, j, aux[i];
                first=slots.M, lmax_src)
        end
        F = _so_factorize!(M, A, U, N, L, s.k, t, j)
        for p in 1:3
            Zp = @view Z[(p-1)*n+1:p*n, :]
            Zp .= y
            for q in 1:3
                w = t.h[j] * _RADAU_A[p, q] / t.ℋ[q, j]
                Zp .+= w .* S[q]
            end
        end
        if N !== nothing
            _nodes_without_metric!(base, moments, G, SG, N, t, j)
            for (l, slot) in enumerate(_moment_slots(L)), p in 1:3
                slot == 0 || (Z[(p-1)*n+slot, :] .= @view moments[l, p, :])
            end
        end
        _solve!(F, Z)
        if N !== nothing
            for p in 1:3
                _mul!(view(u, :, p, :), transpose(view(U, :, :, p)), view(Z, (p-1)*n+1:p*n, :))
            end
            _finish_nodes!(G, base, N, u)
        end
        for i in 1:3
            observe(j, i, view(Z, (i-1)*n+1:i*n, :), aux[i], g1[i], g2[i], C[i])
        end
        y .= @view Z[2n+1:3n, :]
    end
    nothing
end

# --- one triangle, for inspection ---------------------------------------------------------

function _so_check_start(ic)
    all(in((:adiabatic, :cdi, :bi)), ic isa NamedTuple ? keys(ic) : (ic,)) ||
        throw(ArgumentError("second order starts from :adiabatic, :cdi or :bi or a mixture like (adiabatic = 1, cdi = 0.1), not $ic"))
end

function _so_check_cosmology(c::Cosmology, rec::RecombinationSolution)
    iszero(spatial_curvature_K(c)) || throw(ArgumentError(
        "second order is formulated for flat space: with curvature the modes do not combine as k₁ + k₂ = k"))
    _dcdm_params(c) === nothing && rec.dm === nothing ||
        throw(ArgumentError("second order has photons, baryons, cold dark matter, neutrinos and dark energy"))
    any(_is_warm, get_all_species(c, MassiveNeutrinos)) && throw(ArgumentError("second order does not include warm dark matter yet"))
end

"First-order wavenumbers: logarithmic up to `dk/dlnk`, then linear."
function _so_k_grid(kmin, kmax; dk, dlnk)
    split = min(dk / dlnk, kmax)
    lo = kmin >= split ? [kmin] :
         exp.(range(log(kmin), log(split); length=ceil(Int, log(split / kmin) / dlnk) + 1))
    split >= kmax && return lo
    vcat(lo, range(lo[end], kmax; length=ceil(Int, (kmax - lo[end]) / dk) + 1)[2:end])
end

"""
    second_order_evolution(c, rec, k1, k2, k; m = 0, ...)

Evolve the second-order perturbations of one triangle **k₁ + k₂ = k** for helicity
`m` = 0 (scalar), 1 (vector) or 2 (tensor) from the radiation era to today, per unit
ℛ(k₁)ℛ(k₂) and in the expansion X = X̄ + X⁽¹⁾ + X⁽²⁾/2.

Returns a named tuple of functions of time sampled at the step ends: `a`, `τ` [Mpc], the metric
(`Φ`, `Ψ` for m = 0; `ω`, the vector potential i·ω, for m = 1; `γ` for m = 2), the
multipoles `I`, `E`, `B`, `N` as matrices `[ℓ+1, time]`, the matter moments `b0, b1, c0, c1` and,
for m = 0, `constraint`: the relative violation of the momentum constraint, an Einstein
equation the solver does not use.

`ic` is the kind of the two first-order waves, `:adiabatic`, or `:cdi` or `:bi` for entropy of the cold dark matter or the baryons. `ic = (:adiabatic, :cdi)`
gives the response to one of each, per ℛ(k₁)S(k₂).
"""
function second_order_evolution(c::Cosmology, rec::RecombinationSolution, k1::Real, k2::Real, k::Real;
    m::Int=0, lmax=14, lmax_ν=17, lmax_src=9, with_δe=true, dτ=1.5, early=0.08, τ_free=650.0,
    growth=1.02, a_start=1e-8, nq=14, ic=:adiabatic)
    _so_check_cosmology(c, rec)
    kinds = ic isa Tuple ? ic : (ic, ic)
    length(kinds) == 2 || throw(ArgumentError("ic is one kind of wave or a pair of them, not $ic"))
    foreach(_so_check_start, kinds)
    # a table that begins before the first wave does, with the usual spacing
    x_min = min(log(1e-10), log(a_start) - 3)
    bg = BackgroundCache(c, rec; x_min, n=ceil(Int, 6000 * x_min / log(1e-10)))
    # measured: from 1e-8 on the start does not matter, earlier the rounding of very long waves grows until nothing is left of them
    a_start >= 1e-8 || max(k1, k2, k) * _value(bg.η(log(a_start))) >= 1e-5 || throw(ArgumentError(
        "a_start = $a_start is too early for waves this long: rounding errors would take over. Use 1e-8, the default"))
    t = SecondOrderTimes(bg; a_start, dτ, early, τ_free, growth, nq)
    massive = !isempty(t.ν.nodes)
    # four nodes tight around each leg read it exactly at the leg itself
    ks = sort(unique(vcat([q .* [1.0, 1.0001, 1.0002, 1.0003] for q in (k1, k2)]...)))
    fo, fo2 = (first_order_modes(bg, t; ks, lmax, lmax_ν, lmax_src, with_δe, ic=kind) for kind in kinds)
    L = HelicityLayout(m, lmax, lmax, lmax_ν; massive, field=!isempty(t.de))
    s = TriangleSet(k, m, [k1], [k2], ks, lmax_src; lmax_los=massive ? 2 : 0)
    nt = length(t.h)
    T = eltype(fo.f)
    state = zeros(T, L.n, nt)
    Ψ, residual = zeros(T, nt), zeros(T, nt)
    _with_serial_blas() do
        _so_evolve(L, s, fo, bg, t; fo2) do j, i, Y, aux, g1, g2, C
            i == 3 || return
            state[:, j] .= @view Y[:, 1]
            m == 0 || return
            ψ, φ̇ = _so_potentials(view(Y, :, 1), L, k, t, i, j, aux[1, 1], aux[1, 2])
            Ψ[j] = ψ
            q1, q2 = (FirstOrderMetricSnapshot(g[1, _FO_φ], g[1, _FO_ψ], g[1, _FO_φ̇], 0.0, 0.0)
                      for g in (g1, g2))
            tri = SecondOrderTriangle(k1, k2, k)
            Q = _einstein_quadratic_sources(tri, q1, q2, t.ℋ[i, j], 0.0; a=1,
                rho_dipole1=g1[1, _FO_ρd] / 3, rho_dipole2=g2[1, _FO_ρd] / 3).QST
            dipole = _momentum_dipole(view(Y, :, 1), L, k, t, i, j)
            L.χ == 0 || (dipole += _field_products(1, s, g1, g2, t.de, i, j)[4])
            terms = (2k * φ̇, 2k * t.ℋ[i, j] * ψ, -Q, -dipole / 3)
            residual[j] = sum(terms) / maximum(abs, terms)
        end
    end
    multipoles(i0, lo, hi) = i0 == 0 && lo == 2 ? zeros(0, nt) :
                             [l < lo ? zero(T) : state[i0+l, j] for l in 0:hi, j in 1:nt]
    row(i) = i == 0 ? Float64[] : state[i, :]
    metric = m == 0 ? (; Φ=row(L.g), Ψ, constraint=residual) : m == 1 ? (; ω=row(L.g)) :
             (; γ=row(L.g), γ̇=row(L.gdot))
    (; a=t.a[3, :], τ=t.τ[3, :], metric...,
        I=multipoles(L.iI, m, lmax), E=multipoles(L.iE, max(2, m), lmax),
        B=multipoles(L.iB, max(2, m), lmax), N=multipoles(L.iN, m, lmax_ν),
        b0=row(L.b0), b1=row(L.b1), c0=row(L.c0), c1=row(L.c1),
        # density, momentum and stress multipoles of the massive neutrinos, in units of ρ̄
        M=massive ? [slot == 0 ? zero(T) : state[slot, j] / _background_density(t.ν, 3, j)
                     for slot in _moment_slots(L), j in 1:nt] : zeros(3, 0))
end

# --- line of sight ------------------------------------------------------------------------

"""
Sources of the photon intensity today.

The unknown of the line of sight is Δ̃ = ln(1 + Δ) (Huang & Vernizzi, arXiv:1212.3573): the
logarithm removes the products of the redshift with the intensity, which would otherwise have
to be followed along the whole path. Its multipoles today are

    Δ̃_ℓ(k) = (2ℓ+1) ∫dτ Σ_L S_L(k, τ) 𝒥_Lℓ(k(τ₀ - τ)),

where S contains the visibility function. Along its path a photon changes its energy by
d ln E/dτ = -d ln N/dτ + ∂(ln N - ln A)/∂τ, with N the lapse and A the scale of space, so ln N
appears at last scattering and the rest is the integrated Sachs-Wolfe effect. The integral is
then taken along the unperturbed path. Lensing and time delay, which are the displacement of
the point of emission, are not included here; `_path_effects` computes them.
Dropping the products of the potentials with the gradient of Δ in the Boltzmann equation
instead would leave half of the time delay in the source, and break the squeezed limit.

Scattering multiplies first-order fields in the same direction. With g the source of the first-order
Thomson term (multipoles 0 to 2), D = g - Δ, V the baryon velocity along the ray and δ the
perturbation of the scattering rate, these products are

    D (δ - V + D/2)   plus   V g - g²/2 and terms with even fewer multipoles.

The first one contains every multipole that has streamed there, thousands after reionization. It is a
product of two fields on the sky and is taken in this form by `_scattering_products`, without
a cut. The rest ends at L = 4 and stays in the sources. The same holds for the polarization, with
D of the polarization in front and D in place of D/2.

ln N and A are scalar functions and act on m = 0 alone. Vectors contribute -4ω̇ to the dipole and
tensors 4γ̇ to the quadrupole.

`S[L+1, column, n]` holds the sources of one wavenumber at the time nodes `n`, already
multiplied by the integration weights.
"""
struct LineOfSightTimes{T}
    steps::UnitRange{Int}
    τ::Vector{T}
    w::Matrix{T}                # integration weights ∫dτ, [stage, step]
    e::Matrix{T}                # exp(-κ)
end

function LineOfSightTimes(bg, t::SecondOrderTimes; τ_max=Inf, κ_max=30.0)
    # optical depth to today, with the collocation polynomial of every step
    κ = zeros(eltype(t.κ̇), 3, length(t.h))
    after = zero(eltype(κ))
    for j in length(t.h):-1:1
        rate = t.κ̇[:, j] ./ t.ℋ[:, j]
        full = t.h[j] * sum(_RADAU_A[3, q] * rate[q] for q in 1:3)
        for i in 1:3
            κ[i, j] = after + full - t.h[j] * sum(_RADAU_A[i, q] * rate[q] for q in 1:3)
        end
        after += full
    end
    first_step = findfirst(j -> κ[3, j] < κ_max, axes(κ, 2))
    last_step = something(findlast(j -> t.τ[3, j] <= τ_max, axes(κ, 2)), 0)
    first_step > 1 && last_step > first_step ||
        throw(ArgumentError("τ_max = $τ_max ends before the photons decouple"))
    steps = first_step:last_step
    w = [t.h[j] * _RADAU_A[3, i] / t.ℋ[i, j] for i in 1:3, j in eachindex(t.h)]
    LineOfSightTimes(steps, vec(t.τ[:, steps]), w, exp.(-κ))
end

# Derivative at c₁, c₂, c₃ of the cubic through 0, c₁, c₂, c₃ = 1.
const _RADAU_D = let c = (0.0, _RADAU_C...)
    [q == p ? sum(1 / (c[p] - c[r]) for r in 1:4 if r != p) :
     prod(c[p] - c[r] for r in 1:4 if r != p && r != q; init=1.0) /
     prod(c[q] - c[r] for r in 1:4 if r != q)
     for p in 2:4, q in 1:4]
end

"First-order sources at every node: `[L+1, ik, n]`, L = 0, 1, 2."
function _first_order_los(fo::FirstOrderModes, t::SecondOrderTimes, los::LineOfSightTimes)
    s = _first_order_slots(fo.lmax)
    S = zeros(eltype(fo.f), 3, length(fo.k), length(los.τ))
    for (jj, j) in enumerate(los.steps), ik in eachindex(fo.k)
        ψ = (fo.f[_FO_ψ, ik, 3, j-1], (fo.f[_FO_ψ, ik, i, j] for i in 1:3)...)
        k = fo.k[ik]
        for i in 1:3
            n = 3(jj - 1) + i
            f = @view fo.f[:, ik, i, j]
            w, e, κ̇ = los.w[i, j], los.e[i, j], t.κ̇[i, j]
            ψ̇ = sum(_RADAU_D[i, q] * ψ[q] for q in 1:4) * t.ℋ[i, j] / t.h[j]
            S[1, ik, n] = w * e * (κ̇ * (f[s.I] + 4f[_FO_ψ]) + 4 * (f[_FO_φ̇] + ψ̇))
            S[2, ik, n] = w * e * κ̇ * (-4k * f[_FO_vb])
            S[3, ik, n] = w * e * κ̇ * (f[s.I+2] - sqrt(6) * f[s.E+2]) / 10
        end
    end
    S
end

const _LMAX_LOS = 4

"Subtracts g₁g₂ from the sources, with g the source of the first-order Thomson term."
function _subtract_gains!(S, s::TriangleSet, gain1, gain2, factor)
    for (a, (L, l1, l2)) in enumerate(s.product_terms)
        @inbounds @simd for q in axes(S, 1)
            S[q, L+1] -= factor * s.products[q, a] * gain1[q, l1+1] * gain2[q, l2+1]
        end
    end
end

"Second-order sources of every triangle of `s`: `[t, L+1, n]`, L = 0 … 4."
function _second_order_los(L::HelicityLayout, s::TriangleSet, fo::FirstOrderModes, bg,
    t::SecondOrderTimes, los::LineOfSightTimes; lmax_los=_LMAX_LOS)
    m = L.m
    nt, k, r6 = length(s.k1), s.k, sqrt(6)
    T = eltype(fo.f)
    S = zeros(T, nt, lmax_los + 1, length(los.τ))
    sl = _first_order_slots(s.lmax)
    P = zeros(T, 4, nt)              # logarithm of the lapse, for its time derivative
    gain1, gain2 = zeros(T, nt, 3), zeros(T, nt, 3)        # sources of the first-order Thomson term
    j0 = first(los.steps)
    _so_evolve(L, s, fo, bg, t; from=j0, stop=last(los.steps), lmax_los) do j, i, Y, aux, g1, g2, C
        j >= j0 - 1 || return
        j == j0 - 1 && i < 3 && return
        i == 1 && (P[1, :] .= @view P[4, :])
        w, e, κ̇ = los.w[i, j], los.e[i, j], t.κ̇[i, j]
        n = 3(j - j0) + i
        @inbounds for q in 1:nt
            y = view(Y, :, q)
            if m == 0
                ψ, φ̇ = _so_potentials(y, L, k, t, i, j, aux[q, 1], aux[q, 2])
                φ1, φ2, ψ1, ψ2 = g1[q, _FO_φ], g2[q, _FO_φ], g1[q, _FO_ψ], g2[q, _FO_ψ]
                p = ψ - 2ψ1 * ψ2                     # ln of the lapse
                P[i+1, q] = p
            end
            j >= j0 || continue
            if m == 0
                S[q, 1, n] = w * e * (κ̇ * (y[L.iI] + C[1, q] + 4p) +
                                      4φ̇ + 8 * (φ1 * g2[q, _FO_φ̇] + φ2 * g1[q, _FO_φ̇]))
            elseif m == 1
                # the lapse is a scalar function, so its gradient along k has no vector part
                ω̇ = -2t.ℋ[i, j] * y[L.g] + aux[q, 1] +
                     2sqrt(3) / (15k) * (t.ργ[i, j] * y[L.iI+2] + t.ρν[i, j] * y[L.iN+2] +
                                         (L.mS == 0 ? 0.0 : y[L.mS]))
                S[q, 2, n] = -4w * e * ω̇
            elseif m == 2
                S[q, 3, n] = 4w * e * y[L.gdot]
            end
            m <= 1 && (S[q, 2, n] += w * e * κ̇ * (4 / 3 * y[L.b1] + C[2, q]))
            m <= 2 && (S[q, 3, n] += w * e * κ̇ * ((y[L.iI+2] - r6 * y[L.iE+2]) / 10 + C[3, q]))
            for l in max(3, m):lmax_los
                S[q, l+1, n] = w * e * κ̇ * C[l+1, q]
            end
            gain1[q, 1], gain2[q, 1] = g1[q, sl.I], g2[q, sl.I]
            gain1[q, 2], gain2[q, 2] = -4s.k1[q] * g1[q, _FO_vb], -4s.k2[q] * g2[q, _FO_vb]
            gain1[q, 3] = (g1[q, sl.I+2] - r6 * g1[q, sl.E+2]) / 10
            gain2[q, 3] = (g2[q, sl.I+2] - r6 * g2[q, sl.E+2]) / 10
        end
        j >= j0 && _subtract_gains!(view(S, :, :, n), s, gain1, gain2, w * e * κ̇)
        if m == 0 && i == 3 && j >= j0
            c = t.ℋ[:, j] ./ t.h[j]
            for q in 1:nt, p in 1:3
                Ṗ = c[p] * (_RADAU_D[p, 1] * P[1, q] + _RADAU_D[p, 2] * P[2, q] +
                            _RADAU_D[p, 3] * P[3, q] + _RADAU_D[p, 4] * P[4, q])
                S[q, 1, 3(j-j0)+p] += 4 * los.w[p, j] * los.e[p, j] * Ṗ
            end
        end
    end
    S
end

# --- projection ---------------------------------------------------------------------------

"All spherical Bessel functions j_0 … j_L of one argument, into `out[1:L+1]`."
function _spherical_bessels!(out, x::Dual)
    x0 = ForwardDiff.value(x)
    j = zeros(typeof(x0), length(out) + 1)
    _spherical_bessels!(j, x0)
    @inbounds for i in eachindex(out)
        # j′_l = l/x j_l - j_{l+1}
        slope = i == 1 ? -j[2] : iszero(x0) ? (i == 2) / 3 * one(x0) : (i - 1) / x0 * j[i] - j[i+1]
        out[i] = typeof(x)(j[i], slope * ForwardDiff.partials(x))
    end
    out
end
function _spherical_bessels!(out, x::Float64)
    L = length(out) - 1
    if x < 1e-8
        fill!(out, 0.0)
        out[1] = 1.0
        L >= 1 && (out[2] = x / 3)
        return out
    end
    j0 = sin(x) / x
    j1 = x < 1e-2 ? x / 3 * (1 - x^2 / 10 * (1 - x^2 / 28)) : (j0 - cos(x)) / x
    out[1] = j0
    L == 0 && return out
    if x > L
        # upward recurrence is stable as long as ℓ < x
        out[2] = j1
        for l in 1:L-1
            out[l+2] = (2l + 1) / x * out[l+1] - out[l]
        end
        return out
    end
    # ratio j_{L+1}/j_L from the continued fraction, then downward (Miller)
    f, c, d = 1e-300, 1e-300, 0.0
    l = L
    while true
        l += 1
        b = (2l + 1) / x
        a = l == L + 1 ? 1.0 : -1.0
        d = b + a * d
        d = abs(d) < 1e-300 ? 1e-300 : d
        c = b + a / c
        c = abs(c) < 1e-300 ? 1e-300 : c
        d = 1 / d
        δ = c * d
        f *= δ
        abs(δ - 1) < 1e-15 && break
    end
    hi, lo = f * 1e-280, 1e-280               # j_{L+1}, j_L up to a common factor
    out[L+1] = lo
    for l in L:-1:1
        hi, lo = lo, (2l + 1) / x * lo - hi
        out[l] = lo
        if abs(lo) > 1e200
            out[l:L+1] .*= 1e-250
            hi, lo = hi * 1e-250, lo * 1e-250
        end
    end
    # normalize on the larger of j₀ and j₁, which never vanish together
    out .*= abs(j0) > abs(j1) ? j0 / out[1] : j1 / out[2]
    out
end

"""
Coefficients c[L+1][s+L+1] of 𝒥_Lℓ(x) = Σ_s c_s j_{ℓ+s}(x), the projection of a source of
multipole L onto ℓ: 𝒥_L = i^L P_L(-i d/dx) j_ℓ(x), so 𝒥₀ = j_ℓ, 𝒥₁ = j_ℓ′, 𝒥₂ = (3j_ℓ″ + j_ℓ)/2.
"""
function _projection_coefficients(Lmax, ℓ)
    c = [zeros(2L + 1) for L in 0:Lmax]
    c[1][1] = 1.0
    for L in 0:Lmax-1
        new = c[L+2]
        for s in -L:L
            l = ℓ + s
            l < 0 && continue
            v = c[L+1][s+L+1] * (2L + 1) / (L + 1) / (2l + 1)
            new[s-1+L+2] += v * l
            new[s+1+L+2] -= v * (l + 1)
        end
        L >= 1 && for s in -(L - 1):(L-1)
            new[s+L+2] += L / (L + 1) * c[L][s+L]
        end
    end
    c
end

"The same for sources of helicity m."
function _projection_coefficients(Lmax, ℓ, m)
    m == 0 && return _projection_coefficients(Lmax, ℓ)
    c = [zeros(2L + 1) for L in 0:Lmax]
    for L in m:Lmax
        m <= ℓ || continue
        row = view(_plane_wave_coefficients(ℓ, L), m + 1, :)
        for (n, l) in enumerate(abs(ℓ - L):2:ℓ+L)
            c[L+1][l-ℓ+L+1] = row[n]
        end
    end
    c
end

"""
The same for polarization: E onto E (`odd = false`, l+ℓ+L even) or B onto E (`odd = true`; E onto
B is minus that). The 3j symbol with zeros is replaced by one with (s, -s), s = `spin`.
"""
function _polarized_projection_coefficients(Lmax, ℓ, m; odd=false, spin=2)
    c = [zeros(2L + 1) for L in 0:Lmax]
    for L in max(spin, m):Lmax
        max(spin, m) <= ℓ || continue
        top = min(ℓ, L)
        diagonal = [L * (L + 1.0) - 2.0 * M^2 for M in -top:top]
        off = [sqrt(float((ℓ + M) * (ℓ - M + 1)) * float((L + M) * (L - M + 1))) for M in -top+1:top]
        V = eigen(SymTridiagonal(diagonal, off)).vectors
        for (n, l) in enumerate(abs(ℓ - L):ℓ+L)
            isodd(l + ℓ + L) == odd || continue
            phase = isodd((L - ℓ + l - odd) ÷ 2 + m + spin) ? -1.0 : 1.0
            c[L+1][l-ℓ+L+1] = phase * V[top+1+spin, n] * V[top+1+m, n]
        end
    end
    c
end

"`[iq, L+1, n, iℓ]`: 𝒥_Lℓ(q(τ₀ - τ_n)) for helicity m."
_projection_table(ℓs, Lmax, qs, distance, m=0) =
    _projection_table([_projection_coefficients(Lmax, ℓ, m) for ℓ in ℓs], ℓs, Lmax, qs, distance)

"The same onto E for the sources (E, B), one after the other in the second index, with the sign of E."
_polarized_projection_table(ℓs, Lmax, qs, distance, m) =
    -hcat((_projection_table([_polarized_projection_coefficients(Lmax, ℓ, m; odd) for ℓ in ℓs],
        ℓs, Lmax, qs, distance) for odd in (false, true))...)

function _projection_table(coefficients::Vector{Vector{Vector{Float64}}}, ℓs, Lmax, qs, distance)
    T = eltype(distance)
    out = zeros(T, length(qs), Lmax + 1, length(distance), length(ℓs))
    top = maximum(ℓs) + Lmax
    Threads.@threads for n in eachindex(distance)
        j = zeros(T, top + 1)
        for (iq, q) in enumerate(qs)
            _spherical_bessels!(j, q * distance[n])
            for (iℓ, ℓ) in enumerate(ℓs), L in 0:Lmax
                c = coefficients[iℓ][L+1]
                acc = zero(T)
                for s in max(-L, -ℓ):L
                    acc += c[s+L+1] * j[ℓ+s+1]
                end
                out[iq, L+1, n, iℓ] = acc
            end
        end
    end
    out
end

"""
Wavenumbers for the projection integrals and their weights ∫dq: spacing `dq`, shrinking in
proportion to q below `q0`. The trapezoidal rule converges exponentially here, because the
integrands are smooth in the index and vanish at both ends.
"""
function _projection_q(qmin, qmax; dq, q0)
    qs, ws = Float64[], Float64[]
    # du = dq (q + q0)/(q·step): q + q0 ln q = step·u
    F(q) = q + q0 * log(q)
    n = ceil(Int, (F(qmax) - F(qmin)) / dq)
    step = (F(qmax) - F(qmin)) / n
    q = qmin
    for i in 0:n
        target = F(qmin) + i * step
        for _ in 1:60
            Δ = (F(q) - target) / (1 + q0 / q)
            q = max(q - Δ, q / 3)
            abs(Δ) < 1e-14q && break
        end
        push!(qs, q)
        push!(ws, step * q / (q + q0) * (i in (0, n) ? 0.5 : 1.0))
    end
    qs, ws
end

"""
Second-order sources of the polarization of every triangle: E and B, each `[t, L+1, n]`.

The unknown is P/(1 + Δ), which has no products of the redshift with P. Its products are split as for
the intensity; -[g_P g_I] is left here, g being the gain of the first-order Thomson terms and
[XY] = X₁Y₂ + X₂Y₁.
"""
function _second_order_los_polarized(L::HelicityLayout, s::TriangleSet, fo::FirstOrderModes, bg,
    t::SecondOrderTimes, los::LineOfSightTimes; lmax_los=_LMAX_LOS)
    nt, r6, sl = length(s.k1), sqrt(6), _first_order_slots(s.lmax)
    T = eltype(fo.f)
    S = zeros(T, nt, lmax_los + 1, length(los.τ), 2)
    CP = [zeros(T, lmax_los + 1, nt, 2) for _ in 1:3]
    j0 = first(los.steps)
    gI, gE = [zeros(T, nt, 3) for _ in 1:2], [zeros(T, nt) for _ in 1:2]
    _so_evolve(L, s, fo, bg, t; from=j0, stop=last(los.steps), lmax_los, CP) do j, i, Y, aux, g1, g2, C
        j >= j0 || return
        factor = los.w[i, j] * los.e[i, j] * t.κ̇[i, j]
        n = 3(j - j0) + i
        for (leg, g, kleg) in ((1, g1, s.k1), (2, g2, s.k2)), q in 1:nt
            Π = (g[q, sl.I+2] - r6 * g[q, sl.E+2]) / 10
            gI[leg][q, 1], gI[leg][q, 2], gI[leg][q, 3] = g[q, sl.I], -4kleg[q] * g[q, _FO_vb], Π
            gE[leg][q] = -r6 * Π
        end
        for part in 1:(L.iB > 0 ? 2 : 1), l in max(2, L.m):lmax_los, q in 1:nt
            S[q, l+1, n, part] = factor * CP[i][l+1, q, part]
        end
        if L.m <= 2
            for q in 1:nt
                S[q, 3, n, 1] -= factor * r6 / 10 * (Y[L.iI+2, q] - r6 * Y[L.iE+2, q])
            end
        end
        for (a, (l, l1, l2, leg, part)) in enumerate(s.spin_terms)
            (leg == 1 ? l1 : l2) == 2 || continue
            li = leg == 1 ? l2 : l1
            @inbounds @simd for q in 1:nt
                S[q, l+1, n, part] -= factor * s.spin_products[q, a] * gE[leg][q] * gI[3-leg][q, li+1]
            end
        end
    end
    view(S, :, :, :, 1), view(S, :, :, :, 2)
end

"""
    IntrinsicBispectrum

Result of [`intrinsic_bispectrum`](@ref). Fields are numbered 1 = T, 2 = E; without polarization
there is only T. `Cℓ[ℓ-1]` is the first-order temperature spectrum in units of (ΔT/T)² and
`spectra[ℓ-1, X, Y]` all of them. `legs[X, Y, Z][i₁, ℓ₂-1, i₃]` is the contribution in which the
multipole `ℓs[i₃]` of field Z is second order, with X at `ℓs[i₁]` and Y at ℓ₂, which takes every value.
It is stored for even ℓ₁+ℓ₂+ℓ₃ inside the triangle; exchanging the first-order multipoles and their
fields leaves it unchanged only as far as the calculation is accurate. `scattering`, `[X, Y, Z][ℓ-1, ℓ′-1]`,
holds the scattering of light that arrives from afar, see `_scattering_products`. `delay`, `lensing` and `turn`
(in the same form) hold the effects of the potentials along the line of sight, see
`_path_effects`. The local shape is kept as its separable factors `α[X]`, `β[X]`, `[r, ℓ-1]`.

[`reduced_bispectrum`](@ref) evaluates both shapes at any triple.
"""
struct IntrinsicBispectrum{T}
    ℓs::Vector{Int}
    ℓmax::Int
    Cℓ::Vector{T}
    spectra::Array{T,3}
    legs::Array{Array{T,3},3}
    scattering::Array{Matrix{T},3}
    delay::Array{Matrix{T},3}
    lensing::Array{Matrix{T},3}
    turn::Array{Matrix{T},3}
    α::Vector{Matrix{T}}
    β::Vector{Matrix{T}}
    index::Matrix{Int}          # interpolation in the nodes, for ℓ = 2 … ℓmax
    weight::Matrix{Float64}
    scale::Matrix{T}            # smooth size of each field relative to T, `[ℓ-1, X]`
end

# --- exact angular projection of a kernel K(k₁, k₂, k₃) -------------------------------------

"""
Coefficients of the projection of P_L(k̂·q̂) onto a plane wave seen at multipole ℓ,

    𝒬_ℓLM(x) = i^(L-ℓ) ½∫dμ P̂_ℓM P̂_LM e^(ixμ) = Σ_l c[M+1, (l - |ℓ-L|)÷2 + 1] j_l(x),

with l = |ℓ-L|, |ℓ-L|+2, …, ℓ+L and P̂_ℓM = [(ℓ-M)!/(ℓ+M)!]^½ P_ℓ^M. For a wave of helicity m > 0 the
P̂_ℓM become the rotation matrices d^ℓ_Mm, and the coefficients are those of m and -m together,
which leaves the same l. With M in place of m and 0 in place of M this is also the projection of
a source of multipole L onto ℓ. The products of two 3j
symbols they contain are products of components of the eigenvectors of (J₁+J₂)² in the basis
|M, -M⟩, a small symmetric tridiagonal matrix, which gives them to rounding accuracy.
"""
function _plane_wave_coefficients(ℓ::Int, L::Int, m::Int=0)
    top = min(ℓ, L)
    diagonal = [L * (L + 1.0) - 2.0 * M^2 for M in -top:top]
    off = [sqrt(float((ℓ + M) * (ℓ - M + 1)) * float((L + M) * (L - M + 1))) for M in -top+1:top]
    # eigenvalues l(l+1) - ℓ(ℓ+1), ascending in l
    V = top == 0 ? ones(1, 1) : eigen(SymTridiagonal(diagonal, off)).vectors
    c = zeros(top + 1, top + 1)
    m > top && return c
    for (n, l) in enumerate(abs(ℓ - L):2:ℓ+L), M in 0:top
        v = @view V[:, 2n-1]
        phase = isodd((L - ℓ + l) ÷ 2 + M + m) ? -1.0 : 1.0
        c[M+1, n] = (m == 0 ? 1 : 2) * phase * v[top+1+m] * v[top+1+M]
    end
    c
end

"""
`(ℓ₁ ℓ₂ ℓ₃; M 0 -M)/(ℓ₁ ℓ₂ ℓ₃; 0 0 0)` for M = 0 … `top` and even ℓ₁+ℓ₂+ℓ₃, from the recursion that
(J₁+J₃)² = J₂² gives. Where M is classically allowed the symbol oscillates and the recursion runs
upward; beyond, the symbol falls off and only the downward recursion is stable.
"""
function _wigner3j_ratio!(ρ, ℓ1, ℓ2, ℓ3)
    top = length(ρ) - 1
    fill!(ρ, 0.0)
    ρ[1] = 1.0
    e = ℓ2 * (ℓ2 + 1.0) - ℓ1 * (ℓ1 + 1.0) - ℓ3 * (ℓ3 + 1.0)
    C(M) = sqrt(float((ℓ1 + M) * (ℓ1 - M + 1)) * float((ℓ3 + M) * (ℓ3 - M + 1)))
    last_M = min(ℓ1, ℓ3)
    limit = min(top, last_M)
    # smallest M₀ such that every M ≥ M₀ is forbidden
    M0 = last_M + 1
    while M0 > 1 && abs(e + 2.0 * (M0 - 1)^2) > C(M0 - 1) + (M0 <= last_M ? C(M0) : 0.0)
        M0 -= 1
    end
    limit >= 1 && 1 < M0 && (ρ[2] = e / 2C(1))
    for M in 1:min(limit, M0 - 1)-1
        ρ[M+2] = ((e + 2.0 * M^2) * ρ[M+1] - C(M) * ρ[M]) / C(M + 1)
    end
    if M0 <= limit
        # ratios ρ_M/ρ_{M-1} from the top
        q = 0.0
        ratio = zeros(limit)
        for M in last_M:-1:M0
            q = C(M) / (e + 2.0 * M^2 - (M < last_M ? C(M + 1) * q : 0.0))
            M <= limit && (ratio[M] = q)
        end
        for M in M0:limit
            ρ[M+1] = ρ[M] * ratio[M]
        end
    end
    ρ
end

"Highest multipole of k̂₁·k̂₃ kept for a pair of wavenumbers: the kernel varies on the scale 1/D."
_angular_order(k1, k3, D, base) = base + ceil(Int, D * min(k1, k3))

"""
    _project_kernel(kernel, ks, ℓs, ...)

Reduced bispectrum of one second-order leg,

    b₃[ℓ₁, ℓ₂, ℓ₃] = (2/π)³ ∫r²dr ∫k₁²dk₁ g_ℓ₁(k₁) ∫k₂²dk₂ g_ℓ₂(k₂) ∫k₃²dk₃ j j j T_ℓ₃(k₁, k₂, k₃),

    T_ℓ₃ = ¼ Σ_L ∫dτ S_L(k₁, k₂, k₃; τ) 𝒥_Lℓ₃(k₃(τ₀-τ)),

with g = P·Θ. `kernel(k₃, k₁s, k₂s)` returns S with its time weights, `[triangle, L+1, n]`.

Written like this, the integral over k₂ runs outside the triangle |k₁-k₃| ≤ k₂ ≤ k₁+k₃, where
T does not exist. It is therefore expanded in the angle, S = Σ_λ s_λ(k₁, k₃) P_λ(k̂₁·k̂₃), which
needs true triangles only. Each P_λ separates by the addition theorem; with r along the polar
axis the three legs carry helicities (M, 0, -M), so that

    b₃ = (2/π)³ Σ_M (-1)^M ρ_M ∫r²dr β_ℓ₂(r) Σ_λ ∫∫ g_ℓ₁ 𝒬_ℓ₁λM(k₁r) s_λ 𝒬_ℓ₃λM(k₃r) …,

ρ_M being a ratio of 3j symbols. This is exact; what is truncated is the sum over λ.
For helicity m > 0 the P_λ become P̂_λm and the leg ℓ₃ carries rotation matrices d_Mm; the result
is the sum of m and -m, which contribute equally.
"""
function _project_kernel(kernel, ks, ℓs, qs, wq, basis, g::Matrix{<:Real}, distance, rs, wr;
    lmax_los, m=0, kws...)
    only(_project_kernel(kernel, ks, ℓs, qs, wq, basis, [g],
        _projection_table(ℓs, lmax_los, qs, distance, m), rs, wr; m, kws...))
end

# `gs[X]` are the first-order legs of field X; the result is a matrix over the fields of ℓ₁ and ℓ₂.
# `table[q, L, n, ℓ₃]` projects the L-th source of the kernel.
function _project_kernel(kernel, ks, ℓs, qs, wq, basis, gs::Vector{<:Matrix}, table, rs, wr;
    D, base, block=48, m=0)
    nk, nℓ, nr = length(ks), length(ℓs), length(rs)
    all(n -> any(!iszero, view(basis, :, n)), 1:nk) || throw(ArgumentError(
        "the projection integrals step over some of the wavenumbers: lower dq"))
    support = [findfirst(!iszero, view(basis, :, n)):findlast(!iszero, view(basis, :, n)) for n in 1:nk]
    λmax = _angular_order(ks[end], ks[end], D, base)
    fields, n2 = eachindex(gs), size(gs[1], 2)
    T = promote_type(eltype(gs[1]), eltype(table))
    top = max(n2 + 1, last(ℓs) + λmax)
    first_order, coefficients = (Matrix{Matrix{Float64}}(undef, λmax + 1, nℓ) for _ in 1:2)
    Threads.@threads for iℓ in 1:nℓ
        for λ in 0:λmax
            first_order[λ+1, iℓ] = _plane_wave_coefficients(ℓs[iℓ], λ)
            coefficients[λ+1, iℓ] = m == 0 ? first_order[λ+1, iℓ] : _plane_wave_coefficients(ℓs[iℓ], λ, m)
        end
    end
    measure = wq .* qs .^ 2
    β = [zeros(eltype(gs[1]), nr, n2) for _ in fields]
    # first-order leg ℓ₁ with angular factor (λ, M): legs[λ+1][n - n_λ + 1, r, M+1, ℓ₁], for the
    # nodes n ≥ n_λ whose angular order reaches λ
    first_node = [findfirst(k -> _angular_order(k, ks[end], D, base) >= λ, ks) for λ in 0:λmax]
    rules = Dict(N => _legendre_rule(N, m) for N in base+1:λmax+1)
    # the source summed over time and L on the leg ℓ₃: [n₃][λ+1][n₁ - first + 1, q, ℓ₃], q in support[n₃]
    projected = Vector{Vector{Array{eltype(table),3}}}(undef, nk)
    _with_serial_blas() do
        # the kernel, one k₃ at a time: Legendre moments, then the line of sight
        Threads.@threads :greedy for n3 in nk:-1:1
            k3 = ks[n3]
            orders = [_angular_order(k1, k3, D, base) for k1 in ks]
            k1s, k2s, first_column = Float64[], Float64[], Int[]
            for (n1, k1) in enumerate(ks)
                push!(first_column, length(k1s) + 1)
                for μ in rules[orders[n1]+1].μ
                    push!(k1s, k1)
                    # k₂² = k₁² + k₃² - 2k₁k₃μ without cancellation
                    push!(k2s, sqrt((k1 - k3)^2 + 2k1 * k3 * (1 - μ)))
                end
            end
            use = support[n3]
            # the kernel has a part ∝ 1/k₃² (inverse Laplacians): interpolate k₃² × kernel
            scale = measure[use] .* basis[use, n3] .* (k3 ./ qs[use]) .^ 2
            first_row = [findfirst(>=(λ), orders) for λ in 0:maximum(orders)]
            moments = Matrix{T}[]                                            # [λ+1][n₁ - first + 1, (L, n)]
            # about 800 triangles at a time: all of them together would be the largest array of the calculation
            group = first_column .÷ 800
            for n1s in (searchsorted(group, g) for g in unique(group))
                part = first_column[first(n1s)]:first_column[last(n1s)]+orders[last(n1s)]
                flat = reshape(kernel(k3, k1s[part], k2s[part]), length(part), :)
                isempty(moments) && append!(moments, zeros(T, nk - n + 1, size(flat, 2)) for n in first_row)
                for n1 in n1s
                    cols = (first_column[n1]:first_column[n1]+orders[n1]) .- (first(part) - 1)
                    for λ in 0:orders[n1]
                        _mul!(view(moments[λ+1], n1 - first_row[λ+1] + 1, :), view(flat, cols, :)',
                            view(rules[orders[n1]+1].moments, :, λ + 1), 0.25, 0.0)
                    end
                end
            end
            projected[n3] = [zeros(eltype(table), size(moment, 1), length(use), nℓ) for moment in moments]
            for l3 in 1:nℓ
                left = scale .* reshape(view(table, use, :, :, l3), length(use), :)    # a copy, for BLAS
                for (moment, out) in zip(moments, projected[n3])
                    _mul!(view(out, :, :, l3), moment, left')
                end
            end
        end
    end
    # one block of distances at a time
    A = [zeros(T, nℓ, nr, λmax + 1, nℓ) for _ in fields]       # [ℓ₁, r, M+1, ℓ₃]
    jr = Array{Float64}(undef, length(qs), min(block, nr), top + 1)      # j_l(q r)
    for start in 1:block:nr
        now = start:min(start + block - 1, nr)
        nb = length(now)
        Threads.@threads for iq in eachindex(qs)
            j = zeros(top + 1)
            for (b, r) in enumerate(now)
                _spherical_bessels!(j, qs[iq] * rs[r])
                jr[iq, b, :] .= j
            end
        end
        J(l) = view(jr, :, 1:nb, l + 1)
        _with_serial_blas() do
            Threads.@threads for i2 in 1:n2
                for X in fields
                    _mul!(view(β[X], now, i2), J(i2 + 1)', measure .* view(gs[X], :, i2))
                end
            end
            legs = [[zeros(eltype(gs[1]), nk - first_node[λ+1] + 1, nb, λ + 1, nℓ) for λ in 0:λmax] for _ in fields]
            Threads.@threads :greedy for iℓ in 1:nℓ
                ℓ = ℓs[iℓ]
                for X in fields
                    weighted = basis .* (measure .* view(gs[X], :, ℓ - 1))
                    onto = Dict(l => _mul(weighted', J(l)) for l in max(0, ℓ - λmax):ℓ+λmax)
                    for λ in 0:λmax
                        c, n0 = first_order[λ+1, iℓ], first_node[λ+1]
                        for (i, l) in enumerate(abs(ℓ - λ):2:ℓ+λ), M in 0:min(ℓ, λ)
                            view(legs[X][λ+1], :, :, M + 1, iℓ) .+= c[M+1, i] .* view(onto[l], n0:nk, :)
                        end
                    end
                end
            end
            Threads.@threads :greedy for l3 in 1:nℓ
                _second_order_leg!([view(A[X], :, now, :, l3) for X in fields], legs, projected,
                    coefficients, support, ℓs, l3, J)
            end
        end
    end
    b3 = [zeros(T, nℓ, n2, nℓ) for _ in fields, _ in fields]
    for X in fields
        β[X] .*= wr .* rs .^ 2
    end
    _with_serial_blas() do
        Threads.@threads :greedy for l3 in 1:nℓ
            ρ = zeros(λmax + 1)
            AM = [_mul(view(A[X], :, :, M + 1, l3), β[Y]) for M in 0:λmax, X in fields, Y in fields]   # [ℓ₁, ℓ₂]
            for i2 in 1:n2, l1 in 1:nℓ
                a, b, d = ℓs[l1], i2 + 1, ℓs[l3]
                (abs(a - d) <= b <= a + d && iseven(a + b + d)) || continue
                _wigner3j_ratio!(ρ, a, b, d)
                for X in fields, Y in fields
                    acc = AM[1, X, Y][l1, i2]
                    for M in 1:λmax
                        acc += (isodd(M) ? -2 : 2) * ρ[M+1] * AM[M+1, X, Y][l1, i2]
                    end
                    b3[X, Y][l1, i2, l3] = (2 / π)^3 * acc
                end
            end
        end
    end
    b3
end

"Second-order leg `ℓs[l3]` times every first-order leg ℓ₁, summed over λ: `A[X][ℓ₁, r, M+1]` for field X."
function _second_order_leg!(A, legs, projected, coefficients, support, ℓs, l3, J)
    ℓ, λmax, nr = ℓs[l3], length(legs[1]) - 1, size(A[1], 2)
    # W[λ+1][n₁ - first + 1, r, (l - |ℓ-λ|)÷2 + 1]
    W = [zeros(eltype(projected[1][1]), size(legs[1][λ+1], 1), nr, min(ℓ, λ) + 1) for λ in 0:λmax]
    for n3 in eachindex(projected)
        use = support[n3]
        for λ in 0:length(projected[n3])-1
            sq = view(projected[n3][λ+1], :, :, l3)                # [n₁, q]
            rows = size(W[λ+1], 1)-size(sq, 1)+1:size(W[λ+1], 1)
            for (i, l) in enumerate(abs(ℓ - λ):2:ℓ+λ)
                _mul!(view(W[λ+1], rows, :, i), sq, view(J(l), use, :), 1.0, 1.0)
            end
        end
    end
    for λ in 0:λmax
        c, w = coefficients[λ+1, l3], W[λ+1]
        V = zeros(eltype(w), size(w, 1), nr)
        for M in 0:min(ℓ, λ)
            fill!(V, 0.0)
            for i in axes(w, 3)
                V .+= c[M+1, i] .* view(w, :, :, i)
            end
            for X in eachindex(A), l1 in axes(A[X], 1)
                ℓs[l1] >= M || continue
                _add_leg!(view(A[X], l1, :, M + 1), view(legs[X][λ+1], :, :, M + 1, l1), V)
            end
        end
    end
end

"Σ_n leg[n, r] V[n, r] added to `out[r]`."
function _add_leg!(out, leg, V)
    for r in axes(V, 2)
        acc = zero(eltype(out))
        @inbounds @simd for n in axes(V, 1)
            acc += leg[n, r] * V[n, r]
        end
        out[r] += acc
    end
end

"""
Gauss-Legendre nodes and the matrix `[node, λ+1]` that takes samples to the coefficients of
P̂_λm(μ), the angular functions of a source of helicity m.
"""
function _legendre_rule(N::Int, m::Int=0)
    μ, w = gauss(N)
    moments = [λ < m ? 0.0 : w[i] * (2λ + 1) / 2 * _reduced_rotation(λ, m, μ[i]) * (1 - μ[i]^2)^(m / 2)
               for i in 1:N, λ in 0:N-1]
    (; μ, moments)
end

"""
    multipole_nodes(ℓmax; dense = 12, growth = 0.12, step = 40)

Multipoles at which the expensive legs are computed: all up to `dense`, then spaced by the fraction
`growth` of ℓ and at most by `step`.
"""
function multipole_nodes(ℓmax; dense=12, growth=0.12, step=40)
    ℓs = [2]
    while last(ℓs) < ℓmax
        l = last(ℓs)
        push!(ℓs, l < dense ? l + 1 : l + clamp(round(Int, growth * l), 1, step))
    end
    if last(ℓs) > ℓmax
        pop!(ℓs)
        # share the last step instead of leaving a very short one
        ℓmax - last(ℓs) < (last(ℓs) - ℓs[max(end - 1, 1)]) ÷ 2 && length(ℓs) > 4 && pop!(ℓs)
        push!(ℓs, ℓmax)
    end
    ℓs
end

"""
Longest time step [Mpc]. Electrons after reionization scatter light with the velocity of the baryons, and the projection of a
wave oscillates as e^{ikτ}: steps that do not follow it leave a false temperature at high ℓ.
"""
_late_step(kmax) = min(60.0, 8 / kmax)

"""
    intrinsic_bispectrum(c, rec; ℓmax, ℓs = multipole_nodes(ℓmax), ...)

Reduced bispectrum that second-order physics imprints on the CMB when the initial
conditions are Gaussian, for multipoles up to `ℓmax`: of the temperature, and with
`polarization = true` also of the E modes (TTE, TEE and EEE). All transfer
functions are computed; nothing is taken from a squeezed or flat-sky limit. One first-order
multipole takes every value; the other one and the second-order one are computed at `ℓs`
and interpolated in between. With `ℓs = 2:ℓmax` nothing is interpolated.

The Sachs-Wolfe, Doppler, scattering and integrated Sachs-Wolfe terms are integrated along
unperturbed paths up to today, or up to conformal time `τ_max` [Mpc]. Time delay and lensing by
the potentials along the way (with the ISW-lensing correlation) are always integrated up to today
and kept apart, so that they can be switched on and off afterwards.

`helicities` are the values |m| of the second-order modes: 0 scalars, 1 vectors, 2 tensors. Those above 2 have no metric
perturbation, only products of first-order fields as sources, which end at 4. The default is therefore complete. Leaving some out
has no clear meaning: the products in `_scattering_products` contain all of them.

Numerical control: `dk`, `dlnk` (wavenumbers k₁ and k₃), `dk_first`, `dlnk_first`
(first-order modes, which are also read at k₂), `kmax`, `taper` (the fraction of the k range
over which the projection integrals are switched off), `dq` (projection integrals), `dr`,
`r_width`, `r_far` (line-of-sight distance: spacing `dr` within `r_width` of last scattering,
growing outside, out to `r_far` times the horizon), `angular`, `angular_base` (the kernel is
expanded up to multipole `angular_base + angular·min(k₁, k₃)` of the angle between k₁ and k₃),
`dτ`, `step_max` (time steps, and the longest one at late times), `lmax`, `lmax_ν`, `lmax_src` (hierarchies), `nq` (momentum nodes of each massive neutrino). `block` distances are held in memory at a time.

`ic` is the kind of the primordial waves. `(adiabatic = 1, cdi = α)` is matter entropy `S = αℛ`, fully correlated with the usual waves, as curvaton models
have it. With `:cdi` or `:bi` alone the power spectrum of `c` is that of the entropy.

The cost is large: with about 100 threads, ℓmax = 300 takes a minute or two, ℓmax = 2000 about half an hour and
200 to 300 GB of memory.

Returns an [`IntrinsicBispectrum`](@ref); see [`reduced_bispectrum`](@ref) and
[`fisher_fNL`](@ref).
"""
function intrinsic_bispectrum(c::Cosmology, rec::RecombinationSolution; ℓmax::Int,
    ℓs=multipole_nodes(ℓmax), kmax=nothing, dk=1.25e-3, dlnk=0.125, dk_first=1.5e-3, dlnk_first=0.15,
    kmin=1e-5, dq=nothing, q0=5e-4, taper=0.2, dr=nothing, r_width=700.0, r_far=1.5, angular=250.0,
    angular_base=6, dτ=3.0, τ_max=Inf, step_max=nothing, lmax_src=9, lmax=14, lmax_ν=lmax + 3, nq=14, with_δe=true, helicities=0:_LMAX_LOS,
    polarization=false, block=48, ic=:adiabatic)
    _so_check_cosmology(c, rec)
    _so_check_start(ic)
    ℓs = collect(Int, ℓs)
    allunique(ℓs) && issorted(ℓs) && first(ℓs) == 2 && last(ℓs) == ℓmax && length(ℓs) >= 4 ||
        throw(ArgumentError("ℓs must increase from 2 to ℓmax and have at least 4 values"))
    _LMAX_LOS < lmax_src <= min(lmax, lmax_ν) - 1 || throw(ArgumentError(
        "need $_LMAX_LOS < lmax_src < lmax, lmax_ν"))
    # interpolation at fixed distance from the edge of the triangle needs ℓ₂ beyond ℓmax
    top = all(==(1), diff(ℓs)) ? ℓmax : ℓmax + 4 * maximum(diff(ℓs))
    index, weight = _cubic_rule(float.(ℓs), float.(2:ℓmax))
    _nodes_reach(ℓs, index, weight, ℓmax, top) || throw(ArgumentError(
        "ℓs are too far apart to interpolate between them; see multipole_nodes"))
    bg = BackgroundCache(c, rec)
    τ0 = bg.η(0.0)
    step_max = something(step_max, _late_step(something(kmax, (1.6ℓmax + 1200) / _value(τ0))))
    t = SecondOrderTimes(bg; dτ, growth=1.02, step_max, nq)
    # wavenumbers and distances are sampled at plain numbers
    far = _value(τ0)
    late = LineOfSightTimes(bg, t)
    los = LineOfSightTimes(bg, t; τ_max)
    # the visibility is centred here
    τ_rec = _value(los.τ[argmax([_value(los.e[i, j] * t.κ̇[i, j]) for j in los.steps for i in 1:3])])
    kmax = something(kmax, (1.6ℓmax + 1200) / (far - τ_rec))
    ks = _so_k_grid(kmin, kmax; dk, dlnk)
    # k₂ reaches from nearly zero to 2kmax
    fo = first_order_modes(bg, t; ks=_so_k_grid(kmin / 30, 2.001kmax; dk=dk_first, dlnk=dlnk_first),
        lmax, lmax_ν, lmax_src, with_δe, ic)

    # the integrands oscillate in q with phases up to q(r + τ₀); stay well below 2π per step
    dq = something(dq, 3.8 / ((1 + r_far) * far))
    # products of three legs contain wavenumbers up to 3kmax
    dr = something(dr, min(12.0, 1.9 / kmax))
    qs, wq = _projection_q(kmin, kmax; dq, q0)
    # A sharp end at kmax would leave ringing ∝ sin(kmax r)/r that the wide outer steps cannot follow
    wq = wq .* _smooth_end.(qs, kmax, taper)
    P = [2π^2 * primordial_power(c, q) / q^3 for q in qs]
    Θ = [_first_order_transfer(fo, t, late, top, qs, τ0)]
    polarization && push!(Θ, _first_order_polarization(fo, t, late, top, qs, τ0))
    fields = eachindex(Θ)
    spectra = [2 / π * sum(wq[q] * qs[q]^2 * P[q] * Θ[X][q, i] * Θ[Y][q, i] for q in eachindex(qs))
               for i in 1:top-1, X in fields, Y in fields]
    # a smooth measure of the size of E, for the interpolation
    scale = ones(eltype(spectra), top - 1, length(Θ))
    polarization && (scale[:, 2] .= _smooth_ratio(view(spectra, :, 2, 2), view(spectra, :, 1, 1)))

    rs, wr = _distance_grid(far - τ_rec, r_far * far; dr, width=r_width)
    hats = _hat_functions(ks, qs)
    legs = [zeros(promote_type(eltype(P), eltype(Θ[1])), length(ℓs), top - 1, length(ℓs)) for _ in fields, _ in fields, _ in fields]
    distance = τ0 .- los.τ
    weighted = [P .* Θ[X] for X in fields]
    for m in helicities, Z in fields
        layout = HelicityLayout(m, lmax, lmax, lmax_ν; massive=!isempty(t.ν.nodes), field=!isempty(t.de))
        table = Z == 1 ? _projection_table(ℓs, _LMAX_LOS, qs, distance, m) :
                _polarized_projection_table(ℓs, _LMAX_LOS, qs, distance, m)
        part = _project_kernel(ks, ℓs, qs, wq, hats, weighted, table, rs, wr;
            D=angular, base=angular_base, block, m) do k3, k1s, k2s
            s = TriangleSet(k3, m, k1s, k2s, fo.k, lmax_src; lmax_los=_LMAX_LOS, polarized=Z == 2)
            Z == 1 ? _second_order_los(layout, s, fo, bg, t, los) :
            hcat(_second_order_los_polarized(layout, s, fo, bg, t, los)...)
        end
        for X in fields, Y in fields
            legs[X, Y, Z] .+= part[X, Y]
        end
    end
    # the late ISW effect of the local template reaches down to r = 0
    rs, wr = _distance_grid(far - τ_rec, r_far * far; dr, width=3r_width)
    factors = [_local_factors(ℓmax, qs, wq, P, Θ[X], rs, wr) for X in fields]
    delay, lensing, turn = _path_effects(fo, t, late, ℓmax, qs, wq, P, Θ, τ0)
    scattering = _scattering_products(fo, t, los, ℓmax, qs, wq, P, Θ, τ0)
    IntrinsicBispectrum{eltype(legs[1])}(ℓs, ℓmax, spectra[:, 1, 1], spectra, legs, scattering, delay, lensing, turn,
        first.(factors), last.(factors), index, weight, scale)
end

"√(a/b) for spectra from ℓ = 2 on, with the acoustic oscillations smoothed out in ln ℓ."
function _smooth_ratio(a, b; width=0.3)
    x = log.(2:length(a)+1)
    y = log.(a ./ b) ./ 2
    map(x) do x0
        # a straight line fitted around x0, so that the ends follow the slope
        w = exp.(-((x .- x0) ./ width) .^ 2 ./ 2 .- x)
        m, my = sum(w .* x) / sum(w), sum(w .* y) / sum(w)
        exp(my + (x0 - m) * sum(w .* (x .- m) .* y) / sum(w .* (x .- m) .^ 2))
    end
end

"""
Distances from 0 to `far` with trapezoidal weights: spacing `dr` around `center`, growing in
proportion to the distance from it beyond `width`. The second-order potentials in Poisson gauge
contain inverse Laplacians, so the integrand has power-law tails that have to be followed.
"""
function _distance_grid(center, far; dr, width)
    lo, hi = asinh(-center / width), asinh((far - center) / width)
    n = ceil(Int, (hi - lo) * width / dr)
    u = range(lo, hi; length=n + 1)[2:end]
    rs = center .+ width .* sinh.(u)
    wr = step(u) * width .* cosh.(u)
    wr[end] /= 2
    rs, wr
end

"1 below (1 - `taper`)·kmax, falling to 0 at kmax with two continuous derivatives."
function _smooth_end(q, kmax, taper)
    s = taper > 0 ? clamp(1 - (kmax - q) / (taper * kmax), 0.0, 1.0) : 0.0
    1 - s^3 * (10 - 15s + 6s^2)
end

"Values at `qs` of the function that is 1 at one node of `ks` and 0 at the others, `[q, node]`."
function _hat_functions(ks, qs)
    index, weight = _cubic_rule(ks, qs)
    basis = zeros(length(qs), length(ks))
    for q in eachindex(qs), a in 1:4
        basis[q, index[a, q]] += weight[a, q]
    end
    basis
end

"First-order temperature transfer functions Θ_ℓ(q) = ¼ Σ_L ∫dτ S_L 𝒥_Lℓ(q(τ₀-τ)), `[q, ℓ-1]`, ℓ ≤ `top`."
function _first_order_transfer(fo, t, times, top, qs, τ0)
    sources = _first_order_los(fo, t, times)
    basis = _hat_functions(fo.k, qs)
    T = eltype(sources)
    onto = zeros(T, 3, length(times.τ), length(qs))
    for L in 1:3
        onto[L, :, :] .= _mul(view(sources, L, :, :)', basis')
    end
    # 𝒥_Lℓ = Σ_s c[s+3, L+1, ℓ-1] j_{ℓ+s}
    c = zeros(5, 3, top - 1)
    for ℓ in 2:top, (i, v) in enumerate(_projection_coefficients(2, ℓ)), s in -(i - 1):(i-1)
        c[s+3, i, ℓ-1] = v[s+i]
    end
    out = zeros(T, length(qs), top - 1)
    Threads.@threads for q in eachindex(qs)
        j, sum_ℓ = zeros(T, top + 3), zeros(T, top - 1)
        for n in axes(onto, 2)
            _spherical_bessels!(j, qs[q] * (τ0 - times.τ[n]))
            a, b, d = onto[1, n, q], onto[2, n, q], onto[3, n, q]
            @inbounds for i in 1:top-1
                acc = zero(T)
                for s in 1:5
                    acc += (a * c[s, 1, i] + b * c[s, 2, i] + d * c[s, 3, i]) * j[i+s-1]
                end
                sum_ℓ[i] += acc
            end
        end
        out[q, :] .= sum_ℓ ./ 4
    end
    out
end

"""
First-order E-mode transfer functions, `[q, ℓ-1]`, in units of the temperature and with the sign of
[`cmb_spectra`](@ref): Θ^E_ℓ = -¼ ∫dτ κ̇e^{-κ} (-√6 Π) 𝒥^EE_2ℓ.
"""
function _first_order_polarization(fo, t, times, top, qs, τ0)
    onto = _mul(view(_first_order_los(fo, t, times), 3, :, :)', _hat_functions(fo.k, qs)')     # κ̇e^{-κ} Π
    c = [_polarized_projection_coefficients(2, ℓ, 0)[3] for ℓ in 2:top]
    T = eltype(onto)
    out = zeros(T, length(qs), top - 1)
    Threads.@threads for q in eachindex(qs)
        j = zeros(T, top + 3)
        for n in axes(onto, 1)
            _spherical_bessels!(j, qs[q] * (τ0 - times.τ[n]))
            for i in 1:top-1
                out[q, i] += sqrt(6) / 4 * onto[n, q] * (c[i][1] * j[i] + c[i][3] * j[i+2] + c[i][5] * j[i+4])
            end
        end
    end
    out
end

"""
Bispectrum from the displacement of the points of emission by the potentials U = Φ + Ψ in front.

Seen from here in the direction n, a ray is at x = D n + δx with

    δx∥ = ∫_τ^τ₀ U dτ′   (time delay),   δx⊥ = -∫_τ^τ₀ (D - D′) ∇⊥U dτ′   (lensing),

and points along n + δe, δe = dδx⊥/dD. The first-order source of the photons, Σ_L S_L, is taken
at the displaced position and direction. Everything is a product of two first-order fields on
the sky, so no approximation beyond second order is needed. With ℓ₃ second order, the reduced
bispectra are

    delay[ℓ₁, ℓ₂] + delay[ℓ₂, ℓ₁]   and
    ½[ℓ₁(ℓ₁+1) + ℓ₂(ℓ₂+1) - ℓ₃(ℓ₃+1)] (lensing[ℓ₁, ℓ₂] + lensing[ℓ₂, ℓ₁]).

The first index belongs to the potential, the second to the photons.

For the E modes the source is a field of spin 2, transported parallel to itself. The products get the
ratios of 3j symbols `_spin_ratio` in place of 1, and the change of the direction of emission at a fixed
point, which lowers the spin of the local quadrupole to 1, is kept apart as `turn`. The arrays are
`[X, Y, Z]`: X correlates with the potential, Y with the source of Z.
"""
function _path_effects(fo, t, times, ℓmax, qs, wq, P, Θ, τ0)
    sources = _first_order_los(fo, t, times)
    basis = _hat_functions(fo.k, qs)
    nτ, nℓ = length(times.τ), ℓmax - 1
    onto = zeros(eltype(sources), 4, nτ, length(qs))
    for L in 1:3
        onto[L, :, :] .= _mul(view(sources, L, :, :)', basis')
    end
    U = view(fo.f, _FO_φ, :, :, times.steps) .+ view(fo.f, _FO_ψ, :, :, times.steps)      # [k, stage, step]
    onto[4, :, :] .= _mul(reshape(U, :, nτ)', basis')
    fields = eachindex(Θ)
    chunks = Iterators.partition(eachindex(qs), cld(length(qs), min(Threads.nthreads(), 32)))
    # correlations with each first-order field of: U, then the displaced sources of T, then those of E
    totals = map(fields) do X
        g = wq .* qs .^ 2 .* P .* Θ[X][:, 1:nℓ]
        parts = [Threads.@spawn _path_correlations(chunk, onto, g, qs, τ0 .- times.τ) for chunk in chunks]
        total = sum(fetch.(parts)) .* (2 / π)
        total[:, :, 2:4] ./= 4                               # Δ → ΔT/T
        if length(Θ) == 2
            parts = [Threads.@spawn _polarized_path_correlations(chunk, view(onto, 3, :, :), g, qs,
                τ0 .- times.τ) for chunk in chunks]
            total = cat(total, sum(fetch.(parts)) .* (2 / π); dims=3)
        end
        total
    end
    w = vec(times.w[:, times.steps])
    D = τ0 .- times.τ
    near = [d > 0 ? 1 / d : zero(d) for d in D]
    pair(X, Y, weight, n) = _mul(view(totals[X], :, :, 1) .* (w .* weight)', view(totals[Y], :, :, n)')
    delay = [pair(X, Y, 1, 3Z - 1) for X in fields, Y in fields, Z in fields]
    lensing = [pair(X, Y, 1, 3Z + 1) .- pair(X, Y, near, 3Z) for X in fields, Y in fields, Z in fields]
    turn = [Z == 1 ? zeros(eltype(totals[X]), 0, 0) : pair(X, Y, 1, 8) for X in fields, Y in fields, Z in fields]
    delay, lensing, turn
end

"""
Σ_q g[q, ℓ-1] × (U; the source displaced along the ray; the two sources displaced across it), all
at the distances of the potential: `[ℓ-1, n, 1:4]`. `onto` holds S₀, S₁, S₂ and U at `[·, n, q]`.
"""
function _path_correlations(chunk, onto, g, qs, distance)
    nτ, nℓ = length(distance), size(g, 2)
    # ∫ up to a stage of the step from the integrand at its three stages, over their weights
    partial = [_RADAU_A[i, q] / _RADAU_A[3, q] for q in 1:3, i in 1:3]
    T = promote_type(eltype(onto), eltype(g), eltype(distance))
    out = zeros(T, nℓ, nτ, 4)        # correlation with Θ of: U, delayed, and the two lensed sources
    j = zeros(eltype(distance), nℓ + 2)
    done, now = zeros(T, nℓ, 3), zeros(T, nℓ, 3, 3)
    for q in chunk
        k = qs[q]
        fill!(done, 0.0)
        for step in 1:nτ÷3
            for i in 1:3
                n = 3(step - 1) + i
                D = distance[n]
                x = k * D
                s0, s1, s2, u = onto[1, n, q], onto[2, n, q], onto[3, n, q], onto[4, n, q]
                if x < 1e-6
                    now[:, :, i] .= 0.0
                    continue
                end
                _spherical_bessels!(j, x)
                @inbounds @simd for a in 1:nℓ
                    l = a + 1
                    j0 = j[a+2]
                    j1 = j[a+1] - (l + 1) / x * j0                          # j′
                    j2 = (l * (l + 1) / x^2 - 1) * j0 - 2 / x * j1          # j″
                    j3 = (l * (l + 1) / x^2 - 1) * j1 - 2l * (l + 1) / x^3 * j0 +
                         2 / x^2 * j1 - 2 / x * j2                          # j‴
                    v = j1 - j0 / x
                    along = s0 * j0 + s1 * v + s2 / 2 * (3 * (j2 - 2v / x) + j0)
                    turn = (s1 * j0 + 3s2 * v) / k
                    now[a, 1, i] = k * (s0 * j1 + s1 * j2 + s2 / 2 * (3j3 + j1))
                    now[a, 2, i] = along + turn / D
                    now[a, 3, i] = along / D
                    out[a, n, 1] += g[q, a] * u * j0
                end
            end
            for i in 1:3
                n = 3(step - 1) + i
                c1, c2, c3 = partial[1, i], partial[2, i], partial[3, i]
                for b in 1:3
                    @inbounds @simd for a in 1:nℓ
                        out[a, n, b+1] += g[q, a] * (done[a, b] +
                            c1 * now[a, b, 1] + c2 * now[a, b, 2] + c3 * now[a, b, 3])
                    end
                end
            end
            @inbounds for i in 1:3, b in 1:3, a in 1:nℓ
                done[a, b] += now[a, b, i]
            end
        end
    end
    out
end

"""
The same for E, whose source is the quadrupole Π `[n, q]`: displaced along the ray, at rest, at rest over
the distance, and the quadrupole turned to spin 1 over the distance.
"""
function _polarized_path_correlations(chunk, Π, g, qs, distance)
    nτ, nℓ = length(distance), size(g, 2)
    partial = [_RADAU_A[i, q] / _RADAU_A[3, q] for q in 1:3, i in 1:3]
    T = promote_type(eltype(Π), eltype(g), eltype(distance))
    out = zeros(T, nℓ, nτ, 4)
    c = [_polarized_projection_coefficients(2, a + 1, 0; spin)[3][1:2:5][n] for n in 1:3, a in 1:nℓ, spin in 1:2]
    j = zeros(eltype(distance), nℓ + 5)
    done, now = zeros(T, nℓ, 4), zeros(T, nℓ, 4, 3)
    for q in chunk
        k = qs[q]
        fill!(done, 0.0)
        for step in 1:nτ÷3
            for i in 1:3
                n = 3(step - 1) + i
                D = distance[n]
                if D <= 0
                    now[:, :, i] .= 0.0
                    continue
                end
                _spherical_bessels!(j, k * D)
                source = sqrt(6) / 4 * Π[n, q]
                @inbounds @simd for a in 1:nℓ
                    l = a + 1
                    # j_{l-2}, j_l, j_{l+2} and their derivatives, j′_l = (l j_{l-1} - (l+1) j_{l+1})/(2l+1)
                    before = l > 2 ? j[max(a - 1, 1)] : zero(eltype(j))
                    d1 = ((l - 2) * before - (l - 1) * j[a+1]) / (2l - 3)
                    d2 = (l * j[a+1] - (l + 1) * j[a+3]) / (2l + 1)
                    d3 = ((l + 2) * j[a+3] - (l + 3) * j[a+5]) / (2l + 5)
                    rest = c[1, a, 2] * j[a] + c[2, a, 2] * j[a+2] + c[3, a, 2] * j[a+4]
                    now[a, 1, i] = source * k * (c[1, a, 2] * d1 + c[2, a, 2] * d2 + c[3, a, 2] * d3)
                    now[a, 2, i] = source * rest
                    now[a, 3, i] = source * rest / D
                    now[a, 4, i] = source * (c[1, a, 1] * j[a] + c[2, a, 1] * j[a+2] + c[3, a, 1] * j[a+4]) / D
                end
            end
            for i in 1:3
                n = 3(step - 1) + i
                c1, c2, c3 = partial[1, i], partial[2, i], partial[3, i]
                for b in 1:4
                    @inbounds @simd for a in 1:nℓ
                        out[a, n, b] += g[q, a] * (done[a, b] +
                            c1 * now[a, b, 1] + c2 * now[a, b, 2] + c3 * now[a, b, 3])
                    end
                end
            end
            @inbounds for i in 1:3, b in 1:4, a in 1:nℓ
                done[a, b] += now[a, b, i]
            end
        end
    end
    out
end

"""
Bispectrum from the products of first-order fields at the points of scattering that contain light from
far away, `[X, Y, Z][ℓ₁-1, ℓ₂-1]`: Z second order, X with δ - V (+ D), Y with D or the polarized D, see
[`LineOfSightTimes`](@ref). The light that arrives at a point comes along the line of sight itself,

    Δ(τ, n) = -4Ψ + ∫^τ dτ′ e^{κ(τ)-κ(τ′)} Σ_L S_L,

so the correlations with the first-order fields need one more integral of the first-order sources and no
expansion in multipoles at the point of scattering.
"""
function _scattering_products(fo, t, los, ℓmax, qs, wq, P, Θ, τ0)
    basis = _hat_functions(fo.k, qs)
    nτ, nℓ = length(los.τ), ℓmax - 1
    slots = _first_order_slots(fo.lmax)
    onto(F) = _mul(reshape(F, :, nτ)', basis')
    f(v) = view(fo.f, v, :, :, los.steps)
    sources = _first_order_los(fo, t, los)
    ψ = f(_FO_ψ)
    # sources L = 0, 1, 2; δ; V; the parts of g with 4Ψ in the monopole
    fields = permutedims(cat((onto(view(sources, L, :, :)) for L in 1:3)..., onto(ψ .+ f(_FO_δe)),
        onto(-fo.k .* f(_FO_vb)), onto(f(slots.I) .+ 4 .* ψ),
        onto((f(slots.I + 2) .- sqrt(6) .* f(slots.E + 2)) ./ 10); dims=3), (3, 1, 2))
    # the integrand of the arriving light, dτ = dx/ℋ, without its damping
    e = vec(los.e[:, los.steps])
    per_x = vec([1 / (los.e[i, j] * t.h[j] * _RADAU_A[3, i]) for i in 1:3, j in los.steps])
    fields[1:3, :, :] .*= reshape(per_x, 1, :, 1)
    damping, rule = _damped_integrals(t, los)
    weight = e .* vec(los.w[:, los.steps]) .* vec(t.κ̇[:, los.steps])
    chunks = Iterators.partition(eachindex(qs), cld(length(qs), min(Threads.nthreads(), 32)))
    totals = map(Θ) do Θ_X
        g = wq .* qs .^ 2 .* P .* Θ_X[:, 1:nℓ]
        parts = [Threads.@spawn _scattering_correlations(chunk, fields, g, qs, τ0 .- los.τ,
            damping, rule, length(Θ) == 2) for chunk in chunks]
        sum(fetch.(parts)) .* (2 / π)
    end
    map(Iterators.product(eachindex(Θ), eachindex(Θ), eachindex(Θ))) do (X, Y, Z)
        rate, D = view(totals[X], :, :, 1), view(totals[X], :, :, 2)
        Z == 1 ? _mul((rate .+ D ./ 2) .* weight' ./ 4, view(totals[Y], :, :, 2)') :
        _mul((rate .+ D) .* weight', view(totals[Y], :, :, 3)')
    end
end

"""
Rule for y(x) = ∫ dx′ e^{κ(x)-κ(x′)} f(x′) at the stages of every step: y = damping[i, step] y₀ +
Σ_p rule[p, i, step] f_p, with p = 1 the start of the step and p = 2:4 its stages. The exponential is
integrated as it is, so that the steps may be optically thick.
"""
function _damped_integrals(t::SecondOrderTimes, los::LineOfSightTimes)
    nodes = (0.0, _RADAU_C...)
    lagrange(p, s) = prod((s - nodes[q]) / (nodes[p] - nodes[q]) for q in 1:4 if q != p)
    x, w = gauss(24, 0.0, 1.0)
    T = eltype(los.e)
    damping, rule = zeros(T, 3, length(los.steps)), zeros(T, 4, 3, length(los.steps))
    for (n, j) in enumerate(los.steps)
        κ = (-log(los.e[3, j-1]), (-log(los.e[i, j]) for i in 1:3)...)
        for i in 1:3
            damping[i, n] = exp(κ[i+1] - κ[1])
            for a in eachindex(x)
                s = _RADAU_C[i] * x[a]
                inside = exp(κ[i+1] - sum(κ[p] * lagrange(p, s) for p in 1:4))
                for p in 1:4
                    rule[p, i, n] += t.h[j] * _RADAU_C[i] * w[a] * lagrange(p, s) * inside
                end
            end
        end
    end
    damping, rule
end

"Σ_q g[q, ℓ-1] × (δ - V, D, D of E in units of the temperature) at the nodes: `[ℓ-1, n, 1:3]`."
function _scattering_correlations(chunk, fields, g, qs, distance, damping, rule, polarized)
    nτ, nℓ = length(distance), size(g, 2)
    T = promote_type(eltype(fields), eltype(g), eltype(distance))
    out = zeros(T, nℓ, nτ, 3)
    # 𝒥_1 and 𝒥_2 as combinations of j_{ℓ-2} … j_{ℓ+2}
    c1, c2, cE = zeros(nℓ, 2), zeros(nℓ, 3), zeros(nℓ, 3)
    for a in 1:nℓ
        c = _projection_coefficients(2, a + 1)
        c1[a, :], c2[a, :] = c[2][[1, 3]], c[3][[1, 3, 5]]
        cE[a, :] = _polarized_projection_coefficients(2, a + 1, 0)[3][[1, 3, 5]]
    end
    j = zeros(eltype(distance), nℓ + 4)
    J1, J2, JE = (zeros(eltype(distance), nℓ) for _ in 1:3)
    # `now[:, :, 1]` is the integrand at the start of the step
    light, now, gain = zeros(T, nℓ, 2), zeros(T, nℓ, 2, 4), zeros(T, nℓ, 2, 3)
    for q in chunk
        fill!(light, 0.0)
        for step in 1:nτ÷3
            for i in 1:3
                n = 3(step - 1) + i
                _spherical_bessels!(j, qs[q] * distance[n])
                s0, s1, s2, δ, V, g0, Π = ntuple(v -> fields[v, n, q], Val(7))
                p = sqrt(6) / 4
                @inbounds @simd for a in 1:nℓ
                    J1[a] = c1[a, 1] * j[a+1] + c1[a, 2] * j[a+3]
                    J2[a] = c2[a, 1] * j[a] + c2[a, 2] * j[a+2] + c2[a, 3] * j[a+4]
                    JE[a] = cE[a, 1] * j[a] + cE[a, 2] * j[a+2] + cE[a, 3] * j[a+4]
                    now[a, 1, i+1] = s0 * j[a+2] + s1 * J1[a] + s2 * J2[a]
                    now[a, 2, i+1] = p * s2 * JE[a]
                    gain[a, 1, i] = g0 * j[a+2] + 4V * J1[a] + Π * J2[a]
                    gain[a, 2, i] = p * Π * JE[a]
                    out[a, n, 1] += g[q, a] * (δ * j[a+2] - V * J1[a])
                end
            end
            step == 1 && (now[:, :, 1] .= view(now, :, :, 2))
            for i in 1:3, b in 1:(polarized ? 2 : 1)
                n = 3(step - 1) + i
                d = damping[i, step]
                w0, w1, w2, w3 = rule[1, i, step], rule[2, i, step], rule[3, i, step], rule[4, i, step]
                @inbounds @simd for a in 1:nℓ
                    arriving = d * light[a, b] + w0 * now[a, b, 1] + w1 * now[a, b, 2] +
                               w2 * now[a, b, 3] + w3 * now[a, b, 4]
                    out[a, n, b+1] += g[q, a] * (gain[a, b, i] - arriving)
                    i == 3 && (light[a, b] = arriving)
                end
            end
            now[:, :, 1] .= view(now, :, :, 4)
        end
    end
    out
end

"""
Factors of the reduced bispectrum of the primordial local shape with f_NL = 1,
b = Σ_r (α₁β₂β₃ + β₁α₂β₃ + β₁β₂α₃). T^ζ = -T^ℛ and B_ζ = (6/5) f_NL (P P + perm).
"""
function _local_factors(ℓmax, qs, wq, P, Θ, rs, wr)
    T = promote_type(eltype(P), eltype(Θ))
    α, β = zeros(T, ℓmax - 1, length(rs)), zeros(T, ℓmax - 1, length(rs))
    Threads.@threads for r in eachindex(rs)
        j = zeros(ℓmax + 1)
        for q in eachindex(qs)
            _spherical_bessels!(j, qs[q] * rs[r])
            w = wq[q] * qs[q]^2
            @inbounds @simd for i in 1:ℓmax-1
                x = w * Θ[q, i] * j[i+2]
                α[i, r] += x
                β[i, r] += x * P[q]
            end
        end
    end
    # the measure is shared so that each product of three factors carries it once
    share = cbrt.(6 / 5 * (2 / π)^3 .* wr .* rs .^ 2)
    -permutedims(α) .* share, permutedims(β) .* share
end

"Can `_interpolated_leg` reach every triangle up to `ℓmax` with these nodes, given legs for ℓ₂ ≤ `top`?"
function _nodes_reach(ℓs, index, weight, ℓmax, top)
    for d in 2:ℓmax, a in 2:ℓmax, j in 1:4, i in 1:4
        (weight[j, d-1] == 0 || weight[i, a-1] == 0) && continue
        δd, δa = ℓs[index[j, d-1]] - d, ℓs[index[i, a-1]] - a
        # e′ - e is constant on either side of e = d
        last_e = min(a + d, ℓmax)
        for (first_e, stop, shift) in ((max(a, d), last_e, δd + δa),
            (max(a, d - a), min(d, last_e), δd - δa))
            first_e <= stop || continue
            2 <= first_e + shift && stop + shift <= top || return false
        end
    end
    true
end

"Every second-order placement of ℓ₁, ℓ₂, ℓ₃ needs its own leg: first-order `a`, `b`, second-order `d`."
@inline _interpolated_leg(b::IntrinsicBispectrum, p, q, r) =
    p[1] > q[1] ? _ordered_leg(b, q, p, r) : _ordered_leg(b, p, q, r)

@inline function _ordered_leg(b::IntrinsicBispectrum, (a, X), (e, Y), (d, Z))
    C, R, leg = b.Cℓ, b.scale, b.legs[X, Y, Z]
    @inbounds begin
        norm(x, y, z) = (C[x-1] * C[y-1] + C[y-1] * C[z-1] + C[z-1] * C[x-1]) *
                        R[x-1, X] * R[y-1, Y] * R[z-1, Z]
        # half the distance to the nearest edge of the triangle; it is held while a and d move, and e follows
        y, z = (a + d - e) ÷ 2, (a + e - d) ÷ 2
        acc = zero(eltype(C))
        for j in 1:4
            wd = b.weight[j, d-1]
            wd == 0 && continue
            d′ = b.ℓs[b.index[j, d-1]]
            for i in 1:4
                w = wd * b.weight[i, a-1]
                w == 0 && continue
                a′ = b.ℓs[b.index[i, a-1]]
                e′ = y <= z ? a′ + d′ - 2y : d′ - a′ + 2z
                acc += w * leg[b.index[i, a-1], e′-1, b.index[j, d-1]] / norm(a′, e′, d′)
            end
        end
        acc * norm(a, e, d)
    end
end

"""
Ratios to (ℓ₁ ℓ₂ ℓ₃; 0 0 0) of the 3j symbols (0 2 -2), for a scalar at ℓ₁ times a field of spin 2 at
ℓ₂, and (1 1 -2), for two vectors. ℓ₁+ℓ₂+ℓ₃ is even.
"""
@inline function _spin_ratio(l1, l2, l3)
    a, b, c = float(l1 * (l1 + 1)), float(l2 * (l2 + 1)), float(l3 * (l3 + 1))
    e, f = a - b - c, b - a - c
    two = ((e + 2) * e / 2 - b * c) / sqrt(b * c * (b - 2) * (c - 2))
    one = -(a * e + b * f) / 2 / sqrt(a * b * c * (c - 2))
    two, one
end

"Time delay and lensing of the second-order field Z at `l3` by the potential seen in X at `l1`."
@inline function _path_pair(b::IntrinsicBispectrum, (l1, X), (l2, Y), (l3, Z))
    grad = (l1 * (l1 + 1) + l2 * (l2 + 1) - l3 * (l3 + 1)) / 2
    @inbounds delay, lensing = b.delay[X, Y, Z][l1-1, l2-1], grad * b.lensing[X, Y, Z][l1-1, l2-1]
    Z == 1 && return delay, lensing
    two, one = _spin_ratio(l1, l2, l3)
    @inbounds two * delay, two * lensing + one * sqrt(l1 * (l1 + 1.0)) * b.turn[X, Y, Z][l1-1, l2-1]
end

"Time delay and lensing at one triple of (multipole, field)."
@inline function _path_bispectra(b::IntrinsicBispectrum, p, q, r)
    delay = lensing = zero(eltype(b.Cℓ))
    for (x, y, z) in ((p, q, r), (q, r, p), (r, p, q)), (u, v) in ((x, y), (y, x))
        d, l = _path_pair(b, u, v, z)
        delay += d
        lensing += l
    end
    delay, lensing
end

"Products of first-order fields at the points of scattering, for the second-order field Z at `l3`."
@inline function _scattering(b::IntrinsicBispectrum, (l1, X), (l2, Y), (l3, Z))
    @inbounds one, two = b.scattering[X, Y, Z][l1-1, l2-1], b.scattering[Y, X, Z][l2-1, l1-1]
    Z == 1 ? one + two : _spin_ratio(l1, l2, l3)[1] * one + _spin_ratio(l2, l1, l3)[1] * two
end

"What the change from the logarithmic variables to ΔT/T and E adds when `(l3, Z)` is second order."
@inline function _conversion(b::IntrinsicBispectrum, (l1, X), (l2, Y), (l3, Z))
    C = b.spectra
    @inbounds begin
        Z == 1 && return C[l1-1, X, 1] * C[l2-1, Y, 1]
        # the brightness is the fourth power of the temperature matrix 1 + Θ, so with P = (1 + Δ)Z
        # E = P/4 - 3 ΔT/T E = Z/4 (1 + ΔT/T)
        _spin_ratio(l1, l2, l3)[1] * C[l1-1, X, 1] * C[l2-1, Y, 2] +
            _spin_ratio(l2, l1, l3)[1] * C[l2-1, Y, 1] * C[l1-1, X, 2]
    end
end

@inline _intrinsic(b::IntrinsicBispectrum, p, q, r) =
    _interpolated_leg(b, p, q, r) + _interpolated_leg(b, q, r, p) + _interpolated_leg(b, r, p, q) +
    _conversion(b, p, q, r) + _conversion(b, q, r, p) + _conversion(b, r, p, q) +
    _scattering(b, p, q, r) + _scattering(b, q, r, p) + _scattering(b, r, p, q)

"""
    reduced_bispectrum(b::IntrinsicBispectrum, ℓ₁, ℓ₂, ℓ₃; fields = :TTT) -> (; intrinsic, delay, lensing, loc)

Reduced bispectra of ΔT/T at one triple: the second-order one along unperturbed paths, the parts
from time delay and from lensing, and the primordial local shape with f_NL = 1. ℓ₁+ℓ₂+ℓ₃ must be even and the three
must form a triangle. `fields` names the field at each multipole, such as `:TTE` or `:EET`; the reduced
bispectrum of any of them is defined with the 3j symbol of three zeros, as for the temperature. T is the fourth root
of the total brightness. E has
the sign of [`cmb_spectra`](@ref) and is the polarized part of the bolometric temperature matrix, whose
fourth power is the brightness (arXiv:1401.3296, section 3.2).
"""
function reduced_bispectrum(b::IntrinsicBispectrum, l1::Integer, l2::Integer, l3::Integer; fields=:TTT)
    all(l -> 2 <= l <= b.ℓmax, (l1, l2, l3)) ||
        throw(DomainError((l1, l2, l3), "multipoles run from 2 to $(b.ℓmax)"))
    iseven(l1 + l2 + l3) && abs(l1 - l2) <= l3 <= l1 + l2 ||
        throw(DomainError((l1, l2, l3), "need an even sum inside the triangle"))
    names = string(fields)
    length(names) == 3 && all(in("TE"), names) ||
        throw(ArgumentError("fields must be three letters T or E, not $fields"))
    X, Y, Z = (n == 'T' ? 1 : 2 for n in names)
    max(X, Y, Z) <= length(b.α) ||
        throw(ArgumentError("this bispectrum was computed without polarization"))
    α, β = b.α, b.β
    loc = sum(α[X][r, l1-1] * β[Y][r, l2-1] * β[Z][r, l3-1] + β[X][r, l1-1] * α[Y][r, l2-1] * β[Z][r, l3-1] +
              β[X][r, l1-1] * β[Y][r, l2-1] * α[Z][r, l3-1] for r in axes(α[1], 1))
    triple = ((l1, X), (l2, Y), (l3, Z))
    delay, lensing = _path_bispectra(b, triple...)
    (; intrinsic=_intrinsic(b, triple...), delay, lensing, loc)
end

"""
    fisher_fNL(b; lmax = b.ℓmax, fields = nothing, noise = nothing, delay = true, lensing = false) -> (; f_NL, σ, correlation, F, cumulative)

Fisher matrix of the intrinsic and the local bispectrum over 2 ≤ ℓ₁ ≤ ℓ₂ ≤ ℓ₃ ≤ `lmax`, full sky and
Gaussian covariance. `fields` is `:T`, `:E` or `:TE`, the last with all eight bispectra and their
covariance, by default everything `b` contains. `f_NL` is the bias a measurement of local f_NL picks up
from the intrinsic bispectrum, `σ` the error on f_NL with the intrinsic amplitude held fixed, and
`correlation` the overlap of the two shapes. `delay` and `lensing` say whether the intrinsic
bispectrum includes time delay and lensing. `noise(ℓ)` is added to C_ℓ in the variance; with
polarization it returns the noise spectra of T and E, and of their product if there is a third one. The
`cumulative[:, ℓ-1]` holds F[1,1], F[1,2] and F[2,2] summed up to ℓ₃ = ℓ.
"""
fisher_fNL(b::IntrinsicBispectrum; kws...) = _fisher(b, b.spectra, nothing; kws...)

"""
    fisher_fNL(b, c, s; lensing_variance = true, ...) -> (; f_NL, σ, correlation, F, cumulative)

The same for the lensed sky, with `s = lensed_cmb_spectra(c, rec; lmax)`. The covariance is made of the lensed spectra. With
`lensing_variance` it includes the non-Gaussian part too: each mode of the lensing potential changes the
small-scale power like a squeezed bispectrum, which is noise for every other bispectrum (Lewis, Challinor & Hanson 2011,
arXiv:1101.2234, section 5; the smallest multipole is the one that correlates with the lens). `F` is 3×3, for the intrinsic, the local and
the ISW-lensing bispectrum, so `F[2, 3] / F[2, 2]` is the bias on f_NL from lensing left in the data.
The intrinsic and the local bispectrum themselves are not lensed.
"""
function fisher_fNL(b::IntrinsicBispectrum, c::Cosmology, s; lmax::Int=b.ℓmax, lensing_variance=true, kws...)
    lens, u, Tμ = s.lensed, s.unlensed, c.Tcmb * 1e6
    lens.ℓ[1] == 2 && last(lens.ℓ) >= lmax || throw(ArgumentError("the lensed spectra must reach lmax = $lmax"))
    C = cat([lens.TT lens.TE], [lens.TE lens.EE]; dims=3) ./ Tμ^2
    φ(x) = _dense_cls(u.ℓ, x, max(lmax, last(u.ℓ)))[3:lmax+1]
    _fisher(b, C, (; φφ=φ(u.φφ), cross=(φ(u.Tφ) ./ Tμ, φ(u.Eφ) ./ Tμ)); lmax, lensing_variance, kws...)
end

"Fisher matrix with the covariance `spectra[ℓ-1, X, Y]`, and the correlations `lens` of the fields with the lensing potential."
function _fisher(b::IntrinsicBispectrum, spectra, lens; lmax::Int=b.ℓmax, fields=nothing, noise=nothing, delay=true,
    lensing=false, lensing_variance=false)
    2 <= lmax <= b.ℓmax || throw(ArgumentError("lmax must lie between 2 and $(b.ℓmax)"))
    names = string(something(fields, length(b.α) == 2 ? :TE : :T))
    names in ("T", "E", "TE") || throw(ArgumentError("fields must be :T, :E or :TE, not $fields"))
    use = [n == 'T' ? 1 : 2 for n in names]
    maximum(use) <= length(b.α) || throw(ArgumentError("this bispectrum was computed without polarization"))
    nf = length(use)
    # rows of `white[:, :, ℓ-1]` turn the fields into uncorrelated ones of unit variance
    T = lens === nothing ? promote_type(eltype(b.Cℓ), eltype(spectra)) :
        promote_type(eltype(b.Cℓ), eltype(spectra), eltype(lens.φφ))
    white = zeros(T, nf, nf, lmax - 1)
    for l in 2:lmax
        N = noise === nothing ? (0.0, 0.0) : noise(l)
        length(N) >= maximum(use) || throw(ArgumentError("noise(ℓ) must return a pair, for T and E"))
        cross = length(N) > 2 ? N[3] : 0.0
        C = [spectra[l-1, X, Y] + (X == Y ? N[X] : cross) for X in use, Y in use]
        white[:, :, l-1] .= inv(cholesky(Symmetric(C)).L)
    end
    triples = vec(collect(Iterators.product(1:nf, 1:nf, 1:nf)))
    parts = zeros(T, 3, lmax - 1)
    # overlaps with the response to a lens of multipole ℓ₁: intrinsic and local for each field at ℓ₁, and of the
    # response with itself
    nl = lens === nothing ? 0 : lmax - 1
    gauss, overlap = zeros(T, 3, nl, nl), zeros(T, nf, 2, nl, nl)
    response = zeros(T, nl, nl)
    _with_serial_blas() do
        Threads.@threads :greedy for l3 in lmax:-1:2
            first_l2 = max((l3 + 1) ÷ 2, 2)                       # ℓ₂, the middle one
            α, β = [[view(F[X], :, 1:l3-1) for X in use] for F in (b.α, b.β)]
            w3, v3 = [[F[X][:, l3-1] for X in use] for F in (b.β, b.α)]
            βl, αl = [[view(F[X], :, first_l2-1:l3-1) for X in use] for F in (b.β, b.α)]
            loc = [_mul(α[X]', w3[Z] .* βl[Y]) .+ _mul(β[X]', w3[Z] .* αl[Y] .+ v3[Z] .* βl[Y])
                   for (X, Y, Z) in triples]                      # [ℓ₁, ℓ₂]
            f_ii = f_il = f_ll = zero(T)
            for (n2, l2) in enumerate(first_l2:l3), l1 in max(2, l3 - l2):l2
                iseven(l1 + l2 + l3) || continue
                Δ = l1 == l2 == l3 ? 6 : (l1 == l2 || l2 == l3) ? 2 : 1
                g = (2l1 + 1) * (2l2 + 1) * (2l3 + 1) / 4π * _wigner3j000_squared(l1, l2, l3) / Δ
                x = ntuple(Val(8)) do n
                    n <= nf^3 || return zero(T)
                    X, Y, Z = triples[n]
                    p, q, r = (l1, use[X]), (l2, use[Y]), (l3, use[Z])
                    v = _intrinsic(b, p, q, r)
                    (delay || lensing) || return v
                    d, l = _path_bispectra(b, p, q, r)
                    v + delay * d + lensing * l
                end
                y = ntuple(n -> n <= nf^3 ? loc[n][l1-1, n2] : zero(T), Val(8))
                a = lens === nothing ? zero(SMatrix{2,2,T}) :
                    _lens_response(white, spectra, use, l1, l2, l3)
                ii = il = ll = zero(T)
                @inbounds for c in 1:nf, d in 1:nf, e in 1:nf
                    u = v = zero(T)
                    for (n, (X, Y, Z)) in enumerate(triples)
                        w = white[c, X, l1-1] * white[d, Y, l2-1] * white[e, Z, l3-1]
                        u += w * x[n]
                        v += w * y[n]
                    end
                    ii += u * u
                    il += u * v
                    ll += v * v
                    if lens !== nothing
                        overlap[c, 1, l1-1, l3-1] += g * u * a[d, e]
                        overlap[c, 2, l1-1, l3-1] += g * v * a[d, e]
                    end
                end
                f_ii, f_il, f_ll = f_ii + g * ii, f_il + g * il, f_ll + g * ll
                if lens !== nothing
                    gauss[:, l1-1, l3-1] .+= (g * ii, g * il, g * ll)
                    response[l1-1, l3-1] += g * sum(abs2, a)
                end
            end
            parts[:, l3-1] .= (f_ii, f_il, f_ll)
        end
    end
    if lens === nothing
        cumulative = cumsum(parts; dims=2)
        F = [cumulative[1, end] cumulative[2, end]; cumulative[2, end] cumulative[3, end]]
    else
        cross = [sum(white[c, i, l-1] * lens.cross[use[i]][l-1] for i in 1:nf) for c in 1:nf, l in 2:lmax]
        cumulative, F = _lensed_fisher(gauss, overlap, response, cross, lensing_variance ? lens.φφ : nothing)
    end
    (; f_NL=F[1, 2] / F[2, 2], σ=1 / sqrt(F[2, 2]), correlation=F[1, 2] / sqrt(F[1, 1] * F[2, 2]), F, cumulative)
end

"""
Change of the covariance of the whitened fields at ℓ₂ and ℓ₃ with a lens of multipole ℓ₁, as a reduced
bispectrum: `a[d, e]`, eq. 5.20 of arXiv:1101.2234 for even ℓ₁+ℓ₂+ℓ₃.
"""
@inline function _lens_response(white, spectra, use, l1, l2, l3)
    nf = length(use)
    A, B, C = l1 * (l1 + 1), l2 * (l2 + 1), l3 * (l3 + 1)
    two = use[nf] == 2 ? _spin_ratio(l1, l2, l3)[1] : 1.0
    onto2, onto3 = (A + C - B) / 2, (A + B - C) / 2
    spin(X) = X == 1 ? 1.0 : two
    T = eltype(white)
    entry(d, e) = begin
        d <= nf && e <= nf || return zero(T)
        acc = zero(T)
        @inbounds for j in 1:nf, k in 1:nf
            X, Y = use[j], use[k]
            acc += white[d, j, l2-1] * white[e, k, l3-1] *
                   (onto2 * spin(X) * spectra[l3-1, X, Y] + onto3 * spin(Y) * spectra[l2-1, X, Y])
        end
        acc
    end
    SMatrix{2,2,T}(entry(1, 1), entry(2, 1), entry(1, 2), entry(2, 2))
end

"""
Fisher matrix of the intrinsic, the local and the ISW-lensing bispectrum from the Gaussian one of every ℓ₁ and ℓ₃, `gauss`, and the
`overlap` with the response to a lens. The lens of multipole ℓ₁ adds a V aᵀ to the covariance,
V = (c cᵀ + C^φφ)/(2ℓ₁+1) with the correlation c of the whitened fields and the lens, which is inverted exactly.
"""
function _lensed_fisher(gauss, overlap, response, c, φφ)
    n = size(response, 1)
    T = eltype(gauss)
    nf = size(c, 1)
    running, over, α = zeros(T, 3, n), zeros(T, nf, 2, n), zeros(T, n)
    cumulative, F = zeros(T, 3, n), zeros(T, 3, 3)
    for j in 1:n                                        # ℓ₃ = j + 1
        F .= 0
        for i in 1:j                                    # ℓ₁ = i + 1
            running[:, i] .+= view(gauss, :, i, j)
            over[:, :, i] .+= view(overlap, :, :, i, j)
            α[i] += response[i, j]
            f = (view(over, :, 1, i), view(over, :, 2, i), α[i] .* view(c, :, i))
            along = map(x -> dot(x, view(c, :, i)), f)
            F0 = (running[1, i], running[2, i], along[1], running[3, i], along[2], along[3])
            side = tip = zero(T)
            if φφ !== nothing
                v_side = φφ[i] / (2i + 3)
                v_along = v_side + sum(abs2, view(c, :, i)) / (2i + 3)
                side = v_side / (1 + α[i] * v_side)
                tip = 1 / ((2i + 3) * (1 + α[i] * v_along) * (1 + α[i] * v_side))
            end
            m = 0
            for p in 1:3, q in p:3
                m += 1
                F[p, q] += F0[m] - side * dot(f[p], f[q]) - tip * along[p] * along[q]
            end
        end
        cumulative[:, j] .= (F[1, 1], F[1, 2], F[2, 2])
    end
    cumulative, Matrix(Symmetric(F))
end

"(ℓ₁ ℓ₂ ℓ₃; 0 0 0)² for even ℓ₁+ℓ₂+ℓ₃ inside the triangle."
function _wigner3j000_squared(l1, l2, l3)
    J = l1 + l2 + l3
    g = J ÷ 2
    exp(_logfact(J - 2l1) + _logfact(J - 2l2) + _logfact(J - 2l3) - _logfact(J + 1) +
        2 * (_logfact(g) - _logfact(g - l1) - _logfact(g - l2) - _logfact(g - l3)))
end

