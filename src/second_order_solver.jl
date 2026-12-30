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
massless neutrinos and a cosmological constant. Anything else is refused, not approximated.
"""

using LinearAlgebra: lu!, ldiv!, mul!, Diagonal, eigen, SymTridiagonal
using QuadGK: gauss

# --- time nodes ---------------------------------------------------------------------------

# Radau IIA, three stages, order 5: Σ b c^(q-1) = 1/q for q ≤ 5 and stage order 3.
const _RADAU_C = ((4 - sqrt(6)) / 10, (4 + sqrt(6)) / 10, 1.0)
const _RADAU_A = [(88-7sqrt(6))/360 (296-169sqrt(6))/1800 (-2+3sqrt(6))/225
    (296+169sqrt(6))/1800 (88+7sqrt(6))/360 (-2-3sqrt(6))/225
    (16-sqrt(6))/36 (16+sqrt(6))/36 1/9]

"Background quantities at the collocation points `[stage, step]` and at the step ends."
struct SecondOrderTimes
    x::Vector{Float64}             # step edges in ln a
    h::Vector{Float64}
    xs::Matrix{Float64}            # stage points
    τ::Matrix{Float64}
    a::Matrix{Float64}
    ℋ::Matrix{Float64}
    κ̇::Matrix{Float64}
    # 8πG a² ρ_s, in 1/Mpc²
    ργ::Matrix{Float64}
    ρν::Matrix{Float64}
    ρb::Matrix{Float64}
    ρc::Matrix{Float64}
end

"The background at the starting time alone, in the same form."
function _start_time(bg::BackgroundCache, x0)
    a, w = exp(x0), 3 * Constants.H0_in_invMpc(bg.cosmo.h)^2
    one1(v) = fill(float(v), 1, 1)
    SecondOrderTimes([x0], Float64[], one1(x0), one1(bg.η(x0)), one1(a), one1(bg.ℋ(x0)),
        one1(bg.κ̇(x0)), one1(w * bg.Ω.γ / a^2), one1(w * bg.Ω.ν / a^2), one1(w * bg.Ω.b / a),
        one1(w * bg.Ω.c / a))
end

"""
Steps in conformal time: a fixed fraction `early` of τ while τ is small, `dτ` across
recombination, and growing by the factor `growth` per step after `τ_free`, when only the slow
evolution of the potentials is left to follow.
"""
function SecondOrderTimes(bg::BackgroundCache; a_start=1e-8, dτ=1.5, early=0.08,
    τ_free=650.0, growth=1.04, step_max=Inf)
    c = bg.cosmo
    H0 = Constants.H0_in_invMpc(c.h)
    edges = [log(a_start)]
    step = Inf
    while edges[end] < 0
        x = edges[end]
        τ = bg.η(x)
        want = τ < τ_free ? min(early * τ, dτ) : min(growth * step, step_max)
        step = want
        # dτ = dx/ℋ, corrected once for the change of ℋ over the step
        dx = want * bg.ℋ(x)
        dx = want * bg.ℋ(min(x + dx / 2, 0.0))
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
        three_H0² * bg.Ω.b ./ a, three_H0² * bg.Ω.c ./ a)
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
    n::Int
end

function HelicityLayout(m::Int, lmax_I::Int, lmax_E::Int, lmax_N::Int)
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
    HelicityLayout(m, lmax_I, lmax_E, lmax_N, iI, iE, iB, iN, b0, b1, c0, c1, g, gdot, n)
end

"""
    _so_operator!(A, L, k, t, i, j)

Fill `A` with the linear operator of dy/dτ at collocation point `(i, j)`: Pettinari's thesis
(4.144)-(4.147) for the radiation, (5.16) for the matter, and the Einstein equations (5.2)-(5.5)
with Ψ eliminated through the anisotropic-stress constraint. The hierarchies are closed with the
free-streaming relations (5.10) (Pitrou, Uzan & Bernardeau, arXiv:1003.0481, appendix D).
"""
function _so_operator!(A::Matrix{Float64}, L::HelicityLayout, k, t::SecondOrderTimes, i, j)
    fill!(A, 0.0)
    m = L.m
    ℋ, κ̇, τ = t.ℋ[i, j], t.κ̇[i, j], t.τ[i, j]
    ργ, ρν, ρb, ρc = t.ργ[i, j], t.ρν[i, j], t.ρb[i, j], t.ρc[i, j]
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
        ψ = zeros(L.n)
        ψ[L.g] = 1
        ψ[L.iI+2] = -ργ / (5k^2)
        ψ[L.iN+2] = -ρν / (5k^2)
        φ̇ = -ℋ .* ψ
        φ̇[L.g] -= k^2 / (3ℋ)
        for (v, ρ) in ((L.iI, ργ), (L.iN, ρν), (L.b0, ρb), (L.c0, ρc))
            φ̇[v] -= ρ / (6ℋ)
        end
        row!(L.g, φ̇, 1)
        for (v, w0, v1, w1) in ((L.iI, 4, L.iI + 1, 4), (L.iN, 4, L.iN + 1, 4),
            (L.b0, 3, L.b1, 3), (L.c0, 3, L.c1, 3))
            row!(v, φ̇, w0)
            row!(v1, ψ, w1 * k)
        end
        A[L.b0, L.b1] -= k / 3
        A[L.c0, L.c1] -= k / 3
    elseif m == 1
        ω̇ = zeros(L.n)
        ω̇[L.g] = -2ℋ
        ω̇[L.iI+2] = 2sqrt(3) / (15k) * ργ
        ω̇[L.iN+2] = 2sqrt(3) / (15k) * ρν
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
        A[L.iI+2, L.gdot] += 4
        A[L.iN+2, L.gdot] += 4
    end
    A
end

"""
Assemble and factorize the stage system of one step,

    Z_i - h Σ_j a_ij f_j A_j Z_j = y₀ + h Σ_j a_ij f_j S_j,      f = 1/ℋ,

whose solution is the state at the three collocation points; the last one is the step end.
"""
function _so_factorize!(M, A, L::HelicityLayout, k, t::SecondOrderTimes, j)
    n, h = L.n, t.h[j]
    for q in 1:3
        _so_operator!(A, L, k, t, q, j)
        for p in 1:3
            w = h * _RADAU_A[p, q] / t.ℋ[q, j]
            @views M[(p-1)*n+1:p*n, (q-1)*n+1:q*n] .= .-w .* A
        end
    end
    @inbounds for d in 1:3n
        M[d, d] += 1
    end
    lu!(M)
end

# --- first order --------------------------------------------------------------------------

"""
First-order modes on the wavenumber grid `k` at every collocation point.

`f[v, ik, i, j]` holds the variables that the quadratic sources use, with v from
[`_first_order_slots`](@ref).
"""
struct FirstOrderModes
    k::Vector{Float64}
    lmax::Int                       # multipoles kept for the sources
    f::Array{Float64,4}
    f0::Array{Float64,4}            # the same at the starting time, `[v, ik, 1, 1]`
end

const _FO_φ, _FO_ψ, _FO_φ̇, _FO_δb, _FO_δe, _FO_vb, _FO_δc, _FO_vc, _FO_vγ, _FO_ρd = 1:10
const _FO_HEAD = 10
"Slots of I_ℓ, E_ℓ and N_ℓ (ℓ = 0:lmax) after the scalar variables."
_first_order_slots(lmax) = (I=_FO_HEAD + 1, E=_FO_HEAD + 2 + lmax, N=_FO_HEAD + 3 + 2lmax,
    n=_FO_HEAD + 3 * (lmax + 1))

"Adiabatic initial state of a first-order mode, per unit ℛ (Ma & Bertschinger eq. 98)."
function _so_first_initial(L::HelicityLayout, k, bg, x0)
    Ω = bg.Ω
    fν = Ω.ν / (Ω.γ + Ω.ν)
    τ = bg.η(x0)
    ψ = 10 / (15 + 4fν)
    y = zeros(L.n)
    y[L.g] = (1 + 0.4fν) * ψ
    y[L.iI] = y[L.iN] = -2ψ
    y[L.b0] = y[L.c0] = -1.5ψ
    u = k * τ * ψ / 2
    y[L.iI+1] = y[L.iN+1] = 4u
    y[L.b1] = y[L.c1] = 3u
    y[L.iN+2] = 2 / 3 * (k * τ)^2 * ψ
    y
end

"Integrate one first-order mode; returns the state at every collocation point `[v, stage, step]`."
function _so_first_mode(L::HelicityLayout, k, bg, t::SecondOrderTimes)
    n, nt = L.n, length(t.h)
    out = Array{Float64}(undef, n, 3, nt)
    M, A = zeros(3n, 3n), zeros(n, n)
    y = _so_first_initial(L, k, bg, t.x[1])
    Z = zeros(3n)
    for j in 1:nt
        F = _so_factorize!(M, A, L, k, t, j)
        for p in 0:2
            Z[p*n+1:(p+1)*n] .= y
        end
        ldiv!(F, Z)
        out[:, :, j] .= reshape(Z, n, 3)
        y .= @view Z[2n+1:3n]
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
        ψ = y[L.g] - (t.ργ[i, j] * y[L.iI+2] + t.ρν[i, j] * y[L.iN+2]) / (5k^2) + qψ
        ρδ = t.ργ[i, j] * y[L.iI] + t.ρν[i, j] * y[L.iN] + t.ρb[i, j] * y[L.b0] + t.ρc[i, j] * y[L.c0]
        φ̇ = -ℋ * ψ - k^2 / (3ℋ) * y[L.g] - (ρδ + QTT) / (6ℋ)
    end
    ψ, φ̇
end

"""
    first_order_modes(bg, t; ks, lmax = 14, lmax_ν = 17, lmax_src = 9, with_δe = true)

First-order modes for the quadratic sources, on the collocation points of `t`.
`with_δe` adds the perturbation of the free-electron density (`perturbed_recombination`);
without it δ_e = δ_b.
"""
function first_order_modes(bg::BackgroundCache, t::SecondOrderTimes; ks, lmax=14, lmax_ν=17,
    lmax_src=9, with_δe=true)
    L = HelicityLayout(0, lmax, lmax, lmax_ν)
    lmax_src <= min(lmax, lmax_ν) || throw(ArgumentError("lmax_src exceeds the hierarchy"))
    s = _first_order_slots(lmax_src)
    nt = length(t.h)
    t0 = _start_time(bg, t.x[1])
    f = Array{Float64}(undef, s.n, length(ks), 3, nt)
    f0 = Array{Float64}(undef, s.n, length(ks), 1, 1)
    function record!(o, y, k, t, i, j, δe)
        ψ, φ̇ = _so_potentials(y, L, k, t, i, j)
        o[_FO_φ], o[_FO_ψ], o[_FO_φ̇] = y[L.g], ψ, φ̇
        o[_FO_δb], o[_FO_δc], o[_FO_δe] = y[L.b0], y[L.c0], δe
        # velocity potentials: u = -k·v
        o[_FO_vb], o[_FO_vc] = -y[L.b1] / 3k, -y[L.c1] / 3k
        o[_FO_vγ] = -y[L.iI+1] / 4k
        o[_FO_ρd] = t.ργ[i, j] * y[L.iI+1] + t.ρν[i, j] * y[L.iN+1] +
                    t.ρb[i, j] * y[L.b1] + t.ρc[i, j] * y[L.c1]
        for l in 0:lmax_src
            o[s.I+l] = y[L.iI+l]
            o[s.E+l] = l < 2 ? 0.0 : y[L.iE+l]
            o[s.N+l] = y[L.iN+l]
        end
    end
    _with_serial_blas() do
        Threads.@threads :greedy for ik in length(ks):-1:1
            k = ks[ik]
            Y = _so_first_mode(L, k, bg, t)
            δe = with_δe ? _so_electron_density(L, Y, k, bg, t) : view(Y, L.b0, :, :)
            y0 = _so_first_initial(L, k, bg, t.x[1])
            record!(view(f0, :, ik, 1, 1), y0, k, t0, 1, 1, y0[L.b0])
            for j in 1:nt, i in 1:3
                record!(view(f, :, ik, i, j), view(Y, :, i, j), k, t, i, j, δe[i, j])
            end
        end
    end
    FirstOrderModes(collect(float.(ks)), lmax_src, f, f0)
end

"""
δ_e = δn_e/n_e of one first-order mode at the collocation points. The inputs of the
recombination equations are read between the points with the collocation polynomial.
"""
function _so_electron_density(L::HelicityLayout, Y, k, bg, t::SecondOrderTimes)
    nt = length(t.h)
    y0 = _so_first_initial(L, k, bg, t.x[1])
    pick(y, ψ, φ̇) = (y[L.b0], k * y[L.b1] / 3, y[L.iI], ψ, φ̇)
    V = Array{Float64}(undef, 5, 4, nt)             # values at 0, c₁, c₂, 1 of every step
    t0 = _start_time(bg, t.x[1])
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
        v = ntuple(c -> sum(w[p] * V[c, p, j] for p in 1:4), 5)
        (; a=exp(x), ℋ_=bg.ℋ(x), δ_b=v[1], θ_b=v[2], δ_γ=v[3], ψ=v[4], φ̇=v[5])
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
    products::Matrix{Float64}       # [t, term]
end

"Four-point Lagrange rule that reads the first-order grid at the wavenumbers `ks`."
function _cubic_rule(kgrid, ks)
    index, weight = zeros(Int, 4, length(ks)), zeros(4, length(ks))
    for (q, k) in enumerate(ks)
        kgrid[1] * (1 - 1e-10) <= k <= kgrid[end] * (1 + 1e-10) || throw(ArgumentError(
            "k = $k lies outside the first-order grid"))
        idx, w = _lagrange4(kgrid, k)
        index[:, q] .= idx
        weight[:, q] .= w
    end
    index, weight
end

const _LEG_PAIRS = ((1, 1), (2, 2), (1, 2), (2, 1))

function TriangleSet(k::Real, m::Int, k1::AbstractVector, k2::AbstractVector, kgrid, lmax::Int;
    lmax_los::Int=0)
    nt = length(k1)
    i1, w1 = _cubic_rule(kgrid, k1)
    i2, w2 = _cubic_rule(kgrid, k2)
    v() = zeros(nt)
    products = m == 0 && lmax_los > 0 ? _product_terms(lmax_los, lmax) : NTuple{3,Int}[]
    s = TriangleSet(float(k), m, collect(float.(k1)), collect(float.(k2)),
        Int32.(i1), w1, Int32.(i2), w2, lmax, v(), v(), v(), v(), v(), v(), v(),
        zeros(nt, lmax + 2), zeros(nt, lmax + 2),
        (zeros(nt, lmax + 1, 4) for _ in 1:3)..., products, zeros(nt, length(products)))
    rot = zeros(lmax + 2, 2lmax + 5, 2)
    μs = m == 0 ? (-lmax-1:lmax+1) : (-1:m+1)
    off = lmax + 3
    first_weight, weights = _product_weights(products)
    powers_of_s12 = zeros(lmax + 1)
    for q in 1:nt
        a, b = s.k1[q], s.k2[q]
        abs(a - b) <= k * (1 + 1e-12) && k <= (a + b) * (1 + 1e-12) ||
            throw(DomainError((a, b, k), "the wavenumbers do not form a triangle"))
        # cosines of the angles to k
        c1 = clamp((k^2 + (a - b) * (a + b)) / (2k * a), -1.0, 1.0)
        c2 = clamp((k^2 - (a - b) * (a + b)) / (2k * b), -1.0, 1.0)
        area = ((a + b) + k) * max(k - (a - b), 0.0) * max(k + (a - b), 0.0) * max((a + b) - k, 0.0)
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
            powers_of_s12[μ+1] = s12^μ
        end
        _rotated_products!(view(s.products, q, :), products, first_weight, weights, rot, off, powers_of_s12)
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

"""
Angular weights of the terms (L, l₁, l₂), for the azimuthal numbers μ = 0 … min(l₁, l₂) of the
first factor; those of term `n` start at `first_weight[n]`. The factor 2 is for -μ.
"""
function _product_weights(terms)
    first_weight = cumsum([1; [min(l1, l2) + 1 for (_, l1, l2) in terms]])
    weights = zeros(first_weight[end] - 1)
    for (n, (L, l1, l2)) in enumerate(terms), μ in 0:min(l1, l2)
        weights[first_weight[n]+μ] = (μ == 0 ? 1 : 2) * ((2L + 1) * (isodd((L - l1 - l2) ÷ 2) ? -1.0 : 1.0) *
                                      _wigner3j(l1, l2, L, 0, 0, 0) * _wigner3j(l1, l2, L, μ, -μ, 0))
    end
    first_weight, weights
end

"The product of the two rotated harmonics of one triangle, projected on every term."
function _rotated_products!(out, terms, first_weight, weights, rot, off, powers)
    for (n, (_, l1, l2)) in enumerate(terms)
        acc = 0.0
        for μ in 0:min(l1, l2)
            acc += weights[first_weight[n]+μ] * rot[l1+1, μ+off, 1] * rot[l2+1, -μ+off, 2] * powers[μ+1]
        end
        out[n] = acc
    end
end

"Pairs of first-order multipoles that contribute to multipole L of a product, `(L, l₁, l₂)`."
_product_terms(Lmax, lmax) = [(L, l1, l2) for L in 0:Lmax for l1 in 0:lmax for l2 in 0:lmax
                              if iseven(L + l1 + l2) && abs(l1 - l2) <= L <= l1 + l2]

"First-order variables of both legs at one collocation point, `[t, v]`."
function _read_legs!(g1, g2, s::TriangleSet, f::Array{Float64,4}, i, j)
    @inbounds for v in axes(f, 1)
        for (g, index, weight) in ((g1, s.index1, s.weight1), (g2, s.index2, s.weight2))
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

const _NO_COLLISION = zeros(0, 0)

"""
    _so_sources!(S, s, L, g1, g2, t, i, j; aux)

Right-hand side of the second-order equations (dy/dτ) that is quadratic in first-order
quantities, for every triangle: `S[v, t]`. `aux[t, :]` returns the quadratic part of Ψ and
Q_TT, which are needed to rebuild the potentials from the state; `C[ℓ+1, t]`, if given, the
quadratic part of the photon collision term per unit optical depth.
"""
function _so_sources!(S::Matrix{Float64}, s::TriangleSet, L::HelicityLayout, g1, g2,
    t::SecondOrderTimes, i, j; aux::Matrix{Float64}, C::Matrix{Float64}=_NO_COLLISION,
    lmax_src=s.lmax - 1)
    fill!(S, 0.0)
    keep = length(C) > 0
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
        ub1(l) = l == 1 ? -s.ξ1[q] * vb1 : 0.0
        ub2(l) = l == 1 ? -s.ξ2[q] * vb2 : 0.0
        fE1(l) = l > s.lmax || l < 0 ? 0.0 : g1[q, sl.E+l]
        fE2(l) = l > s.lmax || l < 0 ? 0.0 : g2[q, sl.E+l]

        # --- Liouville, intensity-like hierarchies (photons and neutrinos)
        for (slot, i0, top, photon) in ((sl.I, L.iI, L.lmax_I, true), (sl.N, L.iN, L.lmax_N, false))
            f1(l) = l > s.lmax || l < 0 ? 0.0 : g1[q, slot+l]
            f2(l) = l > s.lmax || l < 0 ? 0.0 : g2[q, slot+l]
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
        I1(l) = l > s.lmax || l < 0 ? 0.0 : g1[q, sl.I+l]
        I2(l) = l > s.lmax || l < 0 ? 0.0 : g2[q, sl.I+l]
        x1, x2 = ψ1 + δe1, ψ2 + δe2
        π1, π2 = I1(2) - r6 * fE1(2), I2(2) - r6 * fE2(2)
        c0 = (4 / 3) * k1k2 * (vb1 * (vγ2 - vb2) + vb2 * (vγ1 - vb1))
        m == 0 && (S[L.iI, q] += κ̇ * c0)
        keep && (C[1, q] = c0)
        c1m = 0.0
        for l in max(m, 1):min(L.lmax_I, lmax_src)
            a = l + 1
            e1 = l == 1 ? 4ub1(1) - I1(1) * s.r1[q, a] : -I1(l) * s.r1[q, a] + (l == 2) * π1 * s.r1[q, a] / 10
            e2 = l == 1 ? 4ub2(1) - I2(1) * s.r2[q, a] : -I2(l) * s.r2[q, a] + (l == 2) * π2 * s.r2[q, a] / 10
            M12, M21 = s.Cm[q, a, 3], s.Cm[q, a, 4]
            gain = l == 1 ? 3 * (M12 * u01 * I2(0) + M21 * u02 * I1(0)) - 4 * (δb1 * ub2(1) + δb2 * ub1(1)) :
                   l == 2 ? M12 * u01 * (7u02 - I2(1) / 2) + M21 * u02 * (7u01 - I1(1) / 2) :
                   l == 3 ? (M12 * u01 * π2 + M21 * u02 * π1) / 2 : 0.0
            Cl = gain + x1 * e2 + x2 * e1 + u01 * (M12 * I2(l - 1) - s.Cp[q, a, 3] * I2(l + 1)) +
                u02 * (M21 * I1(l - 1) - s.Cp[q, a, 4] * I1(l + 1))
            S[L.iI+l, q] += κ̇ * Cl
            keep && l < size(C, 1) && (C[l+1, q] = Cl)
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
                   l == 3 ? -r6 / 2 * dm * (M12 * u01 * π2 + M21 * u02 * π1) : 0.0
            S[L.iE+l, q] += κ̇ * (gain + x1 * e2 + x2 * e1 +
                                 u01 * (dm * M12 * fE2(l - 1) - dp * s.Cp[q, a, 3] * fE2(l + 1)) +
                                 u02 * (dm * M21 * fE1(l - 1) - dp * s.Cp[q, a, 4] * fE1(l + 1)))
            if L.iB > 0
                D12, D21 = s.D0[q, a, 3], s.D0[q, a, 4]
                bgain = l == 2 ? -r6 / 5 * (D12 * u01 * π2 + D21 * u02 * π1) : 0.0
                S[L.iB+l, q] += κ̇ * (bgain + D12 * u01 * fE2(l) + D21 * u02 * fE1(l))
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
            if m == 0
                qψ = -3QSS / (2k^2) - ρ2 / (5k^2)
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
start from zero: there are no primordial ones.
"""
function _so_initial!(Y, s::TriangleSet, L::HelicityLayout, g1, g2, t0::SecondOrderTimes, S, aux)
    fill!(Y, 0.0)
    L.m == 0 || return Y
    k, ℋ, τ = s.k, t0.ℋ[1], t0.τ[1]
    ργ, ρν, ρb, ρc = t0.ργ[1], t0.ρν[1], t0.ρb[1], t0.ρc[1]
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
        b0 = 0.75 * (I0 - δR1 * δR2 / 4)     # 1 + δ_M = (1 + δ_R)^(3/4)
        δM1, δM2 = g1[q, _FO_δb], g2[q, _FO_δb]
        u1, u2 = -s.ζ1[q] * v1, -s.ζ2[q] * v2
        uδR, uδM = u1 * δR2 + u2 * δR1, u1 * δM2 + u2 * δM1
        ζ1, ζ2 = s.ζ1[q], s.ζ2[q]
        QST = 2 * (2ψ1 * ψ2 * ℋ * (ζ1 + ζ2) - 2ψ1 * φ2 * ℋ * ζ1 - 2ψ2 * φ1 * ℋ * ζ2) +
              ζ1 / k1 * g1[q, _FO_ρd] * (ψ2 + φ2) / 3 + ζ2 / k2 * g2[q, _FO_ρd] * (ψ1 + φ1) / 3
        u = (2k / ℋ * (ψ - QST / (2k * ℋ)) - 3ΩM * uδM - 4ΩR * uδR) / (3ΩM + 4ΩR)
        Y[L.g, q] = φ
        Y[L.iI, q] = Y[L.iN, q] = I0
        Y[L.b0, q] = Y[L.c0, q] = b0
        Y[L.iI+1, q] = Y[L.iN+1, q] = 4 * (u + uδR)
        Y[L.b1, q] = Y[L.c1, q] = 3 * (u + uδM)
        Y[L.iI+2, q] = I2
        Y[L.iN+2, q] = 2 / 3 * (k * τ)^2 * ψ + QN2
    end
    Y
end

"""
    _so_evolve(L, s, fo, bg, t; observe)

Integrate all triangles of `s` through all steps. `observe(j, i, Y, aux, g1, g2, C)` is called
at every collocation point with the state `Y[v, triangle]`.
"""
function _so_evolve(observe, L::HelicityLayout, s::TriangleSet, fo::FirstOrderModes, bg,
    t::SecondOrderTimes; stop=length(t.h), lmax_src=s.lmax - 1, lmax_los=0)
    n, nt = L.n, length(s.k1)
    slots = _first_order_slots(s.lmax).n
    g1, g2 = [zeros(nt, slots) for _ in 1:3], [zeros(nt, slots) for _ in 1:3]
    S = [zeros(n, nt) for _ in 1:3]
    aux = [zeros(nt, 2) for _ in 1:3]
    C = [lmax_los > 0 ? zeros(lmax_los + 1, nt) : _NO_COLLISION for _ in 1:3]
    M, A = zeros(3n, 3n), zeros(n, n)
    Z, y = zeros(3n, nt), zeros(n, nt)
    t0 = _start_time(bg, t.x[1])
    _read_legs!(g1[1], g2[1], s, fo.f0, 1, 1)
    _so_sources!(S[1], s, L, g1[1], g2[1], t0, 1, 1; aux=aux[1], lmax_src)
    _so_initial!(y, s, L, g1[1], g2[1], t0, S[1], aux[1])
    for j in 1:stop
        for i in 1:3
            _read_legs!(g1[i], g2[i], s, fo.f, i, j)
            _so_sources!(S[i], s, L, g1[i], g2[i], t, i, j; aux=aux[i], C=C[i], lmax_src)
        end
        F = _so_factorize!(M, A, L, s.k, t, j)
        for p in 1:3
            Zp = @view Z[(p-1)*n+1:p*n, :]
            Zp .= y
            for q in 1:3
                w = t.h[j] * _RADAU_A[p, q] / t.ℋ[q, j]
                Zp .+= w .* S[q]
            end
        end
        ldiv!(F, Z)
        for i in 1:3
            observe(j, i, view(Z, (i-1)*n+1:i*n, :), aux[i], g1[i], g2[i], C[i])
        end
        y .= @view Z[2n+1:3n, :]
    end
    nothing
end

# --- one triangle, for inspection ---------------------------------------------------------

function _so_check_cosmology(c::Cosmology, rec::RecombinationSolution)
    iszero(spatial_curvature_K(c)) || throw(ArgumentError(
        "second order is formulated for flat space: with curvature the modes do not combine as k₁ + k₂ = k"))
    isempty(get_all_species(c, MassiveNeutrinos)) || throw(ArgumentError(
        "second order has massless neutrinos only; build the cosmology with m_ν = 0"))
    _dcdm_params(c) === nothing && _fld_species(c) === nothing && rec.dm === nothing ||
        throw(ArgumentError("second order has photons, baryons, cold dark matter, massless neutrinos and Λ"))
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
"""
function second_order_evolution(c::Cosmology, rec::RecombinationSolution, k1::Real, k2::Real, k::Real;
    m::Int=0, lmax=14, lmax_ν=17, lmax_src=9, with_δe=true, dτ=1.5, early=0.08, τ_free=650.0,
    growth=1.02, a_start=1e-8)
    _so_check_cosmology(c, rec)
    bg = BackgroundCache(c, rec)
    t = SecondOrderTimes(bg; a_start, dτ, early, τ_free, growth)
    # four nodes tight around each leg read it exactly at the leg itself
    ks = sort(unique(vcat([q .* [1.0, 1.0001, 1.0002, 1.0003] for q in (k1, k2)]...)))
    fo = first_order_modes(bg, t; ks, lmax, lmax_ν, lmax_src, with_δe)
    L = HelicityLayout(m, lmax, lmax, lmax_ν)
    s = TriangleSet(k, m, [k1], [k2], ks, lmax_src)
    nt = length(t.h)
    state = zeros(L.n, nt)
    Ψ, residual = zeros(nt), zeros(nt)
    _with_serial_blas() do
        _so_evolve(L, s, fo, bg, t) do j, i, Y, aux, g1, g2, C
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
            ρd = t.ργ[i, j] * Y[L.iI+1, 1] + t.ρν[i, j] * Y[L.iN+1, 1] +
                 t.ρb[i, j] * Y[L.b1, 1] + t.ρc[i, j] * Y[L.c1, 1]
            terms = (2k * φ̇, 2k * t.ℋ[i, j] * ψ, -Q, -ρd / 3)
            residual[j] = sum(terms) / maximum(abs, terms)
        end
    end
    multipoles(i0, lo, hi) = i0 == 0 && lo == 2 ? zeros(0, nt) :
                             [l < lo ? 0.0 : state[i0+l, j] for l in 0:hi, j in 1:nt]
    row(i) = i == 0 ? Float64[] : state[i, :]
    metric = m == 0 ? (; Φ=row(L.g), Ψ, constraint=residual) : m == 1 ? (; ω=row(L.g)) :
             (; γ=row(L.g), γ̇=row(L.gdot))
    (; a=t.a[3, :], τ=t.τ[3, :], metric...,
        I=multipoles(L.iI, m, lmax), E=multipoles(L.iE, max(2, m), lmax),
        B=multipoles(L.iB, max(2, m), lmax), N=multipoles(L.iN, m, lmax_ν),
        b0=row(L.b0), b1=row(L.b1), c0=row(L.c0), c1=row(L.c1))
end

# --- line of sight ------------------------------------------------------------------------

"""
Sources of the photon intensity today, for m = 0.

The unknown of the line of sight is Δ̃ = ln(1 + Δ) (Huang & Vernizzi, arXiv:1212.3573): the
logarithm removes the products of the redshift with the intensity, which would otherwise have
to be followed along the whole path. Its multipoles today are

    Δ̃_ℓ(k) = (2ℓ+1) ∫dτ Σ_L S_L(k, τ) 𝒥_Lℓ(k(τ₀ - τ)),

where S contains the visibility function. Along its path a photon changes its energy by
d ln E/dτ = -d ln N/dτ + ∂(ln N - ln A)/∂τ, with N the lapse and A the scale of space, so ln N
appears at last scattering and the rest is the integrated Sachs-Wolfe effect. The integral is
then taken along the unperturbed path. Lensing and time delay, which are the displacement of
the point of emission, are not included here; [`_path_effects`](@ref) computes them.
Dropping the products of the potentials with the gradient of Δ in the Boltzmann equation
instead would leave half of the time delay in the source, and break the squeezed limit.

`S[L+1, column, n]` holds the sources of one wavenumber at the time nodes `n`, already
multiplied by the integration weights.
"""
struct LineOfSightTimes
    steps::UnitRange{Int}
    τ::Vector{Float64}
    w::Matrix{Float64}          # integration weights ∫dτ, [stage, step]
    e::Matrix{Float64}          # exp(-κ)
end

function LineOfSightTimes(bg, t::SecondOrderTimes; τ_max=Inf, κ_max=30.0)
    # optical depth to today, with the collocation polynomial of every step
    κ = zeros(3, length(t.h))
    after = 0.0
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
    S = zeros(3, length(fo.k), length(los.τ))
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

"Adds Δ₁Δ₂ - Δ₁g₂ - Δ₂g₁ to the sources, with g the source of the first-order Thomson term."
function _add_products!(S, s::TriangleSet, g1, g2, first_I, gain1, gain2, factor)
    for (a, (L, l1, l2)) in enumerate(s.product_terms)
        c1, c2 = min(l1, 2) + 1, min(l2, 2) + 1
        @inbounds @simd for q in axes(S, 1)
            A, B = g1[q, first_I+l1], g2[q, first_I+l2]
            v = A * B
            v -= ifelse(l2 <= 2, A * gain2[q, c2], 0.0)
            v -= ifelse(l1 <= 2, B * gain1[q, c1], 0.0)
            S[q, L+1] += factor * s.products[q, a] * v
        end
    end
end

"Second-order sources of every triangle of `s`: `[t, L+1, n]`, L = 0 … `lmax_los`."
function _second_order_los(L::HelicityLayout, s::TriangleSet, fo::FirstOrderModes, bg,
    t::SecondOrderTimes, los::LineOfSightTimes; lmax_los)
    L.m == 0 || throw(ArgumentError("the line of sight is implemented for m = 0"))
    nt, k, r6 = length(s.k1), s.k, sqrt(6)
    S = zeros(nt, lmax_los + 1, length(los.τ))
    sl = _first_order_slots(s.lmax)
    P = zeros(4, nt)                 # logarithm of the lapse, for its time derivative
    gain1, gain2 = zeros(nt, 3), zeros(nt, 3)              # sources of the first-order Thomson term
    j0 = first(los.steps)
    _so_evolve(L, s, fo, bg, t; stop=last(los.steps), lmax_los) do j, i, Y, aux, g1, g2, C
        j >= j0 - 1 || return
        j == j0 - 1 && i < 3 && return
        i == 1 && (P[1, :] .= @view P[4, :])
        w, e, κ̇ = los.w[i, j], los.e[i, j], t.κ̇[i, j]
        n = 3(j - j0) + i
        @inbounds for q in 1:nt
            y = view(Y, :, q)
            ψ, φ̇ = _so_potentials(y, L, k, t, i, j, aux[q, 1], aux[q, 2])
            φ1, φ2, ψ1, ψ2 = g1[q, _FO_φ], g2[q, _FO_φ], g1[q, _FO_ψ], g2[q, _FO_ψ]
            p = ψ - 2ψ1 * ψ2                     # ln of the lapse
            P[i+1, q] = p
            j >= j0 || continue
            S[q, 1, n] = w * e * (κ̇ * (y[L.iI] + C[1, q] + 4p) +
                                  4φ̇ + 8 * (φ1 * g2[q, _FO_φ̇] + φ2 * g1[q, _FO_φ̇]))
            S[q, 2, n] = w * e * κ̇ * (4 / 3 * y[L.b1] + C[2, q])
            S[q, 3, n] = w * e * κ̇ * ((y[L.iI+2] - r6 * y[L.iE+2]) / 10 + C[3, q])
            for l in 3:lmax_los
                S[q, l+1, n] = w * e * κ̇ * C[l+1, q]
            end
            gain1[q, 1], gain2[q, 1] = g1[q, sl.I], g2[q, sl.I]
            gain1[q, 2], gain2[q, 2] = -4s.k1[q] * g1[q, _FO_vb], -4s.k2[q] * g2[q, _FO_vb]
            gain1[q, 3] = (g1[q, sl.I+2] - r6 * g1[q, sl.E+2]) / 10
            gain2[q, 3] = (g2[q, sl.I+2] - r6 * g2[q, sl.E+2]) / 10
        end
        j >= j0 && _add_products!(view(S, :, :, n), s, g1, g2, sl.I, gain1, gain2, w * e * κ̇)
        if i == 3 && j >= j0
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

"`[iq, L+1, n, iℓ]`: 𝒥_Lℓ(q(τ₀ - τ_n))."
function _projection_table(ℓs, Lmax, qs, distance)
    out = zeros(length(qs), Lmax + 1, length(distance), length(ℓs))
    coefficients = [_projection_coefficients(Lmax, ℓ) for ℓ in ℓs]
    top = maximum(ℓs) + Lmax
    Threads.@threads for n in eachindex(distance)
        j = zeros(top + 1)
        for (iq, q) in enumerate(qs)
            _spherical_bessels!(j, q * distance[n])
            for (iℓ, ℓ) in enumerate(ℓs), L in 0:Lmax
                c = coefficients[iℓ][L+1]
                acc = 0.0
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
    IntrinsicBispectrum

Result of [`intrinsic_bispectrum`](@ref). `Cℓ[ℓ-1]` is the first-order temperature spectrum in
units of (ΔT/T)². `leg[i₁, ℓ₂-1, i₃]` is the contribution in which the multipole `ℓs[i₃]` is
second order; ℓ₂ takes every value, the other two the values `ℓs`. `leg` is stored for even
ℓ₁+ℓ₂+ℓ₃ inside the triangle and is symmetric in its first-order multipoles only as far as the
calculation is accurate. `delay` and `lensing` hold the two effects of the potentials along the
line of sight, `[ℓ-1, ℓ′-1]`, see [`_path_effects`](@ref). The local shape is kept as its separable
factors `α`, `β` `[r, ℓ-1]`.

[`reduced_bispectrum`](@ref) evaluates both shapes at any triple.
"""
struct IntrinsicBispectrum
    ℓs::Vector{Int}
    ℓmax::Int
    Cℓ::Vector{Float64}
    leg::Array{Float64,3}
    delay::Matrix{Float64}
    lensing::Matrix{Float64}
    α::Matrix{Float64}
    β::Matrix{Float64}
    index::Matrix{Int}          # interpolation in the nodes, for ℓ = 2 … ℓmax
    weight::Matrix{Float64}
end

# --- exact angular projection of a kernel K(k₁, k₂, k₃) -------------------------------------

"""
Coefficients of the projection of P_L(k̂·q̂) onto a plane wave seen at multipole ℓ,

    𝒬_ℓLM(x) = i^(L-ℓ) ½∫dμ P̂_ℓM P̂_LM e^(ixμ) = Σ_l c[M+1, (l - |ℓ-L|)÷2 + 1] j_l(x),

with l = |ℓ-L|, |ℓ-L|+2, …, ℓ+L and P̂_ℓM = [(ℓ-M)!/(ℓ+M)!]^½ P_ℓ^M. The products of two 3j
symbols they contain are products of components of the eigenvectors of (J₁+J₂)² in the basis
|M, -M⟩, a small symmetric tridiagonal matrix, which gives them to rounding accuracy.
"""
function _plane_wave_coefficients(ℓ::Int, L::Int)
    top = min(ℓ, L)
    diagonal = [L * (L + 1.0) - 2.0 * M^2 for M in -top:top]
    off = [sqrt(float((ℓ + M) * (ℓ - M + 1)) * float((L + M) * (L - M + 1))) for M in -top+1:top]
    # eigenvalues l(l+1) - ℓ(ℓ+1), ascending in l
    V = top == 0 ? ones(1, 1) : eigen(SymTridiagonal(diagonal, off)).vectors
    c = zeros(top + 1, top + 1)
    for (n, l) in enumerate(abs(ℓ - L):2:ℓ+L), M in 0:top
        v = @view V[:, 2n-1]
        phase = isodd((L - ℓ + l) ÷ 2 + M) ? -1.0 : 1.0
        c[M+1, n] = phase * v[top+1] * v[top+1+M]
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
"""
function _project_kernel(kernel, ks, ℓs, qs, wq, basis, g::Matrix{Float64}, distance, rs, wr;
    lmax_los, D, base, block=48)
    nk, nℓ, nr = length(ks), length(ℓs), length(rs)
    support = [findfirst(!iszero, view(basis, :, n)):findlast(!iszero, view(basis, :, n)) for n in 1:nk]
    λmax = _angular_order(ks[end], ks[end], D, base)
    top = max(size(g, 2) + 1, last(ℓs) + λmax)
    coefficients = Matrix{Matrix{Float64}}(undef, λmax + 1, nℓ)
    Threads.@threads for iℓ in 1:nℓ
        for λ in 0:λmax
            coefficients[λ+1, iℓ] = _plane_wave_coefficients(ℓs[iℓ], λ)
        end
    end
    measure = wq .* qs .^ 2
    β = zeros(nr, size(g, 2))
    # first-order leg ℓ₁ with angular factor (λ, M): legs[λ+1][n - n_λ + 1, r, M+1, ℓ₁], for the
    # nodes n ≥ n_λ whose angular order reaches λ
    first_node = [findfirst(k -> _angular_order(k, ks[end], D, base) >= λ, ks) for λ in 0:λmax]
    table = _projection_table(ℓs, lmax_los, qs, distance)
    rules = Dict(N => _legendre_rule(N) for N in base+1:λmax+1)
    # the source summed over time and L on the leg ℓ₃: [n₃][λ+1][n₁ - first + 1, q, ℓ₃], q in support[n₃]
    projected = Vector{Vector{Array{Float64,3}}}(undef, nk)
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
            flat = reshape(kernel(k3, k1s, k2s), length(k1s), :)
            use = support[n3]
            # the kernel has a part ∝ 1/k₃² (inverse Laplacians): interpolate k₃² × kernel
            scale = measure[use] .* basis[use, n3] .* (k3 ./ qs[use]) .^ 2
            moments = map(0:maximum(orders)) do λ                            # [n₁, (L, n)]
                first1 = findfirst(>=(λ), orders)
                out = zeros(nk - first1 + 1, size(flat, 2))
                for n1 in first1:nk
                    cols = first_column[n1]:first_column[n1]+orders[n1]
                    mul!(view(out, n1 - first1 + 1, :), view(flat, cols, :)',
                        view(rules[orders[n1]+1].moments, :, λ + 1), 0.25, 0.0)
                end
                out
            end
            projected[n3] = [zeros(size(moment, 1), length(use), nℓ) for moment in moments]
            for l3 in 1:nℓ
                left = scale .* reshape(view(table, use, :, :, l3), length(use), :)    # a copy, for BLAS
                for (moment, out) in zip(moments, projected[n3])
                    mul!(view(out, :, :, l3), moment, left')
                end
            end
        end
    end
    # one block of distances at a time
    A = zeros(nℓ, nr, λmax + 1, nℓ)                  # [ℓ₁, r, M+1, ℓ₃]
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
            Threads.@threads for i2 in axes(β, 2)
                mul!(view(β, now, i2), J(i2 + 1)', measure .* view(g, :, i2))
            end
            legs = [zeros(nk - first_node[λ+1] + 1, nb, λ + 1, nℓ) for λ in 0:λmax]
            Threads.@threads :greedy for iℓ in 1:nℓ
                ℓ = ℓs[iℓ]
                weighted = basis .* (measure .* view(g, :, ℓ - 1))
                onto = Dict(l => weighted' * J(l) for l in max(0, ℓ - λmax):ℓ+λmax)
                for λ in 0:λmax
                    c, n0 = coefficients[λ+1, iℓ], first_node[λ+1]
                    for (i, l) in enumerate(abs(ℓ - λ):2:ℓ+λ), M in 0:min(ℓ, λ)
                        view(legs[λ+1], :, :, M + 1, iℓ) .+= c[M+1, i] .* view(onto[l], n0:nk, :)
                    end
                end
            end
            Threads.@threads :greedy for l3 in 1:nℓ
                _second_order_leg!(view(A, :, now, :, l3), legs, projected, coefficients, support,
                    ℓs, l3, J)
            end
        end
    end
    b3 = zeros(nℓ, size(g, 2), nℓ)
    β .*= wr .* rs .^ 2
    _with_serial_blas() do
        Threads.@threads :greedy for l3 in 1:nℓ
            ρ = zeros(λmax + 1)
            AM = [view(A, :, :, M + 1, l3) * β for M in 0:λmax]                # [ℓ₁, ℓ₂]
            for i2 in axes(b3, 2), l1 in 1:nℓ
                a, b, d = ℓs[l1], i2 + 1, ℓs[l3]
                (abs(a - d) <= b <= a + d && iseven(a + b + d)) || continue
                _wigner3j_ratio!(ρ, a, b, d)
                acc = AM[1][l1, i2]
                for M in 1:λmax
                    acc += (isodd(M) ? -2 : 2) * ρ[M+1] * AM[M+1][l1, i2]
                end
                b3[l1, i2, l3] = (2 / π)^3 * acc
            end
        end
    end
    b3
end

"Second-order leg `ℓs[l3]` times every first-order leg ℓ₁, summed over λ: `A[ℓ₁, r, M+1]`."
function _second_order_leg!(A, legs, projected, coefficients, support, ℓs, l3, J)
    ℓ, λmax, nr = ℓs[l3], length(legs) - 1, size(A, 2)
    # W[λ+1][n₁ - first + 1, r, (l - |ℓ-λ|)÷2 + 1]
    W = [zeros(size(legs[λ+1], 1), nr, min(ℓ, λ) + 1) for λ in 0:λmax]
    for n3 in eachindex(projected)
        use = support[n3]
        for λ in 0:length(projected[n3])-1
            sq = view(projected[n3][λ+1], :, :, l3)                # [n₁, q]
            rows = size(W[λ+1], 1)-size(sq, 1)+1:size(W[λ+1], 1)
            for (i, l) in enumerate(abs(ℓ - λ):2:ℓ+λ)
                mul!(view(W[λ+1], rows, :, i), sq, view(J(l), use, :), 1.0, 1.0)
            end
        end
    end
    for λ in 0:λmax
        c, w, leg = coefficients[λ+1, l3], W[λ+1], legs[λ+1]
        V = zeros(size(w, 1), nr)
        for M in 0:min(ℓ, λ)
            fill!(V, 0.0)
            for i in axes(w, 3)
                V .+= c[M+1, i] .* view(w, :, :, i)
            end
            for l1 in axes(A, 1)
                ℓs[l1] >= M || continue
                for r in 1:nr
                    acc = 0.0
                    @inbounds @simd for n in axes(V, 1)
                        acc += leg[n, r, M+1, l1] * V[n, r]
                    end
                    A[l1, r, M+1] += acc
                end
            end
        end
    end
end

"Gauss-Legendre nodes and the matrix `[node, λ+1]` that takes samples to Legendre coefficients."
function _legendre_rule(N::Int)
    μ, w = gauss(N)
    moments = [w[i] * (2λ + 1) / 2 * _reduced_rotation(λ, 0, μ[i]) for i in 1:N, λ in 0:N-1]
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
    intrinsic_bispectrum(c, rec; ℓmax, ℓs = multipole_nodes(ℓmax), ...)

Reduced temperature bispectrum that second-order physics imprints on the CMB when the initial
conditions are Gaussian, for the scalar (m = 0) modes and multipoles up to `ℓmax`. All transfer
functions are computed; nothing is taken from a squeezed or flat-sky limit. One first-order
multipole takes every value; the other one and the second-order one are computed at `ℓs`
and interpolated in between. With `ℓs = 2:ℓmax` nothing is interpolated.

The Sachs-Wolfe, Doppler, scattering and integrated Sachs-Wolfe terms are integrated along
unperturbed paths up to today, or up to conformal time `τ_max` [Mpc]. Time delay and lensing by
the potentials along the way (with the ISW-lensing correlation) are always integrated up to today
and kept apart, so that they can be switched on and off afterwards. Vector and tensor modes
(m = 1, 2) are not included.

Numerical control: `dk`, `dlnk` (wavenumbers k₁ and k₃), `dk_first`, `dlnk_first`
(first-order modes, which are also read at k₂), `kmax`, `taper` (the fraction of the k range
over which the projection integrals are switched off), `dq` (projection integrals), `dr`,
`r_width`, `r_far` (line-of-sight distance: spacing `dr` within `r_width` of last scattering,
growing outside, out to `r_far` times the horizon), `angular`, `angular_base` (the kernel is
expanded up to multipole `angular_base + angular·min(k₁, k₃)` of the angle between k₁ and k₃),
`dτ`, `lmax`, `lmax_ν`, `lmax_src` (hierarchies), `lmax_los` (multipoles of the source along the
line of sight; photons scattered late have streamed for a while and carry more of them on small
scales, so it grows with `ℓmax`). `block` distances are held in memory at a time.

The cost is large: with about 100 threads, ℓmax = 300 takes a minute or two, ℓmax = 2000 about ten minutes and
200 to 400 GB of memory.

Returns an [`IntrinsicBispectrum`](@ref); see [`reduced_bispectrum`](@ref) and
[`fisher_fNL`](@ref).
"""
function intrinsic_bispectrum(c::Cosmology, rec::RecombinationSolution; ℓmax::Int,
    ℓs=multipole_nodes(ℓmax), kmax=nothing, dk=2.5e-3, dlnk=0.25, dk_first=1.5e-3, dlnk_first=0.15,
    kmin=1e-5, dq=nothing, q0=5e-4, taper=0.2, dr=nothing, r_width=700.0, r_far=1.5, angular=250.0,
    angular_base=6, dτ=3.0, τ_max=Inf, lmax_los=5 + ℓmax ÷ 200, lmax_src=max(9, lmax_los + 1),
    lmax=max(14, lmax_src + 2), lmax_ν=lmax + 3, with_δe=true, block=48)
    _so_check_cosmology(c, rec)
    ℓs = collect(Int, ℓs)
    allunique(ℓs) && issorted(ℓs) && first(ℓs) == 2 && last(ℓs) == ℓmax && length(ℓs) >= 4 ||
        throw(ArgumentError("ℓs must increase from 2 to ℓmax and have at least 4 values"))
    2 <= lmax_los < lmax_src <= min(lmax, lmax_ν) - 1 || throw(ArgumentError(
        "need 2 ≤ lmax_los < lmax_src < lmax, lmax_ν"))
    # interpolation at fixed distance from the edge of the triangle needs ℓ₂ beyond ℓmax
    top = all(==(1), diff(ℓs)) ? ℓmax : ℓmax + 4 * maximum(diff(ℓs))
    index, weight = _cubic_rule(float.(ℓs), float.(2:ℓmax))
    _nodes_reach(ℓs, index, weight, ℓmax, top) || throw(ArgumentError(
        "ℓs are too far apart to interpolate between them; see multipole_nodes"))
    bg = BackgroundCache(c, rec)
    t = SecondOrderTimes(bg; dτ, growth=1.02, step_max=60.0)
    τ0 = bg.η(0.0)
    late = LineOfSightTimes(bg, t)
    los = LineOfSightTimes(bg, t; τ_max)
    # the visibility is centred here
    τ_rec = los.τ[argmax([los.e[i, j] * t.κ̇[i, j] for j in los.steps for i in 1:3])]
    kmax = something(kmax, (1.6ℓmax + 1200) / (τ0 - τ_rec))
    ks = _so_k_grid(kmin, kmax; dk, dlnk)
    # k₂ reaches from nearly zero to 2kmax
    fo = first_order_modes(bg, t; ks=_so_k_grid(kmin / 30, 2.001kmax; dk=dk_first, dlnk=dlnk_first),
        lmax, lmax_ν, lmax_src, with_δe)

    # the integrands oscillate in q with phases up to q(r + τ₀); stay well below 2π per step
    dq = something(dq, 3.8 / ((1 + r_far) * τ0))
    # products of three legs contain wavenumbers up to 3kmax
    dr = something(dr, min(12.0, 1.9 / kmax))
    qs, wq = _projection_q(kmin, kmax; dq, q0)
    # A sharp end at kmax would leave ringing ∝ sin(kmax r)/r that the wide outer steps cannot follow
    wq = wq .* _smooth_end.(qs, kmax, taper)
    P = [2π^2 * primordial_power(c, q) / q^3 for q in qs]
    Θ = _first_order_transfer(fo, t, late, top, qs, τ0)
    Cℓ = vec(2 / π * sum(wq .* qs .^ 2 .* P .* Θ .^ 2; dims=1))

    rs, wr = _distance_grid(τ0 - τ_rec, r_far * τ0; dr, width=r_width)
    layout = HelicityLayout(0, lmax, lmax, lmax_ν)
    leg = _project_kernel(ks, ℓs, qs, wq, _hat_functions(ks, qs), P .* Θ, τ0 .- los.τ, rs, wr;
        lmax_los, D=angular, base=angular_base, block) do k3, k1s, k2s
        s = TriangleSet(k3, 0, k1s, k2s, fo.k, lmax_src; lmax_los)
        _second_order_los(layout, s, fo, bg, t, los; lmax_los)
    end
    # the late ISW effect of the local template reaches down to r = 0
    rs, wr = _distance_grid(τ0 - τ_rec, r_far * τ0; dr, width=3r_width)
    α, β = _local_factors(ℓmax, qs, wq, P, Θ, rs, wr)
    delay, lensing = _path_effects(fo, t, late, ℓmax, qs, wq, P, Θ, τ0)
    IntrinsicBispectrum(ℓs, ℓmax, Cℓ, leg, delay, lensing, α, β, index, weight)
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
    onto = zeros(3, length(times.τ), length(qs))
    for L in 1:3
        onto[L, :, :] .= view(sources, L, :, :)' * basis'
    end
    # 𝒥_Lℓ = Σ_s c[s+3, L+1, ℓ-1] j_{ℓ+s}
    c = zeros(5, 3, top - 1)
    for ℓ in 2:top, (i, v) in enumerate(_projection_coefficients(2, ℓ)), s in -(i - 1):(i-1)
        c[s+3, i, ℓ-1] = v[s+i]
    end
    T = zeros(length(qs), top - 1)
    Threads.@threads for q in eachindex(qs)
        j, sum_ℓ = zeros(top + 3), zeros(top - 1)
        for n in axes(onto, 2)
            _spherical_bessels!(j, qs[q] * (τ0 - times.τ[n]))
            a, b, d = onto[1, n, q], onto[2, n, q], onto[3, n, q]
            @inbounds for i in 1:top-1
                acc = 0.0
                for s in 1:5
                    acc += (a * c[s, 1, i] + b * c[s, 2, i] + d * c[s, 3, i]) * j[i+s-1]
                end
                sum_ℓ[i] += acc
            end
        end
        T[q, :] .= sum_ℓ ./ 4
    end
    T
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
"""
function _path_effects(fo, t, times, ℓmax, qs, wq, P, Θ, τ0)
    sources = _first_order_los(fo, t, times)
    basis = _hat_functions(fo.k, qs)
    nτ, nℓ = length(times.τ), ℓmax - 1
    onto = zeros(4, nτ, length(qs))
    for L in 1:3
        onto[L, :, :] .= view(sources, L, :, :)' * basis'
    end
    U = view(fo.f, _FO_φ, :, :, times.steps) .+ view(fo.f, _FO_ψ, :, :, times.steps)      # [k, stage, step]
    onto[4, :, :] .= reshape(U, :, nτ)' * basis'
    g = wq .* qs .^ 2 .* P .* Θ[:, 1:nℓ]
    chunks = Iterators.partition(eachindex(qs), cld(length(qs), min(Threads.nthreads(), 32)))
    parts = [Threads.@spawn _path_correlations(chunk, onto, g, qs, τ0 .- times.τ) for chunk in chunks]
    total = sum(fetch.(parts)) .* (2 / π)
    total[:, :, 2:4] ./= 4                                   # Δ → ΔT/T
    w = vec(times.w[:, times.steps])
    D = τ0 .- times.τ
    front = view(total, :, :, 1)
    delay = (front .* w') * view(total, :, :, 2)'
    near = [d > 0 ? 1 / d : 0.0 for d in D]
    lensing = -((front .* (w .* near)') * view(total, :, :, 3)' .- (front .* w') * view(total, :, :, 4)')
    delay, lensing
end

"""
Σ_q g[q, ℓ-1] × (U; the source displaced along the ray; the two sources displaced across it), all
at the distances of the potential: `[ℓ-1, n, 1:4]`. `onto` holds S₀, S₁, S₂ and U at `[·, n, q]`.
"""
function _path_correlations(chunk, onto, g, qs, distance)
    nτ, nℓ = length(distance), size(g, 2)
    # ∫ up to a stage of the step from the integrand at its three stages, over their weights
    partial = [_RADAU_A[i, q] / _RADAU_A[3, q] for q in 1:3, i in 1:3]
    out = zeros(nℓ, nτ, 4)           # correlation with Θ of: U, delayed, and the two lensed sources
    j = zeros(nℓ + 2)
    done, now = zeros(nℓ, 3), zeros(nℓ, 3, 3)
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
Factors of the reduced bispectrum of the primordial local shape with f_NL = 1,
b = Σ_r (α₁β₂β₃ + β₁α₂β₃ + β₁β₂α₃). T^ζ = -T^ℛ and B_ζ = (6/5) f_NL (P P + perm).
"""
function _local_factors(ℓmax, qs, wq, P, Θ, rs, wr)
    α, β = zeros(ℓmax - 1, length(rs)), zeros(ℓmax - 1, length(rs))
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
@inline function _interpolated_leg(b::IntrinsicBispectrum, a, e, d)
    a, e = minmax(a, e)
    C = b.Cℓ
    @inbounds begin
        norm(x, y, z) = C[x-1] * C[y-1] + C[y-1] * C[z-1] + C[z-1] * C[x-1]
        # half the distance to the nearest edge of the triangle; it is held while a and d move, and e follows
        y, z = (a + d - e) ÷ 2, (a + e - d) ÷ 2
        acc = 0.0
        for j in 1:4
            wd = b.weight[j, d-1]
            wd == 0 && continue
            d′ = b.ℓs[b.index[j, d-1]]
            for i in 1:4
                w = wd * b.weight[i, a-1]
                w == 0 && continue
                a′ = b.ℓs[b.index[i, a-1]]
                e′ = y <= z ? a′ + d′ - 2y : d′ - a′ + 2z
                acc += w * b.leg[b.index[i, a-1], e′-1, b.index[j, d-1]] / norm(a′, e′, d′)
            end
        end
        acc * norm(a, e, d)
    end
end

"Time delay and lensing at one triple."
@inline function _path_bispectra(b::IntrinsicBispectrum, l1, l2, l3)
    pair(G, x, y) = G[x-1, y-1] + G[y-1, x-1]
    a1, a2, a3 = l1 * (l1 + 1), l2 * (l2 + 1), l3 * (l3 + 1)
    delay = pair(b.delay, l1, l2) + pair(b.delay, l2, l3) + pair(b.delay, l3, l1)
    lensing = ((a1 + a2 - a3) * pair(b.lensing, l1, l2) + (a2 + a3 - a1) * pair(b.lensing, l2, l3) +
               (a3 + a1 - a2) * pair(b.lensing, l3, l1)) / 2
    delay, lensing
end

@inline function _intrinsic(b::IntrinsicBispectrum, l1, l2, l3)
    x, y, z = b.Cℓ[l1-1], b.Cℓ[l2-1], b.Cℓ[l3-1]
    # Δ̃ → ΔT/T adds the products of spectra
    _interpolated_leg(b, l1, l2, l3) + _interpolated_leg(b, l2, l3, l1) +
    _interpolated_leg(b, l3, l1, l2) + x * y + y * z + z * x
end

"""
    reduced_bispectrum(b::IntrinsicBispectrum, ℓ₁, ℓ₂, ℓ₃) -> (; intrinsic, delay, lensing, loc)

Reduced bispectra of ΔT/T at one triple: the second-order one along unperturbed paths, the parts
from time delay and from lensing, and the primordial local shape with f_NL = 1. ℓ₁+ℓ₂+ℓ₃ must be even and the three
must form a triangle.
"""
function reduced_bispectrum(b::IntrinsicBispectrum, l1::Integer, l2::Integer, l3::Integer)
    all(l -> 2 <= l <= b.ℓmax, (l1, l2, l3)) ||
        throw(DomainError((l1, l2, l3), "multipoles run from 2 to $(b.ℓmax)"))
    iseven(l1 + l2 + l3) && abs(l1 - l2) <= l3 <= l1 + l2 ||
        throw(DomainError((l1, l2, l3), "need an even sum inside the triangle"))
    α, β = b.α, b.β
    loc = sum(α[r, l1-1] * β[r, l2-1] * β[r, l3-1] + β[r, l1-1] * α[r, l2-1] * β[r, l3-1] +
              β[r, l1-1] * β[r, l2-1] * α[r, l3-1] for r in axes(α, 1))
    delay, lensing = _path_bispectra(b, l1, l2, l3)
    (; intrinsic=_intrinsic(b, l1, l2, l3), delay, lensing, loc)
end

"""
    fisher_fNL(b; lmax = b.ℓmax, noise = nothing, delay = true, lensing = false) -> (; f_NL, σ, correlation, F, cumulative)

Fisher matrix of the intrinsic and the local bispectrum over 2 ≤ ℓ₁ ≤ ℓ₂ ≤ ℓ₃ ≤ `lmax`, temperature
only, full sky and Gaussian covariance. `f_NL` is the bias a measurement of local f_NL picks up
from the intrinsic bispectrum, `σ` the error on f_NL with the intrinsic amplitude held fixed, and
`correlation` the overlap of the two shapes. `delay` and `lensing` say whether the intrinsic
bispectrum includes time delay and lensing. `noise(ℓ)` is added to C_ℓ in the variance.
`cumulative[:, ℓ-1]` holds F[1,1], F[1,2] and F[2,2] summed up to ℓ₃ = ℓ.
"""
function fisher_fNL(b::IntrinsicBispectrum; lmax::Int=b.ℓmax, noise=nothing, delay=true,
    lensing=false)
    2 <= lmax <= b.ℓmax || throw(ArgumentError("lmax must lie between 2 and $(b.ℓmax)"))
    C = [b.Cℓ[l-1] + (noise === nothing ? 0.0 : noise(l)) for l in 2:lmax]
    parts = zeros(3, lmax - 1)
    _with_serial_blas() do
        Threads.@threads :greedy for l3 in lmax:-1:2
            low = (l3+1)÷2:l3                       # ℓ₂, the middle one
            α, β = view(b.α, :, 1:l3-1), view(b.β, :, 1:l3-1)
            w3, v3 = b.β[:, l3-1], b.α[:, l3-1]
            βl = view(b.β, :, max(first(low), 2)-1:l3-1)
            αl = view(b.α, :, max(first(low), 2)-1:l3-1)
            loc = α' * (w3 .* βl) .+ β' * (w3 .* αl .+ v3 .* βl)         # [ℓ₁, ℓ₂]
            f_ii = f_il = f_ll = 0.0
            for (n2, l2) in enumerate(max(first(low), 2):l3), l1 in max(2, l3 - l2):l2
                iseven(l1 + l2 + l3) || continue
                Δ = l1 == l2 == l3 ? 6 : (l1 == l2 || l2 == l3) ? 2 : 1
                g = (2l1 + 1) * (2l2 + 1) * (2l3 + 1) / 4π * _wigner3j000_squared(l1, l2, l3) /
                    (Δ * C[l1-1] * C[l2-1] * C[l3-1])
                d, l = _path_bispectra(b, l1, l2, l3)
                x, y = _intrinsic(b, l1, l2, l3) + delay * d + lensing * l, loc[l1-1, n2]
                f_ii += g * x * x
                f_il += g * x * y
                f_ll += g * y * y
            end
            parts[:, l3-1] .= (f_ii, f_il, f_ll)
        end
    end
    cumulative = cumsum(parts; dims=2)
    ii, il, ll = cumulative[:, end]
    (; f_NL=il / ll, σ=1 / sqrt(ll), correlation=il / sqrt(ii * ll), F=[ii il; il ll], cumulative)
end

"(ℓ₁ ℓ₂ ℓ₃; 0 0 0)² for even ℓ₁+ℓ₂+ℓ₃ inside the triangle."
function _wigner3j000_squared(l1, l2, l3)
    J = l1 + l2 + l3
    g = J ÷ 2
    exp(_logfact(J - 2l1) + _logfact(J - 2l2) + _logfact(J - 2l3) - _logfact(J + 1) +
        2 * (_logfact(g) - _logfact(g - l1) - _logfact(g - l2) - _logfact(g - l3)))
end

