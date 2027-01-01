"""
Massive neutrinos at second order.

A particle of comoving momentum q (in units of the present neutrino temperature) moves with the
velocity v = q/ε, ε = √(q² + a²M²), which differs from node to node. So the distribution itself is
followed, f = f₀ + F + G/2, at fixed q in the local frame, with one hierarchy of multipoles for each
node of the momentum grid. With D = q∂/∂q, d = Df₀, e = D²f₀ and U = Ψ/v + vΦ,

    F′ + v ∂ₙF = -d (Φ′ - ∂ₙΨ/v)
    G′ + v ∂ₙG = -d (Φ₂′ - ∂ₙΨ₂/v - [ω′ + ℋ(1-v²)ω]/v - γ′)
                 - 2[v(Φ+Ψ) ∂ₙF + (Φ′ - ∂ₙΨ/v) DF - ∇U·∇F + d(2ΦΦ′ - (Φ-Ψ) ∂ₙΨ/v)],

∂ₙ the gradient along the momentum and ∇F the one on the sphere. This is df/dη = 0 along a geodesic of the
perturbed metric; for v = 1 and integrated over q³dq it is the equation of the massless neutrinos.
The slope DF is integrated along with F, by the derivative of its equation.

The nodes feel only the metric, and the metric feels only their energy and stress. A time step
therefore solves every hierarchy on its own, and adds these few moments to the unknowns of the
others.
"""

using StaticArrays: SMatrix, SVector

"Momentum nodes of all massive species. `weight` is 3H₀² Ω_rel w q²/∫q³f₀, so that 8πGa²ρ = Σ weight·ε·f/a²."
struct NeutrinoNodes{T}
    q::Vector{Float64}
    y::Vector{T}                    # mass in units of the present temperature
    f0::Vector{Float64}
    d::Vector{Float64}
    e::Vector{Float64}
    weight::Vector{T}
end

function NeutrinoNodes(c::Cosmology, nq::Int)
    H0² = Constants.H0_in_invMpc(c.h)^2
    # species with the same mass and spectrum behave alike
    species = []
    same(a, b) = iszero(_magnitude(a.y1 - b.y1)) && a.dist == b.dist && a.F_norm == b.F_norm
    for s in get_all_species(c, MassiveNeutrinos)
        i = findfirst(e -> same(e[1], s), species)
        i === nothing ? push!(species, (s, s.Ω_rel)) : (species[i] = (species[i][1], species[i][2] + s.Ω_rel))
    end
    T = mapreduce(e -> typeof(e[1].y1 * H0² * e[2]), promote_type, species; init=typeof(float(H0²)))
    out = NeutrinoNodes{T}(Float64[], T[], (Float64[] for _ in 1:3)..., T[])
    for (s, Ω) in sort!(species; by=e -> _value(e[1].y1))
        y, dist, norm = s.y1, s.dist, s.F_norm
        grid = MassiveNuGrid(nq; dist)
        # (q d/dq)²f₀/f₀, integrated in the same way as the slope
        curvature = _quadrature_slope(x -> nu_dlnf0(dist, x)^2 + x * ForwardDiff.derivative(z -> nu_dlnf0(dist, z), x),
            x -> x * nu_f0(dist, x), grid.q, grid.w .* grid.q .* grid.f0, _momentum_reach(dist))
        for (q, w, f0, slope, curv) in zip(grid.q, grid.w, grid.f0, grid.dlnf0, curvature)
            push!(out.q, q)
            push!(out.y, y)
            push!(out.f0, f0)
            push!(out.d, f0 * slope)
            push!(out.e, f0 * curv)
            push!(out.weight, 3H0² * Ω * w * q^2 / norm)
        end
    end
    out
end

Base.length(ν::NeutrinoNodes) = length(ν.q)
Base.isempty(ν::NeutrinoNodes) = isempty(ν.q)

"Velocity, weight of the energy, and v/χ with its slope at the collocation points, `[node, stage, step]`."
struct NeutrinoTimes{T,M}
    nodes::NeutrinoNodes{M}
    v::Array{T,3}
    ρ::Array{T,3}
    cot::Array{T,3}
    dcot::Array{T,3}
end

_speed(ν, i, a) = 1 / sqrt(1 + (a * ν.y[i] / ν.q[i])^2)

"""
χ = ∫v dη is the distance a neutrino has come; it takes the place of η in the free-streaming relation
that closes the hierarchy. The start is relativistic.
"""
function NeutrinoTimes(ν::NeutrinoNodes, x0, η0, xs, h, ℋ)
    n = length(ν)
    T = promote_type(eltype(ν.y), eltype(ν.weight), typeof(η0), eltype(ℋ))
    v, ρ, cot, dcot = (zeros(T, n, size(xs)...) for _ in 1:4)
    a = exp.(xs)
    for i in 1:n
        s = (exp(x0) * ν.y[i] / ν.q[i])^2
        χ, Dχ = η0 * (1 - s / 6), η0 * s / 3
        for j in axes(xs, 2)
            for p in axes(xs, 1)
                v[i, p, j] = _speed(ν, i, a[p, j])
                ρ[i, p, j] = ν.weight[i] * ν.q[i] / v[i, p, j] / a[p, j]^2
            end
            u = @view v[i, :, j]
            start = (χ, Dχ)
            for p in axes(xs, 1)
                if !isempty(h)
                    χ = start[1] + h[j] * sum(_RADAU_A[p, r] * u[r] / ℋ[r, j] for r in 1:3)
                    Dχ = start[2] + h[j] * sum(_RADAU_A[p, r] * u[r] * (1 - u[r]^2) / ℋ[r, j] for r in 1:3)
                end
                cot[i, p, j] = u[p] / χ
                dcot[i, p, j] = u[p] * (1 - u[p]^2) / χ - u[p] * Dχ / χ^2
            end
        end
    end
    NeutrinoTimes(ν, v, ρ, cot, dcot)
end

"8πGa²ρ̄ of the massive neutrinos."
_background_density(t::NeutrinoTimes, i, j) = sum(n -> t.ρ[n, i, j] * t.nodes.f0[n], eachindex(t.nodes.f0); init=0.0)

"""
Where the metric drives the hierarchy of helicity `m`, as `(ℓ, coefficient)` of the two quantities of
[`_metric_rows!`](@ref): Φ′ and Ψ, or ω′ and ω, or γ′ alone.
"""
@inline function _node_forces(m, k, d, v, ℋ)
    m == 0 ? ((0, -d), (1, -d * k / v)) :
    m == 1 ? ((1, d / v), (1, d * ℋ * (1 - v^2) / v)) : ((2, -d), (2, 0.0))
end

"""
The stage equations of all nodes over one time step for one wavenumber and helicity.

The unknowns of a node, ordered by multipole, form a block tridiagonal system of 3 × 3 blocks, one row for
each collocation point. `response[i][n][r, q]` is what the unknowns `n` = ℓ - m + 1 of node `i` gain from
a unit of metric quantity `r` at point `q`, and `K` the same for the moments (energy, momentum, stress).
"""
struct NodeStep{T}
    m::Int
    top::Int
    inverse::Matrix{SMatrix{3,3,T,9}}     # [n, node]
    lower::Matrix{SMatrix{3,3,T,9}}
    upper::Matrix{SMatrix{3,3,T,9}}
    response::Array{SMatrix{3,3,T,9},3}   # [n, node, r]
    K::Array{SMatrix{3,3,T,9},2}          # [moment, r]
end

function NodeStep(T, m, top, nodes)
    B = SMatrix{3,3,T,9}
    NodeStep{T}(m, top, (zeros(B, top - m + 1, nodes) for _ in 1:3)..., zeros(B, top - m + 1, nodes, 2),
        zeros(B, 3, 2))
end

"[a_pq h c_q]: the weights with which the values `c` at the collocation points enter the stages."
@inline _stage_weights(h, c) = SMatrix{3,3,typeof(h * c[1]),9}(ntuple(n -> h * _RADAU_A[mod1(n, 3), (n+2)÷3] * c[(n+2)÷3], Val(9)))
@inline _at_stages(f) = SVector(f(1), f(2), f(3))
@inline _diagonal(x::SVector{3,T}) where {T} = SMatrix{3,3,T,9}(x[1], 0, 0, 0, x[2], 0, 0, 0, x[3])

function _factorize_nodes!(N::NodeStep, k, t, j)
    ν, h, m, top = t.ν, t.h[j], N.m, N.top
    N.K .= Ref(zero(eltype(N.K)))
    for i in 1:length(ν.nodes)
        v = _at_stages(p -> ν.v[i, p, j])
        T = _stage_weights(h, _at_stages(p -> k * v[p] / t.ℋ[p, j]))
        last_inverse = one(T)
        for l in m:top
            n = l - m + 1
            diagonal = one(T)
            lower = zero(T)
            if l == top
                lower = -sqrt((l + m) / (l - m)) * (2l + 1) / (2l - 1) * T
                diagonal += (l + 1 + m) * _stage_weights(h, _at_stages(p -> ν.cot[i, p, j] / t.ℋ[p, j]))
            elseif l > m
                lower = -_Cminus(l, m, m) * T
            end
            N.upper[n, i] = l == top ? zero(T) : _Cplus(l, m, m) * T
            N.lower[n, i] = lower * last_inverse
            l > m && (diagonal -= N.lower[n, i] * N.upper[n-1, i])
            last_inverse = inv(diagonal)
            N.inverse[n, i] = last_inverse
        end
        forces = _at_stages(p -> _node_forces(m, k, ν.nodes.d[i], v[p], t.ℋ[p, j]))
        for r in 1:2
            l = forces[1][r][1]
            R = @view N.response[:, i, r]
            fill!(R, zero(T))
            R[l-m+1] = _stage_weights(h, _at_stages(p -> forces[p][r][2] / t.ℋ[p, j]))
            _solve_node!(R, N, i)
            for s in 0:2
                s >= m && (N.K[s+1, r] += _diagonal(_at_stages(p -> ν.ρ[i, p, j] * v[p]^s)) * R[s-m+1])
            end
        end
    end
    N
end

"Solve the stage equations of node `i` for the right-hand sides `b[n]`, each holding the three stages."
function _solve_node!(b::AbstractVector, N::NodeStep, i)
    top = length(b)
    @inbounds for n in 2:top
        b[n] -= N.lower[n, i] * b[n-1]
    end
    @inbounds b[top] = N.inverse[top, i] * b[top]
    @inbounds for n in top-1:-1:1
        b[n] = N.inverse[n, i] * (b[n] - N.upper[n, i] * b[n+1])
    end
    b
end

"""
Add the massive neutrinos to the stage matrix `M` of the other variables: the moments that they have
without the metric are the right-hand side, and what the metric adds is linear in the unknowns.
"""
function _couple_nodes!(M, N::NodeStep, L, U)
    n, slots = L.n, _moment_slots(L)
    @inbounds for s in 1:3, r in 1:2, q in 1:3, p in 1:3
        slot = slots[s]
        (slot == 0 || iszero(N.K[s, r][p, q])) && continue
        for col in 1:n
            M[(p-1)*n+slot, (q-1)*n+col] -= N.K[s, r][p, q] * U[col, r, q]
        end
    end
end

# --- first order ---------------------------------------------------------------------------

"""
F and DF of every node over one step: `F[n, node]` with three stages each. `H` is DF. `u[r]` is the
metric at the three stages. The state at the step end is written to `F0` and `H0`, `[n, node]`.
"""
function _advance_first_order_nodes!(F, H, F0, H0, base, N::NodeStep, u, k, t, j)
    ν, h, top = t.ν, t.h[j], N.top
    invℋ = _at_stages(p -> 1 / t.ℋ[p, j])
    @inbounds for i in 1:length(ν.nodes)
        for n in 1:top+1
            F[n, i] = base[n, i] + N.response[n, i, 1] * u[1] + N.response[n, i, 2] * u[2]
        end
        v = _at_stages(p -> ν.v[i, p, j])
        g = v .* (1 .- v .^ 2)
        d, e = ν.nodes.d[i], ν.nodes.e[i]
        T = _stage_weights(h, k .* g .* invℋ)
        for l in 0:top
            b = SVector(H0[l+1, i], H0[l+1, i], H0[l+1, i])
            if l == top
                b += (2l + 1) / (2l - 1) * (T * F[l, i]) -
                     (l + 1) * (_stage_weights(h, _at_stages(p -> ν.dcot[i, p, j]) .* invℋ) * F[l+1, i])
            else
                l > 0 && (b += _Cminus(l, 0, 0) * (T * F[l, i]))
                b -= _Cplus(l, 0, 0) * (T * F[l+2, i])
            end
            l == 0 && (b -= e * (_stage_weights(h, invℋ) * u[1]))
            l == 1 && (b += _stage_weights(h, k .* (d .* (1 .- v .^ 2) .- e) ./ v .* invℋ) * u[2])
            H[l+1, i] = b
        end
        _solve_node!(view(H, :, i), N, i)
        for n in 1:top+1
            F0[n, i], H0[n, i] = F[n, i][3], H[n, i][3]
        end
    end
end

# --- quadratic sources ---------------------------------------------------------------------

"""
Quadratic forcing of G for every triangle, `S[t, n, node]`, at collocation point `(i, j)`, with the
quadratic part `aux` of the metric. The legs hold F_ℓ and DF_ℓ in the slots after `first`.
"""
function _node_sources!(S, s, N::NodeStep, g1, g2, ν::NeutrinoTimes, ℋ, i, j, aux; first, lmax_src)
    fill!(S, 0.0)
    m, k, L1 = s.m, s.k, s.lmax + 1
    nt = length(s.k1)
    zero_leg = zeros(eltype(S), nt)
    φ1, φ2, ψ1, ψ2, φ̇1, φ̇2 = (view(g, :, v) for v in (_FO_φ, _FO_ψ, _FO_φ̇) for g in (g1, g2))
    for node in 1:length(ν.nodes)
        v, d = ν.v[node, i, j], ν.nodes.d[node]
        F, H = first + 2(node - 1) * L1, first + (2node - 1) * L1
        leg(g, slot, l) = 0 <= l <= s.lmax ? view(g, :, slot + l) : view(zero_leg, :)
        for l in m:min(N.top, lmax_src)
            a = l + 1
            out = @view S[:, l-m+1, node]
            F1u, F2u, F1d, F2d = leg(g1, F, l + 1), leg(g2, F, l + 1), leg(g1, F, l - 1), leg(g2, F, l - 1)
            H1u, H2u, H1d, H2d = leg(g1, H, l + 1), leg(g2, H, l + 1), leg(g1, H, l - 1), leg(g2, H, l - 1)
            H1, H2 = leg(g1, H, l), leg(g2, H, l)
            @inbounds @simd for q in 1:nt
                k1, k2 = s.k1[q], s.k2[q]
                P11, P22, P12, P21 = s.Cp[q, a, 1], s.Cp[q, a, 2], s.Cp[q, a, 3], s.Cp[q, a, 4]
                M11, M22, M12, M21 = s.Cm[q, a, 1], s.Cm[q, a, 2], s.Cm[q, a, 3], s.Cm[q, a, 4]
                U1, U2 = ψ1[q] / v + v * φ1[q], ψ2[q] / v + v * φ2[q]
                out[q] = -v * (φ1[q] + ψ1[q]) * k2 * (P22 * F2u[q] - M22 * F2d[q]) -
                         v * (φ2[q] + ψ2[q]) * k1 * (P11 * F1u[q] - M11 * F1d[q]) -
                         φ̇1[q] * s.r2[q, a] * H2[q] - φ̇2[q] * s.r1[q, a] * H1[q] +
                         k1 * ψ1[q] / v * (P12 * H2u[q] - M12 * H2d[q]) +
                         k2 * ψ2[q] / v * (P21 * H1u[q] - M21 * H1d[q]) +
                         k1 * U1 * ((l + 2) * P12 * F2u[q] + (l - 1) * M12 * F2d[q]) +
                         k2 * U2 * ((l + 2) * P21 * F1u[q] + (l - 1) * M21 * F1d[q])
            end
            if l == 0
                @. out -= d * (2 * (φ1 * φ̇2 + φ2 * φ̇1) - ℋ * $view(aux, :, 1) - $view(aux, :, 2) / (6ℋ))
            elseif l == 1
                @. out -= d / v * (s.ξ1 * ψ1 * (φ2 - ψ2) + s.ξ2 * ψ2 * (φ1 - ψ1))
                m == 0 && @. out -= d * k / v * $view(aux, :, 1)
                m == 1 && @. out += d / v * $view(aux, :, 1)
            end
        end
    end
    S
end

"""
G at the start, `[t, n, node]`. Neutrinos without spectral distortion have f = f₀(q e^{-θ}) in every
direction, and their brightness is e^{4θ} - 1, which fixes G by the brightness `N2[ℓ+1, t]`.
"""
function _initial_nodes!(G, s, N2, g1, g2, ν::NeutrinoNodes; slot)
    fill!(G, 0.0)
    s.m == 0 || return G
    for i in 1:length(ν)
        d, e = ν.d[i], ν.e[i]
        for l in 0:2, q in axes(G, 1)
            G[q, l+1, i] = -d / 4 * N2[l+1, q]
        end
        for (a, (l, l1, l2)) in enumerate(s.product_terms)
            l <= 2 || continue
            for q in axes(G, 1)
                G[q, l+1, i] += (e + 4d) / 16 * s.products[q, a] * g1[q, slot+l1] * g2[q, slot+l2]
            end
        end
    end
    G
end

"""
Right-hand side of the stage equations without the metric that is still unknown, solved: `base[t, stage, n, node]`,
and the moments `[moment, stage, t]` it has.
"""
function _nodes_without_metric!(base, moments, G, S, N::NodeStep, t, j)
    ν, h, m = t.ν, t.h[j], N.m
    fill!(moments, 0.0)
    W = _stage_weights(h, _at_stages(p -> 1 / t.ℋ[p, j]))
    nt, top = size(base, 1), size(base, 3)
    @inbounds for i in 1:length(ν.nodes)
        for n in 1:top, p in 1:3
            w1, w2, w3 = W[p, 1], W[p, 2], W[p, 3]
            @simd for q in 1:nt
                base[q, p, n, i] = G[q, n, i] + w1 * S[1][q, n, i] + w2 * S[2][q, n, i] + w3 * S[3][q, n, i]
            end
        end
        for n in 2:top
            _multiply_add!(base, n, i, N.lower[n, i], n - 1, nt)
        end
        _multiply!(base, top, i, N.inverse[top, i], nt)
        for n in top-1:-1:1
            _multiply_add!(base, n, i, N.upper[n, i], n + 1, nt)
            _multiply!(base, n, i, N.inverse[n, i], nt)
        end
        for s in m:2, p in 1:3
            w = ν.ρ[i, p, j] * ν.v[i, p, j]^s
            for q in 1:nt
                moments[s+1, p, q] += w * base[q, p, s-m+1, i]
            end
        end
    end
end

"b_n -= A b_from over the stages of every triangle."
@inline function _multiply_add!(b, n, i, A, from, nt)
    @inbounds @simd for q in 1:nt
        x1, x2, x3 = b[q, 1, from, i], b[q, 2, from, i], b[q, 3, from, i]
        b[q, 1, n, i] -= A[1, 1] * x1 + A[1, 2] * x2 + A[1, 3] * x3
        b[q, 2, n, i] -= A[2, 1] * x1 + A[2, 2] * x2 + A[2, 3] * x3
        b[q, 3, n, i] -= A[3, 1] * x1 + A[3, 2] * x2 + A[3, 3] * x3
    end
end
@inline function _multiply!(b, n, i, A, nt)
    @inbounds @simd for q in 1:nt
        x1, x2, x3 = b[q, 1, n, i], b[q, 2, n, i], b[q, 3, n, i]
        b[q, 1, n, i] = A[1, 1] * x1 + A[1, 2] * x2 + A[1, 3] * x3
        b[q, 2, n, i] = A[2, 1] * x1 + A[2, 2] * x2 + A[2, 3] * x3
        b[q, 3, n, i] = A[3, 1] * x1 + A[3, 2] * x2 + A[3, 3] * x3
    end
end

"State of the nodes at the step end: `u[r, stage, t]` is the metric that was found."
function _finish_nodes!(G, base, N::NodeStep, u)
    @inbounds for i in axes(G, 3), n in axes(G, 2)
        R1, R2 = N.response[n, i, 1], N.response[n, i, 2]
        @simd for q in axes(G, 1)
            G[q, n, i] = base[q, 3, n, i] + R1[3, 1] * u[1, 1, q] + R1[3, 2] * u[1, 2, q] + R1[3, 3] * u[1, 3, q] +
                         R2[3, 1] * u[2, 1, q] + R2[3, 2] * u[2, 2, q] + R2[3, 3] * u[2, 3, q]
        end
    end
end
