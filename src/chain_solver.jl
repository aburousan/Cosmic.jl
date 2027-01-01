# Linear solver for the implicit steps of the Boltzmann hierarchy.
#
# Above the first few multipoles, F_ℓ couples only to F_{ℓ±1}. Each species (and each
# momentum bin of a massive one) therefore contributes a long tridiagonal chain that hangs
# off a small core: the fluids, the metric and the lowest moments, which gravity and
# Thomson scattering couple to each other. Eliminating the chains from ℓ_max downwards
# creates no fill, so a solve costs O(n + n_core²) instead of O(n²), with n ≈ 380 and
# n_core ≈ 45. It is an exact direct solve; nothing is dropped.

import LinearSolve
using ForwardDiff: ForwardDiff, Dual, Partials
using LinearAlgebra: LU, lu!

struct ChainSolver <: LinearSolve.SciMLLinearSolveAlgorithm
    chains::Vector{UnitRange{Int}}     # state indices eliminated, lowest ℓ first
    core::Vector{Int}
end

# The Horndeski scalar equation also reads the ℓ = 3 moments.
ChainSolver(L::Layout) = ChainSolver(L, L.has_mg ? 3 : 2)

"Solver for the state `L`, whose towers couple to anything but ℓ±1 only up to `ℓ_core`."
function ChainSolver(L, ℓ_core::Int)
    chains = [(i0+ℓ_core+1):(i0+lmax) for (i0, _, lmax) in _towers(L) if lmax > ℓ_core]
    in_chain = falses(L.n)
    foreach(r -> in_chain[r] .= true, chains)
    ChainSolver(chains, findall(!, in_chain))
end

struct ChainCache{T<:Real}
    invd::Vector{T}
    y::Vector{T}
    C::Matrix{T}
    r::Vector{T}
    lu::Base.RefValue{LU{T,Matrix{T},Vector{Int}}}
end

"""
Workspace for a system whose entries carry derivatives. Differentiating A x = b gives
A ẋ = ḃ - Ȧ x, with the same matrix. One factorization of the values therefore serves the
solution and all its derivatives, and the derivatives are exact.
"""
struct TangentChainCache{D<:Dual,V<:Real,P<:Partials}
    value::ChainCache{V}
    b::Vector{V}
    x::Vector{V}
    ḃ::Vector{P}
    ẏ::Vector{P}
    ṙ::Vector{P}
end

LinearSolve.needs_concrete_A(::ChainSolver) = true

function LinearSolve.init_cacheval(alg::ChainSolver, A, b, u, Pl, Pr, maxiters::Int, abstol,
    reltol, verbose, assumptions::LinearSolve.OperatorAssumptions)
    m = length(alg.core)
    _chain_cache(promote_type(eltype(A), eltype(b)), length(b), m)
end

_chain_cache(::Type{T}, n, m) where {T} = _value_cache(T, n, m)

function _value_cache(::Type{T}, n, m) where {T}
    C = Matrix{T}(undef, m, m)
    ChainCache(zeros(T, n), zeros(T, n), C, zeros(T, m), Ref(LU(C, zeros(Int, m), 0)))
end

function _chain_cache(::Type{D}, n, m) where {V,N,D<:Dual{<:Any,V,N}}
    P = Partials{N,V}
    TangentChainCache{D,V,P}(_value_cache(V, n, m), zeros(V, n), zeros(V, n),
        zeros(P, n), zeros(P, n), zeros(P, m))
end

"An entry of the matrix in the number type `T` of the factorization, one derivative level down at most."
@inline _entry(::Type{T}, a::T) where {T} = a
@inline _entry(::Type{T}, a::Dual) where {T} = a isa T ? a : _entry(T, ForwardDiff.value(a))
@inline _entry(::Type{T}, a) where {T} = convert(T, a)

function _factor!(F::ChainCache{T}, alg::ChainSolver, A) where {T}
    invd, C, core = F.invd, F.C, alg.core
    @inbounds for (q, j) in enumerate(core), (p, i) in enumerate(core)
        C[p, q] = _entry(T, A[i, j])
    end
    @inbounds for r in alg.chains
        s = zero(T)
        for i in reverse(r)
            invd[i] = inv(_entry(T, A[i, i]) - s)
            s = _entry(T, A[i-1, i]) * invd[i] * _entry(T, A[i, i-1])
        end
        p = searchsortedfirst(core, first(r) - 1)
        C[p, p] -= s
    end
    F.lu[] = lu!(C; check=false)
    nothing
end

# Same as `ldiv!`. The core is small, so a LAPACK call costs far more than the arithmetic,
# above all when many threads enter the BLAS library at once.
function _lu_solve!(F::LU, r)
    A, n = F.factors, length(r)
    @inbounds for i in 1:n
        p = F.ipiv[i]
        r[i], r[p] = r[p], r[i]
    end
    @inbounds for j in 1:n
        x = r[j]
        @simd for i in (j+1):n
            r[i] -= x * A[i, j]
        end
    end
    @inbounds for j in n:-1:1
        x = r[j] /= A[j, j]
        @simd for i in 1:(j-1)
            r[i] -= x * A[i, j]
        end
    end
    r
end

function _solve!(u, F::ChainCache{T}, alg::ChainSolver, A, b, y=F.y, r=F.r) where {T}
    invd, core = F.invd, alg.core
    copyto!(y, b)
    @inbounds for c in alg.chains, i in reverse(c)
        y[i-1] -= y[i] * (_entry(T, A[i-1, i]) * invd[i])
    end
    @inbounds for (p, i) in enumerate(core)
        r[p] = y[i]
    end
    _lu_solve!(F.lu[], r)
    @inbounds for (p, i) in enumerate(core)
        u[i] = r[p]
    end
    @inbounds for c in alg.chains, i in c
        u[i] = (y[i] - u[i-1] * _entry(T, A[i, i-1])) * invd[i]
    end
    u
end

_factor!(F::TangentChainCache, alg::ChainSolver, A) = _factor!(F.value, alg, A)

function _solve!(u, F::TangentChainCache{D}, alg::ChainSolver, A, b) where {D}
    (; x, ḃ) = F
    slope(a) = ForwardDiff.partials(convert(D, a))
    @inbounds for i in eachindex(b)
        d = convert(D, b[i])
        F.b[i] = ForwardDiff.value(d)
        ḃ[i] = ForwardDiff.partials(d)
    end
    _solve!(x, F.value, alg, A, F.b)
    @inbounds for j in alg.core, i in alg.core
        ḃ[i] -= slope(A[i, j]) * x[j]
    end
    @inbounds for c in alg.chains, i in c
        ḃ[i-1] -= slope(A[i-1, i]) * x[i]
        ḃ[i] -= slope(A[i, i]) * x[i] + slope(A[i, i-1]) * x[i-1]
    end
    _solve!(ḃ, F.value, alg, A, ḃ, F.ẏ, F.ṙ)
    @inbounds for i in eachindex(u)
        u[i] = D(x[i], ḃ[i])
    end
    u
end

function LinearSolve.SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::ChainSolver; kwargs...)
    F = cache.cacheval
    if cache.isfresh
        _factor!(F, alg, cache.A)
        cache.isfresh = false
    end
    _solve!(cache.u, F, alg, cache.A, cache.b)
    LinearSolve.SciMLBase.build_linear_solution(alg, cache.u, nothing, cache;
        retcode=ReturnCode.Success)
end
