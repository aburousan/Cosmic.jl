# Linear solver for the implicit steps of the Boltzmann hierarchy.
#
# Above the first few multipoles, F_ℓ couples only to F_{ℓ±1}. Each species (and each
# momentum bin of a massive one) therefore contributes a long tridiagonal chain that hangs
# off a small core: the fluids, the metric and the lowest moments, which gravity and
# Thomson scattering couple to each other. Eliminating the chains from ℓ_max downwards
# creates no fill, so a solve costs O(n + n_core²) instead of O(n²), with n ≈ 380 and
# n_core ≈ 45. It is an exact direct solve; nothing is dropped.

import LinearSolve
using LinearAlgebra: LU, lu!

struct ChainSolver <: LinearSolve.SciMLLinearSolveAlgorithm
    chains::Vector{UnitRange{Int}}     # state indices eliminated, lowest ℓ first
    core::Vector{Int}
end

function ChainSolver(L::Layout)
    # The Horndeski scalar equation also reads the ℓ = 3 moments.
    ℓ_core = L.has_mg ? 3 : 2
    chains = [(i0+ℓ_core+1):(i0+lmax) for (i0, lmax) in _towers(L) if lmax > ℓ_core]
    in_chain = falses(L.n)
    foreach(r -> in_chain[r] .= true, chains)
    ChainSolver(chains, findall(!, in_chain))
end

struct ChainCache
    invd::Vector{Float64}
    y::Vector{Float64}
    C::Matrix{Float64}
    r::Vector{Float64}
    lu::Base.RefValue{LU{Float64,Matrix{Float64},Vector{Int}}}
end

LinearSolve.needs_concrete_A(::ChainSolver) = true

function LinearSolve.init_cacheval(alg::ChainSolver, A, b, u, Pl, Pr, maxiters::Int, abstol,
    reltol, verbose, assumptions::LinearSolve.OperatorAssumptions)
    m = length(alg.core)
    C = Matrix{Float64}(undef, m, m)
    ChainCache(zeros(length(b)), zeros(length(b)), C, zeros(m),
        Ref(LU(C, zeros(Int, m), 0)))
end

function _factor!(F::ChainCache, alg::ChainSolver, A)
    invd, C, core = F.invd, F.C, alg.core
    @inbounds for (q, j) in enumerate(core), (p, i) in enumerate(core)
        C[p, q] = A[i, j]
    end
    @inbounds for r in alg.chains
        s = 0.0
        for i in reverse(r)
            invd[i] = inv(A[i, i] - s)
            s = A[i-1, i] * invd[i] * A[i, i-1]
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
            r[i] -= A[i, j] * x
        end
    end
    @inbounds for j in n:-1:1
        x = r[j] /= A[j, j]
        @simd for i in 1:(j-1)
            r[i] -= A[i, j] * x
        end
    end
    r
end

function _solve!(u, F::ChainCache, alg::ChainSolver, A, b)
    y, invd, r, core = F.y, F.invd, F.r, alg.core
    copyto!(y, b)
    @inbounds for c in alg.chains, i in reverse(c)
        y[i-1] -= A[i-1, i] * invd[i] * y[i]
    end
    @inbounds for (p, i) in enumerate(core)
        r[p] = y[i]
    end
    _lu_solve!(F.lu[], r)
    @inbounds for (p, i) in enumerate(core)
        u[i] = r[p]
    end
    @inbounds for c in alg.chains, i in c
        u[i] = invd[i] * (y[i] - A[i, i-1] * u[i-1])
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
