# Posteriors for Bayesian samplers.
#
# Gradient-based samplers want a smooth density on all of ℝⁿ with parameters of order one. A flat prior is
# mapped to the real line by the logistic function, a Gaussian one by its mean and width. The density below includes the
# Jacobian, so that the samples in the physical parameters follow likelihood × prior.

abstract type AbstractPrior end

"""
    FlatPrior(lo, hi)

Constant between `lo` and `hi`, zero outside.
"""
struct FlatPrior <: AbstractPrior
    lo::Float64
    hi::Float64
    FlatPrior(lo, hi) = isfinite(lo) && isfinite(hi) && lo < hi ? new(lo, hi) :
                        throw(ArgumentError("a flat prior needs finite limits lo < hi, got $lo and $hi"))
end

"""
    GaussianPrior(μ, σ)
"""
struct GaussianPrior <: AbstractPrior
    μ::Float64
    σ::Float64
    GaussianPrior(μ, σ) = isfinite(μ) && isfinite(σ) && σ > 0 ? new(μ, σ) :
                          throw(ArgumentError("a Gaussian prior needs a finite μ and σ > 0, got $μ and $σ"))
end

_physical(p::FlatPrior, x) = p.lo + (p.hi - p.lo) / (1 + exp(-x))
_physical(p::GaussianPrior, x) = p.μ + p.σ * x
_unbounded(p::GaussianPrior, θ) = (θ - p.μ) / p.σ
function _unbounded(p::FlatPrior, θ)
    p.lo < θ < p.hi || throw(ArgumentError("$θ is not inside the prior ($(p.lo), $(p.hi))"))
    log((θ - p.lo) / (p.hi - θ))
end
# normalised densities of x
_log_prior(::FlatPrior, x) = -abs(x) - 2log1p(exp(-abs(x)))
_log_prior(::GaussianPrior, x) = -x^2 / 2 - log(2π) / 2

"""
    Posterior(loglikelihood; priors...)

`loglikelihood(θ)` + log prior, for samplers. `θ` is a `NamedTuple` with the names of the priors. A prior is a
[`FlatPrior`](@ref) or a [`GaussianPrior`](@ref), or a vector of them for a parameter that is a vector. The likelihood must accept
ForwardDiff numbers, as all likelihoods of this package do.

```julia
bao = load_bao(mean_file, covariance_file)
p = Posterior(h = FlatPrior(0.5, 0.9), Ω_m = FlatPrior(0.1, 0.5)) do θ
    c = cosmology(h = θ.h, Ω_b = 0.0224 / θ.h^2, Ω_c = θ.Ω_m - 0.0224 / θ.h^2, Yp = 0.2457)
    -bao_χ²(bao, c, recombination(c)) / 2
end
```

Samplers work in unbounded coordinates of order one; [`physical`](@ref)`(p, x)` gives the parameters and
[`unbounded`](@ref)`(p, θ)` is the inverse. With `LogDensityProblems` loaded `p` is a log density with gradient, which AdvancedHMC,
DynamicHMC, Pathfinder and others take. [`sample_posterior`](@ref) runs NUTS.
"""
struct Posterior{F,P<:NamedTuple}
    loglikelihood::F
    priors::P
    function Posterior(loglikelihood; priors...)
        P = values(priors)
        isempty(P) && throw(ArgumentError("a posterior needs at least one parameter with a prior"))
        for (name, p) in pairs(P)
            p isa AbstractPrior || (p isa AbstractVector{<:AbstractPrior} && !isempty(p)) ||
                throw(ArgumentError("the prior of $name must be a FlatPrior, a GaussianPrior or a vector of them"))
        end
        new{typeof(loglikelihood),typeof(P)}(loglikelihood, P)
    end
end

_flat(p::Posterior) = reduce(vcat, map(q -> q isa AbstractPrior ? AbstractPrior[q] : AbstractPrior[q...], values(p.priors)))
"Number of parameters of a [`Posterior`](@ref)."
Base.length(p::Posterior) = sum(q -> q isa AbstractPrior ? 1 : length(q), values(p.priors))

"Names of the coordinates of a [`Posterior`](@ref), `ε[3]` for the third element of a vector."
parameter_names(p::Posterior) = reduce(vcat, [q isa AbstractPrior ? [string(n)] : ["$n[$i]" for i in eachindex(q)]
                                              for (n, q) in pairs(p.priors)])

"""
    physical(p::Posterior, x)

The parameters, a `NamedTuple`, at the unbounded coordinates `x`.
"""
function physical(p::Posterior, x::AbstractVector)
    length(x) == length(p) || throw(DimensionMismatch("$(length(x)) coordinates for $(length(p)) parameters"))
    at = Ref(0)
    map(p.priors) do q
        q isa AbstractPrior && return _physical(q, x[at[] += 1])
        [_physical(r, x[at[] += 1]) for r in q]
    end
end

"""
    unbounded(p::Posterior, θ)

The coordinates of the parameters `θ`, a `NamedTuple` with the names of the priors.
"""
function unbounded(p::Posterior, θ::NamedTuple)
    Set(keys(θ)) == Set(keys(p.priors)) || throw(ArgumentError("the parameters are $(join(keys(p.priors), ", "))"))
    reduce(vcat, [q isa AbstractPrior ? [_unbounded(q, θ[n])] : _unbounded.(q, θ[n]) for (n, q) in pairs(p.priors)])
end

"""
    log_posterior(p::Posterior, x)

Log of the posterior density in the unbounded coordinates `x`, up to the evidence. Where the likelihood throws an `ArgumentError`, as
[`cosmology`](@ref) does for a negative density of dark matter, no such universe exists and the density is zero, `-Inf`.
"""
function log_posterior(p::Posterior, x::AbstractVector)
    prior = sum(_log_prior(q, xi) for (q, xi) in zip(_flat(p), x))
    ℓ = try
        p.loglikelihood(physical(p, x))
    catch e
        e isa ArgumentError || rethrow()
        oftype(prior, -Inf)
    end
    ℓ isa Real || throw(ArgumentError("the log-likelihood must be a number, got $(typeof(ℓ))"))
    isnan(_value(ℓ)) && throw(ArgumentError("the log-likelihood is NaN at $(map(v -> _value.(v), physical(p, x)))"))
    prior + ℓ
end

"(log density, gradient) at `x`."
function log_posterior_gradient(p::Posterior, x::AbstractVector)
    result = ForwardDiff.DiffResults.GradientResult(float.(x))
    ForwardDiff.gradient!(result, y -> log_posterior(p, y), x)
    ForwardDiff.DiffResults.value(result), ForwardDiff.DiffResults.gradient(result)
end

"""
    sample_posterior(p::Posterior; n = 1000, warmup = 500, chains = 4, start = nothing, accept = 0.8, seed = 1,
        progress = false)

Samples of a [`Posterior`](@ref) with the No-U-Turn sampler of AdvancedHMC, a Hamiltonian Monte Carlo that
chooses the length of its trajectories itself. During the warm-up it adapts the step size and a full mass matrix (a diagonal one
above 50 parameters). Load the packages first: `using AdvancedHMC, MCMCDiagnosticTools`.

`start` is a `NamedTuple` of parameters; the chains begin near it, or near the middle of the priors. The chains run on different
threads when Julia has several. A step to parameters for which no universe exists, see [`log_posterior`](@ref), is refused and counted
among the divergences; an error at the start itself is shown.

Returns `(; names, samples, mean, std, rhat, ess, log_posterior, divergences)` with `samples[i, chain, parameter]`. Trust the result
only if `rhat` is below about 1.01 for every parameter, `ess` is some hundreds, and there are no divergences.
"""
function sample_posterior end
