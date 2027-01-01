module CosmicLogDensityExt

using Cosmic, LogDensityProblems

LogDensityProblems.capabilities(::Type{<:Posterior}) = LogDensityProblems.LogDensityOrder{1}()
LogDensityProblems.dimension(p::Posterior) = length(p)
LogDensityProblems.logdensity(p::Posterior, x) = log_posterior(p, x)
LogDensityProblems.logdensity_and_gradient(p::Posterior, x) = log_posterior_gradient(p, x)

end
