module CosmicHMCExt

using Cosmic, AdvancedHMC, MCMCDiagnosticTools, Random, Statistics

function Cosmic.sample_posterior(p::Posterior; n=1000, warmup=500, chains=4, start=nothing, accept=0.8, seed=1, progress=false)
    n >= 4 && warmup >= 50 && chains >= 1 || throw(ArgumentError("need n ≥ 4, warmup ≥ 50 and chains ≥ 1"))
    d = length(p)
    x0 = start === nothing ? zeros(d) : unbounded(p, start)
    p.loglikelihood(physical(p, x0))               # a mistake in the likelihood shows here
    runs = Vector{Any}(undef, chains)
    Threads.@threads for c in 1:chains
        rng = Xoshiro(seed * 1000003 + c)
        x = x0
        for width in 0.1 ./ 2 .^ (0:10)            # near an edge of what is possible, start closer
            x = x0 .+ width .* randn(rng, d)
            isfinite(log_posterior(p, x)) && break
        end
        metric = d <= 50 ? DenseEuclideanMetric(d) : DiagEuclideanMetric(d)
        h = Hamiltonian(metric, y -> log_posterior(p, y), y -> log_posterior_gradient(p, y))
        integrator = Leapfrog(find_good_stepsize(rng, h, x))
        kernel = HMCKernel(Trajectory{MultinomialTS}(integrator, GeneralisedNoUTurn()))
        adaptor = StanHMCAdaptor(MassMatrixAdaptor(metric), StepSizeAdaptor(accept, integrator))
        runs[c] = AdvancedHMC.sample(rng, h, kernel, x, n + warmup, adaptor, warmup;
            drop_warmup=true, progress=progress && c == 1, verbose=false)
    end
    flat(x) = reduce(vcat, map(v -> v isa Number ? [v] : collect(v), values(physical(p, x))))
    samples = [flat(runs[c][1][i])[k] for i in 1:n, c in 1:chains, k in 1:d]
    diagnostics = ess_rhat(samples)
    (names=parameter_names(p), samples, mean=vec(mean(samples; dims=(1, 2))), std=vec(std(reshape(samples, :, d); dims=1)),
        rhat=diagnostics.rhat, ess=diagnostics.ess,
        log_posterior=[runs[c][2][i].log_density for i in 1:n, c in 1:chains],
        divergences=sum(s.numerical_error for c in 1:chains for s in runs[c][2]))
end

end
