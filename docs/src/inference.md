```@meta
CurrentModule = Cosmic
```

# Fitting data

A [`Posterior`](@ref) is a likelihood, any function of named parameters, and a prior for each of them. It gives its gradient by
automatic differentiation through the whole calculation, and the samplers of Julia take it as it is.

```julia
using Cosmic, AdvancedHMC, MCMCDiagnosticTools

bao = load_bao("desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt")
p = Posterior(Ω_m = FlatPrior(0.1, 0.5), h = FlatPrior(0.5, 0.9), ω_b = GaussianPrior(0.02218, 0.00055)) do θ
    Ω_b = θ.ω_b / θ.h^2
    c = cosmology(h = θ.h, Ω_b = Ω_b, Ω_c = θ.Ω_m - Ω_b - 0.06 / 93.14 / θ.h^2, Yp = 0.2457)
    -bao_χ²(bao, c, recombination(c)) / 2
end
r = sample_posterior(p)
r.names, r.mean, r.std, r.rhat
```

`sample_posterior` runs the No-U-Turn sampler of AdvancedHMC.jl, which is Hamiltonian Monte Carlo with a trajectory length that is
chosen at every step. Start Julia with as many threads as chains.

`Examples/bayesian_distances.jl` is a complete program: it fits ΛCDM and w₀wₐ to the public files of DESI and Pantheon+ and prints the mean, the error,
the convergence and the effective number of samples of every parameter.

Against Table V of [DESI:2025zgx](@citet), with four chains of 1000 samples each (mean and standard deviation; h from H₀/100):

| data and model | | Cosmic.jl | DESI |
|---|---|---|---|
| BAO + nucleosynthesis, ΛCDM | Ω_m | 0.2978 ± 0.0086 | 0.2977 ± 0.0086 |
| | h | 0.6855 ± 0.0059 | 0.6851 ± 0.0058 |
| BAO + Pantheon+, w₀wₐ | w₀ | -0.888 ± 0.061 | -0.888 +0.055 -0.064 |
| | wₐ | -0.19 ± 0.44 | -0.17 ± 0.46 |

In the w₀wₐ fit 103 of the 4000 steps were divergent, so its tails are less certain than those of the other fits.

## Your own cosmology

The likelihood may build any cosmology: every argument of [`cosmology`](@ref) can be a parameter, and so can the coefficients of functions
that you pass to it.

```julia
# dark energy with your own equation of state
Posterior(w0 = FlatPrior(-2, 0), A = GaussianPrior(0, 0.3)) do θ
    c = cosmology(w_func = a -> θ.w0 + θ.A * sin(log(a)))
    -supernova_χ²(sn, c).χ² / 2
end
```

Priors in a vector make a vector of parameters, `amplitudes = [GaussianPrior(1, 0.2) for _ in 1:50]`. Maps with one amplitude per template and noise
in every pixel are of this kind, and NUTS handles hundreds of them.

## Other samplers

With `LogDensityProblems` loaded, a `Posterior` is a log density with gradient in the sense of that package, for
DynamicHMC, Pathfinder, MCHMC and others. [`log_posterior`](@ref) and [`log_posterior_gradient`](@ref) can be handed to anything else. They live in
coordinates on all of ``\mathbb R^n``, in which the priors have width one; [`physical`](@ref) and [`unbounded`](@ref) go back and forth.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["posterior.jl"]
Private = false
```
