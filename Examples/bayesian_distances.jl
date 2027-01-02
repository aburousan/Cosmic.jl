# Parameters from DESI distances and Pantheon+ supernovae with the No-U-Turn sampler.
#
#     julia -t 4 --project=Examples Examples/bayesian_distances.jl FOLDER
#
# FOLDER holds the public files, from github.com/CobayaSampler/bao_data (desi_bao_dr2) and .../sn_data (PantheonPlus):
#     desi_gaussian_bao_ALL_GCcomb_mean.txt, desi_gaussian_bao_ALL_GCcomb_cov.txt, Pantheon+SH0ES.dat, Pantheon+SH0ES_STAT+SYS.cov
using Cosmic, AdvancedHMC, MCMCDiagnosticTools, Printf, Statistics

folder = ARGS[1]
bao = load_bao(joinpath.(folder, ("desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt"))...)
sn = load_supernovae(joinpath.(folder, ("Pantheon+SH0ES.dat", "Pantheon+SH0ES_STAT+SYS.cov"))...)

# any function of the parameters that returns a cosmology will do here
function model(θ; w0=-1.0, wa=0.0)
    Ω_b = θ.ω_b / θ.h^2
    cosmology(; h=θ.h, Ω_b, Ω_c=θ.Ω_m - Ω_b - 0.06 / 93.14 / θ.h^2, w0, wa, Yp=0.2457)
end
distances(c) = -(bao_χ²(bao, c, recombination(c)) + supernova_χ²(sn, c).χ²) / 2

# Baryon density from nucleosynthesis, as in the DESI papers. Dark energy is w₀ today and w₀ + wₐ early on. If the second were above 0, dark
# energy would rule the early universe, and the likelihood falls off a cliff there. With w₀ + wₐ as the parameter, the cliff is the edge of
# a prior, which the sampler never meets, and a flat prior on it is the same as a flat prior on wₐ.
base = (; Ω_m=FlatPrior(0.1, 0.5), h=FlatPrior(0.5, 0.9), ω_b=GaussianPrior(0.02218, 0.00055))
posteriors = (
    "BAO, ΛCDM" => Posterior(θ -> (c = model(θ); -bao_χ²(bao, c, recombination(c)) / 2); base...),
    "BAO and supernovae, ΛCDM" => Posterior(θ -> distances(model(θ)); base...),
    "BAO and supernovae, w₀wₐ" => Posterior(θ -> distances(model(θ; θ.w0, wa=θ.w_early - θ.w0)); base...,
        w0=FlatPrior(-2.0, 0.0), w_early=FlatPrior(-4.0, 0.0)))

for (title, p) in posteriors
    seconds = @elapsed r = sample_posterior(p; n=1000, warmup=500, chains=4, accept=0.95, start=merge((; Ω_m=0.3, h=0.68, ω_b=0.0222),
        haskey(p.priors, :w0) ? (; w0=-0.9, w_early=-1.1) : (;)))
    @printf("%s (%.0f s, %d divergences)\n", title, seconds, r.divergences)
    for (i, name) in enumerate(r.names)
        @printf("  %-4s %8.4f ± %.4f   rhat %.3f   effective samples %.0f\n", name, r.mean[i], r.std[i], r.rhat[i], r.ess[i])
    end
    if "w_early" in r.names
        wa = r.samples[:, :, findfirst(==("w_early"), r.names)] .- r.samples[:, :, findfirst(==("w0"), r.names)]
        @printf("  wa   %8.4f ± %.4f\n", mean(wa), std(wa))
    end
end
