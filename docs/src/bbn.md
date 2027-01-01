```@meta
CurrentModule = Cosmic
```

# Big Bang nucleosynthesis

Most Boltzmann codes take the helium fraction from an external table. Here the
network is part of the package: the weak ``n \leftrightarrow p`` rates with
their finite-temperature QED and thermal corrections, a reaction network over
the light nuclides with the PRIMAT rate compilation (each of the 62 reaction
rates shipped as a data file with provenance, plus detailed-balance closures),
and the nuclear evolution integrated through the same background the rest of
the code uses — including any exotic components, since the Friedmann equation
is assembled from the species list.

This buys three things. First, consistency: `cosmology()` with the default
`Yp = :bbn` gives every downstream module — recombination, CMB damping tail,
diffusion distortions — a helium abundance that actually corresponds to its
baryon density and expansion history. Second, reach: deuterium, helium-3,
lithium — the observables of BBN — come out of the same call (`bbn`,
`primordial_bbn`), with Monte-Carlo rate-uncertainty propagation in `bbn_mc`.
Third, a gate for new physics: anything that changes the expansion rate or
injects energy (extra radiation from decaying dark matter, a gravitational-wave
background contributing to ``N_{\rm eff}``, lepton asymmetries) feeds through
to abundances that can be checked against observation within the same package.

Reverse rates follow from the forward tables by detailed balance. One reaction of the
network, ``{}^7{\rm Li} + d \to {}^8{\rm Li} + p``, absorbs energy, and below
``T_9 \approx 0.01`` its rate is too small to write as a floating-point number. The published
table holds ``10^{-70}`` there; the network leaves the reaction out at those temperatures.
Versions up to 0.4.0 used the placeholder, which gave an enormous reverse rate. On some
processors the solver then stopped early or returned wrong D/H and lithium-7 without a
warning, so abundances computed with them should be recomputed. An integration that does not
finish is now an error.

Two caveats worth knowing. Rate compilations differ: PRIMAT and PArthENoPE
disagree at the 2.6% level on D/H and more on lithium-7, so comparisons should
name the compilation. And the quoted abundances inherit the network's
truncation — the full CNO extension relevant to the lithium problem at the
``10^{-4}`` level is not yet included.

## Your own nuclear rates

Any rate of the network can be replaced, by a function of ``T_9`` or by an S-factor that is integrated over the Gamow peak:

```julia
S(E) = 0.05067 + 0.2453E                                    # MeV b, E in MeV; a made-up d(d,n)³He
λ = rate_from_S_factor("d_d__He3_n", S)
bbn(reactions = Dict("d_d__He3_n" => λ))
bbn_mc(reactions = Dict("d_d__He3_n" => (λ, 1.02)))          # with an error of 2 %
```

The reverse rate follows by detailed balance. With the published S-factors of d(p,γ)³He, d(d,n)³He and d(d,p)t behind PArthENoPE,
integrated here, the rates agree with its tables to 0.05 to 0.2 % between ``T_9 = 0.05`` and 2, and D/H is ``2.5004\times10^{-5}``
with them and ``2.5028\times10^{-5}`` with the tables.

## Extra energy during BBN

`bbn_density_response` differentiates the abundances with respect to an additional
energy density ``\rho_X(T)``, one temperature bin at a time, and `bbn_expansion_modes`
turns the result into the combinations of ``\rho_X(T)`` that the data constrain, in the
manner of Cook & Meyers, Phys. Rev. D 113, 043519 (2026). `bbn_χ²` compares a solution
with the observed abundances in `BBN_OBSERVED`. The two rate compilations disagree on
D/H by about as much as the measurement error, so quote a result for both before reading
a deuterium tension as new physics.

The modes need not look like those of Cook & Meyers. Their Fig. 3 shows a first mode that is
nearly the same in every temperature bin, although the abundances do not respond to a density
at temperatures where nothing happens. The kernels here vanish there. A constant numerical
offset in D/H between the perturbed and the reference run, of order ``10^{-5}``, would give
such a flat mode. That explanation fits the figure but has not been confirmed.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["bbn.jl", "bbn_thermal.jl", "bbn_expansion.jl"]
Private = false
```
