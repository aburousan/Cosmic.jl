# Cosmic.jl

[![Docs](https://img.shields.io/badge/docs-online-blue.svg)](https://aburousan.github.io/Cosmic.jl/dev/)
[![Build Status](https://github.com/aburousan/Cosmic.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/aburousan/Cosmic.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/aburousan/Cosmic.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/aburousan/Cosmic.jl)

Cosmology in pure Julia, from the first nuclei to the galaxies. You describe a universe, and Cosmic.jl solves its light elements,
recombination, microwave background, galaxies' matter spectrum and more, all from the same equations.

![A simulated microwave sky and the spectra it is drawn from](docs/src/assets/sky.png)

**[Manual with code and output (PDF)](docs/manual/cosmic_manual.pdf)** · **[Documentation](https://aburousan.github.io/Cosmic.jl/dev/)** · **[Checks and accuracy](docs/src/validation.md)** · **[References](docs/src/references.md)**

## Install

Julia 1.12 or newer. In Julia press `]` and type

```
pkg> add https://github.com/aburousan/Cosmic.jl
```

Start Julia with `julia -t auto`, so that it uses all cores.

## Try it

```julia
using Cosmic

c = cosmology()                    # Planck 2018; the helium comes from nucleosynthesis
r = recombination(c)               # the first atoms
s = lensed_cmb_spectra(c, r)       # microwave background with lensing
P = matter_power_spectrum(c, r)    # matter today

age(c)                             # 13.787 Gyr
r_drag(r)                          # 147.2 Mpc, the ruler of galaxy surveys
σ8(P)                              # 0.814
D_ℓ(s.lensed, :TT)                 # ℓ(ℓ+1)C_ℓ/2π in μK²
```

Change anything and run it again:

```julia
cosmology(m_ν = [0.1, 0.1, 0.1])                     # heavier neutrinos
cosmology(Ω_k = 0.01)                                # curved space
cosmology(w_func = a -> -1 + 0.1 * (1 - a)^2)        # your own dark energy
cosmology(m_wdm = 3.0, Ω_wdm = 0.26, Ω_c = 0.0)      # warm dark matter
cosmology(m_axion = 1e-25, Ω_axion = 0.05, Ω_c = 0.21)   # a light axion
```

## How it fits together

```mermaid
flowchart LR
    U["<b>Your universe</b><br/>species, curvature,<br/>dark energy, gravity"] --> B["<b>First minutes</b><br/>neutrinos, light elements"]
    B --> R["<b>First atoms</b><br/>recombination, reionization"]
    R --> E["<b>Perturbations</b><br/>photons, neutrinos,<br/>atoms, dark matter"]
    I["<b>Inflation</b><br/>or any spectrum"] --> E
    E --> C["Microwave background<br/>T, E, B, lensing"]
    E --> M["Matter and halos"]
    E --> S["Second order<br/>bispectrum"]
    I --> G["Gravitational waves<br/>black holes"]
    R --> D["Spectral distortions"]
    M --> F["Infrared background"]
    C --> L["<b>Fits to data</b><br/>Planck, DESI, supernovae"]
    M --> L
```

Each step uses the result of the one before. If you change the neutrinos, the helium changes, then the first atoms, and then every spectrum.

![What the universe is made of, at every time](docs/src/assets/history.png)

## What it can do

| | |
|---|---|
| **Any universe** | curvature, massive neutrinos, dark energy of any kind, warm or decaying dark matter, extra radiation |
| **Light elements** | 62 nuclear reactions, calculated weak rates, error bars, your own nuclear rates |
| **Neutrinos** | decoupling with oscillations, N_eff = 3.044 calculated, new light particles |
| **First atoms** | HyRec-2020 and RECFAST, reionization, energy from dark matter, dark matter that scatters |
| **Microwave background** | T, E, B, lensing, gravitational waves, vector modes, in flat and curved space |
| **Matter** | linear and non-linear spectrum (HMcode, halofit, one loop), growth, halos |
| **Dark matter** | relic density, axions from 10⁻³³ eV up, their isocurvature, smallest halos, warm dark matter, sterile neutrinos |
| **Gravity** | Horndeski theories with stable functions, and gravitational waves with their own speed |
| **Early universe** | inflation mode by mode, induced gravitational waves, primordial black holes |
| **Second order** | intrinsic bispectrum of T and E and its bias on f_NL |
| **More skies** | distortions of the CMB spectrum from heat and from photons, small or large, and their pattern on the sky; cosmic infrared background |
| **Data** | Planck 2018, DESI and Pantheon+ likelihoods, fits with Hamiltonian Monte Carlo; sky maps together with [Healpix.jl](https://github.com/JuliaAstro/Healpix.jl) ([example](Examples/planck_map.jl)) |
| **For research** | exact derivatives of every result, multithreading, graphics cards for the heavy projections |

![Sound waves in the early universe, and the spectrum in other universes](docs/src/assets/waves.png)

![Six results: matter, light elements, first atoms, gravitational waves, distortions, light axions](docs/src/assets/results.png)

Beside real data and other calculations:

![Planck, DESI, the bias of the second order on f_NL, light axions, sterile neutrinos, heat at different times](docs/src/assets/checks.png)

Everything in the figures was calculated with Cosmic.jl and drawn with [Makie](https://makie.org)
([code](docs/figures)).

## More examples

```julia
# light elements, with the errors of all nuclear rates
bbn(ω_b = 0.02242).Y_p                                # 0.24569
bbn_mc(n = 200).DH                                    # mean and spread of deuterium

# matter with the gas that active galaxies blow out
hmcode_power(P; logT_AGN = 7.8)

# gravitational waves from a bump in the density spectrum
bump(k) = 0.01 * exp(-log(k / 1e12)^2)
sigw_spectrum(bump, c; kmin = 1e10, kmax = 1e14)

# how the ruler of galaxy surveys changes with the Hubble constant, exactly
using ForwardDiff
ForwardDiff.derivative(h -> r_drag(recombination(cosmology(; h))), 0.6766)    # -166.9 Mpc

# a fit to DESI (bao is read with load_bao)
using AdvancedHMC, MCMCDiagnosticTools
fit = Posterior(Ω_m = FlatPrior(0.1, 0.5), h = FlatPrior(0.5, 0.9)) do θ
    u = cosmology(h = θ.h, Ω_b = 0.0222 / θ.h^2, Ω_c = θ.Ω_m - 0.0228 / θ.h^2)
    -bao_χ²(bao, u, recombination(u)) / 2
end
sample_posterior(fit)
```

The [manual](docs/manual/cosmic_manual.pdf) goes through all of it, one topic per chapter, with the output.

## How accurate it is

Compared with other codes run at high accuracy for the same cosmology:

| | largest difference | with |
|---|---|---|
| Age of the universe | 2 parts in 10⁹ | CLASS |
| Redshift of the first atoms | 4 parts in 10⁸ | CAMB |
| Size of the sound waves, `r_drag` | 0.002 % | CAMB |
| T and E spectra, ℓ = 30 to 2000 | 0.03 % | CAMB, CLASS |
| T and E spectra, ℓ < 30 | 0.1 % | CAMB, CLASS |
| B from lensing | 0.08 % | CAMB |
| Linear matter spectrum | 0.003 % | CAMB |
| HMcode-2020 | 0.07 % | CAMB |
| Helium from nucleosynthesis | 0.01 % | PRIMAT |
| μ and y distortions, with the heating of CLASS | 0.02 % | CLASS |
| Planck 2018 `plik_lite`, χ² for 613 numbers | 587.3, against 587.0 and 587.7 | CLASS, CAMB |

Codes can share a mistake, so there are also checks that use no other code. For example, a distorted CMB spectrum
carries exactly the heat that was put in (to 3 parts in 10⁸), light axions of 10⁻²⁸ and 10⁻²⁶ eV give the same matter spectrum when every swing of their field is followed (to 0.1 %), atoms in equilibrium with the light follow the Saha equation (1 part in 10⁶), and a cold
neutron decays with its measured lifetime. The spectral distortions also agree with the published table of CosmoTherm to 0.05 % at every frequency.

The [page on accuracy](docs/src/validation.md) has the details, and the tests repeat them: `] test Cosmic`.

## What is missing

- An axion that swings fast while gravity is already modified is refused.
- Second order works in flat space. It follows isocurvature waves and mixtures of them with the usual ones. Everything of first order works in
  curved space, vector modes and gravitational waves included.
- The differential equations are solved on the processor. Graphics cards take over the projection of flat CMB spectra and the kernel of induced
  gravitational waves.
- An asymmetry between neutrinos and antineutrinos acts on nucleosynthesis, the expansion and the CMB, but not yet on neutrino decoupling.

## References

Every paper that the code rests on is in the [list of references](docs/src/references.md), sorted by subject, with what was taken from it
([BibTeX](docs/src/refs.bib)). If you use a part of Cosmic.jl in a paper, please cite the work behind that part as well.

## Contribute

Open an issue or a pull request on [GitHub](https://github.com/aburousan/Cosmic.jl). New features need a test.

The package follows Baumann's *Cosmology* and Dodelson & Schmidt's *Modern Cosmology*, and grew out of a
[cosmology course](https://rousan.netlify.app/pages/physics/courses/cosmology/main_page) at the Indian Association for the Cultivation of Science.
