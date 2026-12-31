```@meta
CurrentModule = Cosmic
```

# Neutrinos and relativistic relics

## The effective number of neutrino species

``N_{\rm eff} = 3.044`` is usually quoted; here it is calculated. [`neutrino_decoupling`](@ref) follows the
density matrix ``\varrho_{\alpha\beta}(p)`` of the three flavours from 20 MeV through ``e^+e^-`` annihilation,

```math
\frac{\partial\varrho}{\partial t} - Hp\frac{\partial\varrho}{\partial p} = -i[\mathcal H, \varrho] + \mathcal I[\varrho],
```

with neutrino oscillations in vacuum and in the plasma, and the complete two-body collision term: scattering on
electrons and positrons, annihilation, and scattering among neutrinos, with the full flavour structure and
Pauli blocking. The plasma has its QED pressure to ``O(e^3)`` (`qed_pressure`). The oscillations are far faster
than expansion and collisions and are averaged, which Froustey, Pitrou & Volpe
([arXiv:2008.01074](https://arxiv.org/abs/2008.01074)) found to change ``N_{\rm eff}`` by ``10^{-6}``.

| | ``N_{\rm eff}``, no oscillations | with oscillations |
|---|---|---|
| Cosmic.jl, parameters of Froustey et al. | 3.0433 | 3.0439 |
| Froustey et al. (2020), table 1 | 3.0434 | 3.0440 |
| Cosmic.jl, default parameters | | 3.04393 |
| Bennett et al. ([arXiv:2012.02726](https://arxiv.org/abs/2012.02726)) | 3.04341 | 3.04398 |

The effective temperatures of the three flavours agree with Froustey et al. to all five digits they print. The
result changes by ``10^{-6}`` with the number of momenta, the quadrature, the tolerance and the initial temperature.
QED corrections to the weak rates themselves are not included. They were once estimated at ``-0.001``. Two later calculations
find much less: ``+8\times10^{-5}`` with all diagrams and massless electrons
([arXiv:2412.03958](https://arxiv.org/abs/2412.03958)), and ``-3\times10^{-5}`` or smaller for the largest class of diagrams with the electron mass
([arXiv:2402.18481](https://arxiv.org/abs/2402.18481)).

The solution for the default parameters is shipped (`standard_qke_history`). Nucleosynthesis takes its expansion rate,
its clock and the spectrum of ``\nu_e`` from it, and so does ``g_*(T)`` below 10 MeV. Versions up to 0.4.1 used
three thermal spectra without oscillations here, which gave 3.0428 and a helium abundance that was
``1.6\times10^{-4}`` lower. Passing `N_eff = :derived` to `cosmology()` uses the calculated value
instead of the standard 3.044.

Other mixing parameters or an inverted mass ordering need a new solution, which takes about a minute on many cores:

```julia
h = neutrino_decoupling(Δm²31 = -2.45e-3)
qke_neff(h)
bbn(ω_b = 0.02242, qke_history = h)
```

`load_flavor_density_history` reads the output of FortEPiaNO into the same form, for example for sterile neutrinos.

## Distribution functions

The momentum distribution ``f_0(q)`` a neutrino is born with enters the physics
in exactly one place, the `NeutrinoDistribution` abstraction, and everything
downstream — background density and pressure, and the momentum-resolved
free-streaming hierarchy — is built from it.

`FermiDirac(ξ)` carries a degeneracy parameter ``\xi = \mu/T`` (a lepton
asymmetry). Its ``f_0`` is the neutrino-plus-antineutrino pair average,
``[f(q-\xi)+f(q+\xi)]/2``. A nonzero ``\xi`` enhances the relativistic energy
density by the exact factor

```math
\frac{\rho_\nu(\xi)}{\rho_\nu(0)} = 1 + \frac{30}{7}\left(\frac{\xi}{\pi}\right)^2
                                     + \frac{15}{7}\left(\frac{\xi}{\pi}\right)^4,
```

which is what `degenerate_Neff_factor` returns and what a degenerate species
contributes as extra ``\Delta N_{\rm eff}``. Set per-species asymmetries with
`cosmology(ξ_ν = [ξ1, ξ2, ξ3])` or one common value with `ξ_ν = 0.1`.
Each massive species is evolved on its own distribution-specific momentum
grid; no common-``f_0`` assumption is made.

BBN charged-current rates require the electron-flavour chemical potential,
which is not generally the same object as a list attached to mass slots.
Cosmic infers `ξ_νe` only when every slot has a common ξ. For unequal values,
pass `cosmology(ξ_νe=...)` explicitly; without a neutrino oscillation/QKE model
there is no justified automatic mapping.

`TabulatedNu(f0, dlnf0)` accepts an arbitrary distribution — non-thermal
relics, sterile admixtures — as callables for ``f_0(q)`` and
``d\ln f_0/d\ln q``.

## Massive neutrinos in the perturbations

A massive free-streaming species cannot be described by a fluid: particles of
different momenta move at different speeds through the same point, and that
velocity dispersion is what erases small-scale structure. The Boltzmann
hierarchy is therefore solved per momentum bin (`MassiveNuGrid`), with the
background and perturbation sectors built from the same quadrature so the two
are consistent by construction. The warm-dark-matter species of
[the background page](background.md) reuses this machinery unchanged.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["neff.jl", "neutrino_decoupling.jl", "neutrino_qke.jl"]
Private = false
```
