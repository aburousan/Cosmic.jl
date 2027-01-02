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
([arXiv:2008.01074](@cite Froustey:2020mcq)) found to change ``N_{\rm eff}`` by ``10^{-6}``.

| | ``N_{\rm eff}``, no oscillations | with oscillations |
|---|---|---|
| Cosmic.jl, parameters of Froustey et al. | 3.0433 | 3.0439 |
| Froustey et al. (2020), table 1 | 3.0434 | 3.0440 |
| Cosmic.jl, default parameters | | 3.04393 |
| Bennett et al. ([arXiv:2012.02726](@cite Bennett:2020zkv)) | 3.04341 | 3.04398 |

The effective temperatures of the three flavours agree with Froustey et al. to all five digits they print. The
result changes by ``10^{-6}`` with the number of momenta, the quadrature, the tolerance and the initial temperature.
QED corrections to the weak rates themselves are not included. They were once estimated at ``-0.001``. Two later calculations
find much less: ``+8\times10^{-5}`` with all diagrams and massless electrons
([arXiv:2412.03958](@cite Jackson:2024gtr)), and ``-3\times10^{-5}`` or smaller for the largest class of diagrams with the electron mass
([arXiv:2402.18481](@cite Drewes:2024wbw)).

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

### Fewer neutrinos than three

A particle that gives its energy to electrons or photons after the neutrinos have left them lowers ``N_{\rm eff}``. `neutrino_decoupling` takes two
kinds. A `ThermalRelic(m, g)` stays in equilibrium with the plasma while it disappears; a `DecayingRelic(mY, τ)` is out of
equilibrium and decays:

```julia
h = neutrino_decoupling(relics = (ThermalRelic(6.0, 2),))             # a complex scalar of 6 MeV
qke_neff(h)
bbn(ω_b = 0.02242, qke_history = h)
```

Nucleosynthesis then has the distorted neutrino spectra, the energy of the particle and the dilution of the baryons. Codes that give the neutrinos a
temperature find less helium for particles of a few MeV, and so does this one if the spectra are replaced by thermal ones
with the same energy. For a complex scalar of 2, 3, 4, 6 and 8 MeV together with a vector 2.01 times as heavy the change of ``Y_p`` is then
-0.0013, -0.0011, -0.0007, -0.0002 and 0.0000, and PRyMordial has -0.0014, -0.0012, -0.0007, -0.0002 and 0.0000. With the
spectra as they are solved it is -0.0003, +0.0004, +0.0012, +0.0018 and +0.0017.

The reason is the shape of the spectra. Electrons and positrons at the higher temperature of the plasma refill the energetic neutrinos first, and
these turn protons into neutrons. A separate calculation confirms it. It takes the solved spectra and integrates the
weak rates and the neutron fraction on its own. For a scalar of 4, 6 and 8 MeV alone:

| change of ``Y_p`` | 4 MeV | 6 MeV | 8 MeV |
|---|---|---|---|
| solved minus thermal spectra, here | 0.00119 | 0.00147 | 0.00145 |
| the same, separate calculation | 0.00122 | 0.00150 | 0.00148 |
| with the scalar minus without, here | -0.0004 | +0.0006 | +0.0010 |
| the same, separate calculation | -0.0008 | +0.0003 | +0.0008 |

The separate calculation has recoil and weak magnetism of the nucleons but no radiative corrections, and ends at a fixed temperature of 0.073 MeV. The last two rows
need weak magnetism: without it the separate calculation is lower by 0.0015 in place of 0.0002 to 0.0004. The spectra themselves are those of this package in both.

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
pass `cosmology(ξ_νe=...)` explicitly, or give the solved neutrinos of the next section.

`TabulatedNu(f0, dlnf0)` accepts an arbitrary distribution — non-thermal
relics, sterile admixtures — as callables for ``f_0(q)`` and
``d\ln f_0/d\ln q``.

## A lepton asymmetry during decoupling

If the three flavours begin with different asymmetries, oscillations and collisions bring them closer to each other before the light elements form, but not always all the way.
[`asymmetric_neutrino_decoupling`](@ref) follows the spectra of neutrinos and antineutrinos through this, with the collision integrals of [`neutrino_decoupling`](@ref), the
oscillations, and the potential that the neutrinos make for each other. That potential lets all momenta turn together. The scheme is that of [Froustey & Pitrou](@cite Froustey:2021azz).

```julia
h = asymmetric_neutrino_decoupling((0.1, 0.0, 0.01))       # ξ of ν_e, ν_μ, ν_τ at 20 MeV
neutrino_degeneracy(h, 0.1)                                # (0.038, 0.034, 0.034) at T = 0.1 MeV
qke_neff(h)                                                # 3.0458
c = cosmology(neutrinos = h)                               # its spectra in the expansion, the CMB, matter and BBN
c.Yp                                                       # 0.2368, against 0.2457 without an asymmetry
```

`neutrinos` takes a history of [`neutrino_decoupling`](@ref) as well, for example with new light particles.

What checks it:
- Two of the four cases in figure 10 of that paper. For (0.1, 0, 0.01) the excess of neutrinos, in the units of the figure, ends at 3.8, 3.4 and 3.4 here and near 3.9, 3.6 and 3.5 there, as read from the figure; for
  (0, 0.005, 0.0005) at 0.160, 0.186 and 0.185 here and near 0.16, 0.19 and 0.19 there. Part of the difference is that the muons at 20 MeV, whose heat dilutes the asymmetry by 3%, are counted here.
- With equal asymmetries the helium is that of thermal spectra with the same ``ξ``, to 2×10⁻⁵.
- Without any asymmetry it gives the N_eff of [`neutrino_decoupling`](@ref) to 10⁻⁶. Collisions keep the number of each flavour and oscillations the sum of the three.

The common rotation becomes faster and faster and is averaged below `T_average`.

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
