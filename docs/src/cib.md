```@meta
CurrentModule = Cosmic
```

# The cosmic infrared background

Dusty galaxies at redshifts 1 to 3 fill the submillimetre sky. Their light is the largest extragalactic foreground of the CMB above
200 GHz, and as it comes from the same matter that lenses the CMB, its maps trace the lenses. `cib_spectra` calculates
both with the halo model of Shang et al. ([arXiv:1109.1522](@cite Shang:2011mh)) that the Planck collaboration fitted to its maps
([arXiv:1309.0382](@cite Planck:2013wqd)).

```julia
c = cosmology()
rec = recombination(c)
halos = CIBHalos(c, rec)                     # seconds
s = cib_spectra(halos, CIBModel(); ν = [353, 545, 857], ℓs = [100, 1000, 3000])
sum(s)[2, 1, 3]                              # 353 × 857 GHz at ℓ = 1000, Jy²/sr
s.φ[:, 2]                                    # 545 GHz with the lensing potential
s.mean                                       # mean intensity, Jy/sr
cib_spectra(halos, CIBModel(T0 = 26.0))      # milliseconds
```

## The model

A galaxy in a halo or subhalo of mass ``M`` shines with

```math
L_\nu(M,z) = L_0\,(1+z)^\delta\,\frac{M}{\sqrt{2\pi\sigma^2}}\,e^{-\log_{10}^2(M/M_{\rm eff})/2\sigma^2}\;\Theta(\nu, T_d), \qquad T_d = T_0(1+z)^\alpha,
```

where ``\Theta\propto\nu^\beta B_\nu(T_d)`` turns into ``\nu^{-\gamma}`` at the frequency where the two have the same slope. With the emissivity ``j_\nu`` the sky has

```math
C_\ell^{\nu\nu'} = \int \frac{d\chi}{\chi^2}\,a^2\,\big[P^{1h}_{\nu\nu'}+P^{2h}_{\nu\nu'}\big](k=(\ell+\tfrac12)/\chi, z).
```

Halos have 200 times the mean density, with the mass function and bias of Tinker et al. (2010) and NFW profiles. Everything else, the linear
spectrum, the distances and the variance of the density, comes from the cosmology, so that neutrino masses, dark energy, warm dark matter
and any other extension of this package change the infrared background too. The functions accept ForwardDiff numbers in the
`CIBModel` and in the cosmology.

The sampling noise of the galaxies, a constant at the multipoles of Planck, has to be added: it depends on which bright sources are masked. Maps are
calibrated for a spectrum ``\nu I_\nu=`` const, so a comparison needs a colour correction for each map: 1.119, 1.097, 1.068, 0.995 at
217, 353, 545 and 857 GHz for Planck and 0.960 at 3000 GHz for IRAS. The functions return the sky itself unless the corrections are given,
`cib_spectra(h; ν = [217, 353, 545, 857], colour = [1.119, 1.097, 1.068, 0.995])`.

## Against Planck

The parameters are the means of table 9 of the Planck paper. Nothing but one amplitude and the 15 noise levels is fitted here:

| | Cosmic.jl | Planck 2013 XXX |
|---|---|---|
| ``\chi^2`` of the 125 bandpowers of table D.2, 217 to 3000 GHz | 122 | |
| ``\nu I_\nu`` at 217, 353, 545, 857, 3000 GHz, nW/m²/sr | 0.074, 0.51, 2.24, 7.3, 12.7 | 0.077 ± 0.003, 0.53 ± 0.02, 2.3 ± 0.1, 7.7 ± 0.2, 13.1 ± 1.0 |

The noise levels come out 1.2 to 1.5 times those of their table 9 between 217 and 857 GHz. They and the one-halo term have nearly the same
shape, and with their levels held fixed the fit is bad.

**The number of subhalos.** It goes back to fig. 8 of Tinker & Wetzel ([arXiv:0909.1325](@cite Tinker:2009mx)), whose eq. 10 is
``dN/d\ln m = 0.13\,x^{-0.7}e^{-9.9x^{2.5}}``. The Core Cosmology Library has 0.30 in its place, which is the same function per ``\log_{10}m``,
integrated over ``\ln m``: 2.3 times more satellites. The figure, drawn per ``\log_{10}m``, passes through ``10^{1.6}`` at
``x=10^{-3}``, as 0.13 per ``\ln m`` does. With `subhalos = 0.30` the data of Planck are fitted better, ``\chi^2=91``, so their
parameters may have been found with it. This has not been settled; `subhalos` is a parameter of the model.

## Against the Core Cosmology Library

CCL 3.3.6 has the same model. With the same linear spectrum, number of subhalos and halo matter, its one-halo, two-halo and lensing spectra agree with these to
0.01 to 0.24 % at 217 to 3000 GHz and ``\ell`` = 100 to 2650. Three choices of CCL have to be changed for this:

- It counts neutrinos as matter of the halos. Here halos are made of cold matter and baryons, as in simulations with massive neutrinos. For 0.06 eV this is
  0.45 % of the matter and 0.4 to 1.5 % of the spectra.
- It takes the amplitude of the mass function from a fitting formula, which at ``z\ge3`` is 2.5 % off the condition that defines it, a mean bias of one.
- It gives all matter below the lowest halo mass the light of the lowest halo, which adds up to 4 % to the two-halo term for the default of ``10^{10}M_\odot``.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["cib.jl"]
Private = false
```
