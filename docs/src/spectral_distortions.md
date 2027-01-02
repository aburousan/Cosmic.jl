# CMB spectral distortions

The CMB is a blackbody to about one part in 10⁴. It is not a *perfect* one, and the
deviations carry information no anisotropy can: they record how much energy was
injected into the photon bath, and *when*.

The story is set by one competition -- how fast photons can be created or shuffled
in energy, versus how fast the universe is expanding.

## The three eras

**Thermalization (z ≳ 2×10⁶).** Double Compton scattering (γ + e → 2γ + e) and
bremsstrahlung create and destroy photons fast enough to restore a perfect
blackbody after any energy release. Distortions here are erased; the universe has
no memory of them. This is why spectral distortions probe no earlier than
z ~ 2×10⁶ -- a hard wall.

**The μ era (5×10⁴ ≲ z ≲ 2×10⁶).** Compton scattering (which conserves photon
number) still redistributes photons in energy efficiently, but photon-*number*-
changing processes have frozen out. Energy injected here brings the photons to a
Bose-Einstein spectrum with a non-zero chemical potential μ -- a *kinetic*
equilibrium that is not a blackbody. The signature is a μ-distortion.

**The y era (z ≲ 5×10⁴).** Compton scattering can no longer fully redistribute
energy. Injected energy leaves the low-frequency photons under-heated and the
high-frequency ones over-heated relative to a blackbody: a y-distortion, the same
spectral shape as the thermal Sunyaev-Zel'dovich effect from galaxy clusters.

Between the two eras is a continuous transition (the "i-type" or residual
distortion), which is what actually distinguishes energy-release *histories* rather
than just totals.

## Green's function method (Chluba 2013)

Because the Boltzmann collision term is linear in small distortions, the distortion
today from an energy-release history dQ/dz is a convolution:

    ΔI(ν) = ∫ dz  G_th(ν, z)  (dQ/dz)/(ργ)

G_th is the *thermalization Green's function*: the spectrum today produced by a
delta-function energy release at redshift z. Chluba computed it once, numerically,
from the full two-photon/Compton/bremsstrahlung problem, and it is what
`Greens.v1.0.3` tabulates. Given G_th, any heating history is a single integral.

A useful and accurate shortcut collapses G_th onto just two numbers via visibility
weights (Chluba 2016):

    μ ≈ 1.401 ∫ dz  𝒥_μ(z) (dQ/dz)/ργ,     𝒥_μ(z) = exp[-(z/z_μ)^{5/2}]
    y ≈ (1/4) ∫ dz  𝒥_y(z) (dQ/dz)/ργ,     𝒥_y(z) = 1 - 𝒥_μ(z)

with z_μ ≈ 1.98×10⁶ (the thermalization redshift). The 1.401 is the standard
μ-to-energy conversion (μ = 1.401 ΔQ/Q_γ in the μ era), and the 1/4 likewise for y.

## Sources of energy release

- **Silk damping of small-scale acoustic modes.** As perturbations on scales that
  enter the horizon before recombination oscillate, photon diffusion erases them,
  and the dissipated energy heats the photon bath. This is a *guaranteed* ΛCDM
  signal, fixed by the primordial power spectrum:

      (dQ/dz)/ργ ≈ ∫ (dk/k) Δ²_ℛ(k) · [d/dz of the damping envelope]

  It probes P(k) at k ~ 10²–10⁴ /Mpc, far smaller scales than the CMB or galaxy
  surveys reach, so a μ measurement is a constraint on inflation.

- **Adiabatic cooling of baryons.** The baryons cool as (1+z)² and draw heat *out*
  of the photons via Compton coupling -- a small negative distortion, the one
  guaranteed signal of the opposite sign. It ends at z ≈ 150, when the gas cools on its own.

- **Particle decay / annihilation, primordial black holes, dark matter.** Any
  exotic energy injection with the right timing shows up here; this is why
  distortions are a clean probe of the dark sector.

## Hot gas in the late universe

The largest distortion comes last. Electrons in groups and clusters of galaxies, and the gas
heated by reionization, scatter the CMB to higher energies:

    y = σ_T/(m_e c) ∫ dt n_e k (T_e − T_γ).

```julia
r = recombination(c; reionization = Reionization(heat = 5.0))
y = late_y_distortion(c, r)                       # (y, halos, gas)
distortion_spectrum(c, r, 150.0; y_late = y.y)
```

`halos` integrates the pressure profile of Battaglia et al. (2012) over the mass function of Tinker et al. (2010),
out to 2.5 virial radii; `gas` uses the temperature the recombination solver returns. With the WMAP9 values of
Hill et al. (2015), arXiv:1507.01583 (Ω_m = 0.282, σ₈ = 0.817), the halos give 1.38×10⁻⁶ and they quote
1.58×10⁻⁶. Holding the amplitude of the mass function at its z = 0 value, 0.368, gives 1.59×10⁻⁶ here. Tinker et al. ask for
a new normalization at each redshift, which is what this code does; without it their fit lies 21% above their
2008 fit to the same simulations at z = 1. The diffuse gas gives 7.7×10⁻⁸ against their 9.8×10⁻⁸ from a different
reionization history. The default Planck cosmology gives y = 1.56×10⁻⁶.

Two parts are missing: gas that shocks between the halos, 9×10⁻⁸ in the simulation of Hill et al., and the relativistic
corrections to the spectrum. The pressure of the gas is a fit to simulations, so the result is only as good as they are.

## Current limits and forecasts

FIRAS (COBE, 1996): |μ| < 9×10⁻⁵, |y| < 1.5×10⁻⁵ (95%). The ΛCDM prediction is
μ ~ 2×10⁻⁸ and y ~ 4×10⁻⁹ -- three to four orders of magnitude below FIRAS, and the
target of proposed spectrometers (PIXIE, and the data files `PIXIE_*.dat` here).

## Deriving μ and y from scratch (the thermalization solver)

Reading Chluba's precomputed `G_th` table is exact but not *derived*. `thermalization.jl`
instead solves the photon Boltzmann equation directly, so μ and y come out of the
physics rather than a file:

    dn(ω₀)/dτ = ∫dω [(ω²/ω₀²)P(ω→ω₀)n(ω)(1+n₀)
                          - P(ω₀→ω)n₀(1+n(ω))]              exact Compton
                + (1/x³) [ 1 - n(e^{x_e} - 1) ] · K(x)          double Compton + bremsstrahlung

with τ the Compton optical depth (dτ = σ_T nₑ c dt) and x = hν/kT_ref, T_ref = T₀(1+z).
Here P is the exact Klein–Nishina kernel folded with the relativistic
Maxwell–Jüttner electron distribution. Its tree trace is generated with FORM and
its cancellation-prone thermal integral with Double64; the installed binary is a
cache of those verified calculations, not external physics data. Pure expansion
leaves x fixed, so only the collision terms move photons. The equation is
linearised around Planck (the distortion is ~1e-8 of the blackbody, so evolving
the full n(x) and subtracting loses every digit) and evolved with a stiff solver.

### Emission coefficients (Chluba & Sunyaev 2012, §2.2.2)

    K_DC = (4α/3π) θ² · g_dc(x,θ)
    I₄^pl   = ∫ x⁴ n_Pl(n_Pl+1) dx = 4π⁴/15 ≈ 25.976

    K_BR = [ α λ_e³ θ^{-7/2} e^{-x} / (2π√(6π)) ] · Σᵢ Zᵢ² Nᵢ g_ff,   λ_e = h/(m_e c)

I₄^pl is the **seed-photon phase space**: double Compton emission is *stimulated* by
the ambient blackbody, so the rate carries a factor of ~26 that the headline formula
K_DC = (4α/3π)θ² does not advertise. `g_dc(x,θ)` is evaluated from the
FORM-derived 2→3 matrix element and cached after positivity, soft-factorization,
and Double64 convergence gates; the common Chluba–Sunyaev polynomial is retained
only as a comparison. Likewise `g_ff` is the thermally averaged exact
Karzas–Latter Coulomb-wave result, not a Born logarithm or unity.

### Four things that each, on their own, destroy the answer

None of them announces itself; each returns a plausible-looking number (or exactly
zero) rather than an error.

1. **The discrete kernel must obey the H theorem.** A pointwise interpolation of
   the redistribution integral can conserve neither photon number nor entropy;
   at low temperature its interpolation error can even reverse the thermal
   energy flow or create growing modes. The production operator uses the
   detailed-balance finite-element weak form. Every exact transition contributes
   a negative-semidefinite rank-one pair exchange at its interpolated sub-cell
   destination. Photon number, the Bose–Einstein null mode, common-temperature
   equilibrium, and non-positive entropy production then hold algebraically;
   grid doubling checks the remaining frequency discretization error.

2. **Compton conserves photon *number*, not *energy*.** It trades energy with the
   electrons. Holding T_e = T_ref dumps the distortion's energy into an infinite
   electron bath -- 100% of it was destroyed at z = 1e6. Electrons have negligible
   heat capacity, so T_e is solved from the exact discrete energy ledger. Compton
   redistribution and DC/BR emission share this same ledger; assigning the
   injected energy independently to both would double count it.

   **This term is what lets the injected y-distortion Comptonize into a Bose-Einstein
   μ. Without it, no μ forms at all.**

3. **Detailed balance must survive tabulation.** Forward and reverse cache entries
   obey the exact thermal relation, Planck is stationary, and a constant
   chemical-potential perturbation is a null mode. These are tested after table
   interpolation, not only on the analytic kernel before caching.

4. **x_c, and where the grid may end.** The linearised emission is
   -K(x)(e^x-1)/x³ · Δn, which goes as **1/x², not 1/x³**, so the critical frequency is
   x_c = √(Λ/κ) ≈ 4e-3 - 9e-3 across the μ era. The grid must end below x_c but not far
   below: the 1/x² stiffness breaks the solver by xmin = 1e-4, while the answer is
   already converged at xmin = 1e-3.

### Checks

**Energy.** What the distorted spectrum carries equals the heat that was put in, to 3 parts in 10⁸.

**The heat of the sound waves.** The usual formula takes the energy of a wave as constant until it is damped. The baryons that move with the light change it:
frequency times conserved action falls as ``(1+R)^{-1/2}`` with ``R=3\rho_b/4\rho_\gamma``. CLASS leaves this out. The heat can also be summed directly
from the photon equations, ``4\dot\kappa\,\langle(3\Theta_1-v_b)^2/3+\frac92\Theta_2^2-\frac12\Theta_2(\Theta^P_0+\Theta^P_2)+\sum_{\ell\ge3}(2\ell+1)\Theta_\ell^2\rangle``,
mode by mode. Ratio of each formula to this sum:

| z | 50000 | 20000 | 10000 | 4000 | 2500 | 1700 | 1200 |
|---|---|---|---|---|---|---|---|
| without baryons (CLASS) | 1.011 | 1.025 | 1.050 | 1.107 | 1.132 | 1.090 | 0.972 |
| with ``(1+R)^{-1/2}`` (the default) | 1.004 | 1.008 | 1.016 | 1.023 | 1.004 | 0.922 | 0.777 |

Around last scattering, below z = 2000, a mode is damped within one oscillation, and both are only estimates. The factor lowers y from 3.375e-9 to 3.114e-9 and μ from 2.092e-8 to 2.082e-8.

**The whole spectrum.** The solver does not use the Green's function of CosmoTherm [Chluba:2013vsa](@cite), which is shipped as `data/Greens_data.dat`, so the two can be
compared as spectra, without any convention for μ and y. Each is the answer to heat released at one moment; a shift of the temperature, which nobody can see, is removed:

| heat released at z | 3×10³ | 10⁴ | 3×10⁴ | 5×10⁴ | 10⁵ | 3×10⁵ |
|---|---|---|---|---|---|---|
| difference, of the signal | 0.3% | 0.2% | 0.1% | 0.1% | 0.3% | 1.0% |

Cosmic.jl calculates how double Compton scattering and bremsstrahlung erase the earliest distortions. The published table of CosmoTherm does not contain this
step, so for the comparison the table, not the result here, is multiplied by the factor ``\exp[-(z/1.98\times10^6)^{5/2}]`` that belongs to it. For the heat released in the
standard universe before z = 1020, where the table begins, the two spectra then agree to **0.05%** between x = 0.5 and 15.

**The amplitudes.** (With the heating of CLASS, to compare.) μ and y are two numbers read off this one spectrum, and there is more than one way to read them, because the heat released at
5×10⁴ < z < 3×10⁵ makes a shape between the two.

| same spectrum, read in two ways | μ | y |
|---|---|---|
| fit of G, Y and M on the whole grid (`thermalization_distortions`) | 1.631e-8 | 3.73e-9 |
| fit in the channels of FIRAS with six more shapes, as CLASS does | 2.086e-8 | 3.33e-9 |
| CLASS 3.3.4 | 2.0921e-8 | 3.3760e-9 |
| `distortion_amplitudes`, the convention and the heating of CLASS | 2.0916e-8 | 3.3754e-9 |

`distortion_amplitudes` agrees with CLASS to 0.02%, and its six amplitudes of the residual signal to 0.4%. Quote μ together with its convention.

Versions up to 0.6.0 had a residual signal that was 47 times too small in `distortion_spectrum` and `firas_chi2`: the eigenvectors in the file of CLASS are unit vectors over its rows,
so the amplitudes are integrals over ``E_k/\Delta\ln z``. μ and y were not affected.

## Photons put into the spectrum

A decaying particle or a dark photon can add photons and not only heat. Heat brings energy alone; photons bring energy and number, and their distortion looks different.
`photons` takes lines, decays into two photons, and any spectrum, next to the usual heat:

```julia
none = (silk = false, cooling = false, nuclear = false)
thermalization_distortions(c, r; photons = PhotonLine(x = 6, z = 3e5, ΔN = 1e-8), sources = none)
thermalization_distortions(c, r; photons = PhotonDecay(E = 100.0, Γ = 1e-9, f = 1e-6), z_start = 1e6, z_end = 3e4)
thermalization_distortions(c, r; photons = PhotonSpectrum((x, z) -> 1e-14 * exp(-x)), z_end = 1e4)
```

Every photon is shared between two frequencies of the grid so that number and energy are both kept. If the line is fully redistributed and no photon is lost,
``\mu = 1.4007\,(\Delta\rho/\rho - \frac43\Delta N/N)``, which is negative below x = 3.60 [Chluba:2015hma](@cite). The solver, which also follows the loss of photons at low
frequencies, gives for ``\Delta N/N = 10^{-8}`` at z = 3×10⁵

| x | 1 | 6 |
|---|---|---|
| μ, solver | -1.360e-8 | 1.255e-8 |
| μ, formula | -1.349e-8 | 1.244e-8 |

The photons of the CMB speed up the decay, by ``1+2/(e^x-1)``; this is included. Photons that would reach the atoms with more than 10.2 eV are refused, because they
ionize, which belongs to [`Injection`](@ref).

## Large distortions

The equations above are for small changes of the spectrum. [`large_distortion`](@ref) solves the full one: scattering with stimulated emission for any
spectrum, photon production, and electrons in balance with the light they see. It also keeps track of what a large release changes elsewhere. The energy of the CMB today
is measured, so before the release the photons were colder; the neutrinos, which got nothing, count for less today, and during nucleosynthesis there were more baryons for each photon.

```julia
pulse(D, z0, w) = z -> D * exp(-log(z / z0)^2 / (2w^2)) / (z * sqrt(2π) * w)
d = large_distortion(c, r; heat = pulse(0.1, 1e6, 0.1))     # a tenth of the energy of the CMB at z = 10⁶
d.T_before, d.N_eff                                         # 0.974, 2.74
bbn_before_release(c, d.released).DH                        # deuterium of that universe
```

A spectrum that is a blackbody at the temperature of the electrons stays as it is to rounding error, the energy today comes out as 1 to 10⁻⁸, and for a small release the
operator is that of the linear solver. The energy and pressure of whatever releases the heat are not included.

## Distortions that differ over the sky

A distortion that is the same everywhere still looks different from place to place. Motion and gravity shift the light, and a hotter, denser region thermalizes, cools
and dilutes at another rate. [`distortion_spectra`](@ref) solves for this with the spectrum on a grid of frequencies, for every wave and every multipole, from z = 4×10⁶ to today:

```julia
s = distortion_spectra(c, r)                   # two minutes with 24 threads
s.μT, s.yT                                     # with the temperature, for s.ℓ = 2:200; also μE, yE, μμ, yy, μy
distortion_spectra(c, r; f_NL = 1)             # the heat of the small waves follows the large ones
```

| ℓ | μT | yT | μT, f_NL = 1 |
|---|---|---|---|
| 2 | -2.81e-18 | 3.11e-18 | -2.43e-17 |
| 10 | -1.23e-19 | 1.36e-19 | -1.17e-18 |
| 100 | -4.65e-21 | 5.34e-21 | 8.89e-21 |

The equations follow from the occupation ``n = n_{\rm Pl} + \Delta\bar n + GΘ + F``, with the mean distortion ``\Delta\bar n``, its rate of change ``S``, ``D = -\partial/\partial\ln x``
and ``F`` of first order in both:

```math
\begin{aligned}
F_0' &= -kF_1 + Φ' D\Delta\bar n + Ψ S + \delta S, \\
F_1' &= \tfrac{k}{3}(F_0 - 2F_2) - \dot κ F_1 + \tfrac13\left[(kΨ + \dot κ v)\,D\Delta\bar n + v\,(D-1)S\right],
\end{aligned}
```

and for higher multipoles and polarization those of the temperature. ``\delta S`` is the change of scattering, photon production and heat from place to place. Each kind of heat changes in
its own way:

| heat | changes with |
|---|---|
| sound waves, nuclear decays | the age of the region |
| decay of dark matter, `heat` | density of dark matter over that of light |
| annihilation | the same, with the density squared |
| baryons that cool faster than the light | number of baryons, and how fast they are compressed |

The spectrum is compared with a blackbody at the temperature that the light has in the end. Against any other temperature, a hotter blackbody would count as a distortion.

What checks it:
- A wave longer than the horizon only puts a region ahead in time. The monopole then has to be ``(D\Delta\bar n - S)\,δ_b/3``, and is, to 10⁻³.
- Heat at z = 5×10⁶ ends as a hotter blackbody and leaves no μ and no y on the sky.
- The response to a hotter place agrees with the full collision term of [`large_distortion`](@ref) to 0.5% with 256 frequencies. The error falls as the square of their spacing, and the function
  extrapolates from two grids.
- The temperature, carried through the same equations, gives the spectrum of [`cmb_spectra`](@ref) to 10⁻⁶.
- With f_NL, the μ that the sound waves leave follows the large waves. Put by hand on the surface of last scattering and correlated with the temperature of [`cmb_spectra`](@ref), it gives
  the same μT, to 1% at ℓ = 2 and 0.2% at ℓ = 10. The short formula of the Sachs-Wolfe effect, ``-\frac{12}{25} f_{\rm NL}\,μ\,\frac{2πA_s}{ℓ(ℓ+1)}``, is 13% too large at ℓ = 2 and
  more at higher ℓ.

Four things are not in it. All spectra contain what follows the large waves. The small waves also leave different amounts of heat in neighbouring places by chance, which adds to
`μμ`, `yy` and `μy` but not to the correlations with T and E. Light of different temperatures mixes into a y of order ``Θ^2``, which is of second order in the fluctuations and larger than `yy` here, but has no correlation with T if
the fluctuations are Gaussian. Hot gas in halos makes a much larger y later, see [`late_y_distortion`](@ref). And inside the horizon the heat of the sound waves is taken to follow
the local age, which is exact for long waves only.

## Design note: modified gravity

Every layer reaches the expansion history only through `H_Mpc`, `E`, `ℋ`, and the
species densities, and the thermal/distortion layers reach it only through those
plus `n_e` and `R_baryon`. Nothing hard-codes the Friedmann equation or GR
Poisson law inline. A modified-gravity model therefore enters at two well-defined
seams: (i) a species (or a modified `E`) for the background, and (ii) the
metric-potential closure in `perturbations.jl` (the μ_MG, Σ_MG functions relating
Φ, Ψ to the matter). The thermalization and background-derived quantities recover
their ΛCDM values automatically once those seams are set to GR -- a property to be
tested when the MG layer is added.
