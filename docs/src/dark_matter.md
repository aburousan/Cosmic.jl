```@meta
CurrentModule = Cosmic
```

# Where the dark matter comes from

These functions calculate how much of a particle the early universe leaves behind. The result goes into [`cosmology`](@ref) as `Ω_c`, or is compared with it.
Decaying, warm and scattering dark matter act on the later universe; see [Background & species](background.md), [Neutrinos](neutrinos.md) and [Thermal history](thermal_history.md).

## Particles that annihilate

`relic_density` integrates the freeze-out of an annihilating particle with ``g_*(T)``, and `thermal_cross_section` gives the cross section that makes it all the
dark matter. They agree with the tables of Saikawa & Shirai [Saikawa:2018rcs](@cite) to 0.13%.

## Axions

An axion is a field that starts at some angle ``\theta`` and stays there as long as the universe expands faster than the field can roll. Later it swings about
zero, and the swinging field is cold dark matter. `axion_density` solves

```math
\ddot\theta + 3H\dot\theta + m_a^2(T)\,\sin\theta = 0
```

in the plasma of the Standard Model, from the time of ``m_a = 10^{-3}H`` until the number of axions is conserved. Nothing is expanded in ``\theta``, and there is no
estimate of a temperature at which the swinging begins.

```julia
c = cosmology()
axion_density(c; m_a = 28e-6, θ = 2.155)                                 # Ω_a h² of the QCD axion, m_a in eV
axion_density(c; m_a = 1e-18, θ = 1.0, f_a = 1e16, mass = :constant)     # an axion-like particle
axion_isocurvature(c; m_a = 1e-6, θ = 0.3, H_inf = 1e8)                  # its fluctuations from inflation
```

The mass of the QCD axion depends on temperature through the [`topological_susceptibility`](@ref):

| T | source |
|---|---|
| below 120 MeV | chiral perturbation theory [GrillidiCortona:2015jxo](@cite), with the value at T = 0 of [Gorghetto:2018ocs](@cite) |
| 140 MeV to 3 GeV | lattice QCD [Borsanyi:2016ksw](@cite), with its errors through `nσ` |
| above 3 GeV | the power law of dilute instantons, ``\chi\propto T^{-8.16}`` |

Borsanyi et al. find that an axion of 28(2) μeV is all of the dark matter if the angle took every value, which they describe by θ = 2.155. Here the same input gives
Ω_a h² = 0.125, and the dark matter of Planck is 0.119.

If the symmetry broke after inflation, `axion_density_after_inflation` averages over the angles. Axions from strings and domain walls come on top and need a simulation of the
field; they are not included.

### Axions so light that they do not gather

Below about 10⁻²⁰ eV the wavelength of an axion is as large as galaxies, and such a field cannot fall into small halos. `Ω_axion` and `m_axion` put it into the universe:

```julia
c = cosmology(Ω_axion = 0.05, Ω_c = 0.2107, m_axion = 1e-25)
P = matter_power_spectrum(c, recombination(c))
```

The field equation is solved for the background and for the perturbations until the field swings a hundred times faster than the universe expands. From there on both are
averages over the swings: a fluid without pressure, whose waves have the exact beat frequency ``\sqrt{m^2+k^2/a^2}-m``. Averaging three times later
changes the matter spectrum by 0.05% at most for 5% of the critical density in axions, and by 0.1% for 20%. Together with decaying dark matter, or with dark energy from a potential, all histories are solved in turn until they agree on one
expansion. In modified gravity the pressure of
the field enters the equation of the scalar. The Einstein equation that the solver does not use then holds to 10⁻⁵, and a wrong sign or a missing term in that pressure breaks it at 10⁻³ to 10⁻². This is
for axions that are still followed as a field today, or that were averaged before gravity changed. In between, the scalar of gravity swings together with the axion, which the average does not contain, and the result
could be wrong by 1%: this case is refused. An axion below about 10⁻³² eV has not started to swing yet and acts as dark energy; for a potential ``m^2φ^2/2`` the result is that of
`V_scf`, which takes another route, to one part in 10⁸.

The suppression of the matter spectrum compared with axionCAMB [Hlozek:2014lca](@cite), for 5% of the critical density in axions. axionCAMB counts axions below 10⁻²⁵ eV
not as matter, so those rows are the spectrum of baryons and cold dark matter.

| mass (eV) | k (1/Mpc) | Cosmic.jl | axionCAMB |
|---|---|---|---|
| 10⁻²⁸ | 0.0050 | 0.9650 | 0.9747 |
|  | 0.035 | 0.3338 | 0.3462 |
|  | 0.65 | 0.1849 | 0.1909 |
| 10⁻²⁶ | 0.035 | 0.9760 | 0.9822 |
|  | 0.092 | 0.6851 | 0.7099 |
|  | 0.65 | 0.1869 | 0.1874 |
| 10⁻²⁴ | 0.25 | 0.9906 | 0.9924 |
|  | 0.65 | 0.7412 | 0.7559 |
|  | 1.7 | 0.3568 | 0.3571 |

axionCAMB changes to the fluid already at m = 3H. To see which of the two is right, the same universe was solved a third time, with separate equations in the synchronous
gauge that follow every swing of the field until today and take no average:

| mass (eV) | k (1/Mpc) | every swing | Cosmic.jl | axionCAMB |
|---|---|---|---|---|
| 10⁻²⁸ | 0.0050 | 0.9644 | 0.9643 | 0.9747 |
|  | 0.035 | 0.3330 | 0.3331 | 0.3462 |
|  | 0.65 | 0.1851 | 0.1849 | 0.1909 |
| 10⁻²⁶ | 0.035 | 0.9756 | 0.9757 | 0.9822 |
|  | 0.092 | 0.6881 | 0.6885 | 0.7099 |
|  | 0.65 | 0.1870 | 0.1870 | 0.1874 |

(Here k is exactly the number given; the rows of the first table are at the nearest k of a grid.) [Liu:2024yne](@citet) study the errors that the early change makes in the spectra of axionCAMB.
For heavier axions, of 10⁻²³ to 10⁻²¹ eV, that are all of the dark matter, they too find that it gives slightly too much power.

### Fluctuations

An axion that exists during inflation has fluctuations of its own. They are not in step with those of the light, and the CMB shows no sign of them, which is a strong limit on the
expansion rate during inflation. `axion_isocurvature` gives their power, which goes into the spectra together with the ordinary ones:

```julia
A = axion_isocurvature(c; m_a = 1e-6, θ = 0.3, H_inf = 1e8)          # 1.85e-10
r = recombination(c)
cmb_spectra(c, r, PrimordialMatrix([:adiabatic, :cdi]; amp = [c.A_s 0; 0 A], tilt = [c.n_s 1; 1 1]))
```

For this example ``C_2^{TT}`` rises by 14% and ``C_{220}^{TT}`` by 0.2%.

## Sterile neutrinos

A neutrino that feels only gravity can still be made from the ordinary ones, if it mixes with them a little. [`sterile_neutrinos`](@ref) follows its spectrum from 10 GeV to 10 MeV.
The collisions of the ordinary neutrinos are integrated with Fermi statistics for leptons, quarks and pions, and the plasma changes the mixing:

```julia
o = sterile_neutrinos(c; m = 7.1, sin2_2θ = 8e-12, flavor = :μ, asymmetry = 9e-5)        # keV
o.Ωh2                                                                                     # 0.1110
u = cosmology(; o.cosmology_args..., Ω_c = Ω_c(c) - o.cosmology_args.Ω_wdm)               # its own spectrum, not a thermal one
P = matter_power_spectrum(u, recombination(u); kmax = 60.0)                               # 0.57 of cold dark matter at k = 10/Mpc
```

Without a lepton asymmetry the yield is far too small for a mixing this weak: ``Ωh^2 = 0.0005``. With an asymmetry the mixing passes through a resonance
at each momentum, and the asymmetry is used up; the result has 3.3×10⁻⁵ per entropy left.

The resonance is narrower than the distance between momenta on any practical grid. It is therefore integrated analytically over each cell and time step, and 512 momenta are enough: 2048 of them with
four times as many steps change ``Ωh^2`` by less than 10⁻⁴.

This is where the result differs from a published one. For m = 7.115 keV, sin²2θ = 8×10⁻¹² and the same initial asymmetry, the example that comes with the code of Venumadhav et al.
[Venumadhav:2015pla](@cite) has ``Ωh^2 = 0.119``, and this function gives 0.171. Two tests tell why:

* **Collision rates.** Those of that code are up to 40% lower or 30% higher than the ones here, but this hardly matters. At a narrow resonance the rate cancels, and only the speed at which the resonance is
  crossed remains. With the published rates this function still gives 0.171, and rates three times smaller or ten times larger give 0.170 and 0.172. Without an asymmetry the yield is proportional to the rate.
* **Momenta.** A second solver, which takes each momentum as a sharp value as that code does and averages nothing, depends on their number:

| momenta | steps | ``Ωh^2``, rates of this package | ``Ωh^2``, published rates |
|---|---|---|---|
| 500 | 4000 | 0.127 | 0.141 |
| 1000 | 16000 | 0.142 | 0.142 |
| 2000 | 16000 | 0.152 | 0.155 |
| 4000 | 32000 | 0.162 | 0.158 |
| 8000 | 64000 | 0.172 | 0.165 |
| 16000 | 128000 | 0.171 | |

The published example uses 1000, for which this simple solver gives 0.142 and not 0.119, so the number of momenta is not the whole difference. The published code itself was not run.

The quarks are the uncertain part. `qcd = :free` and `:none` are the two extremes, and change ``Ωh^2`` by -1.3% and +2.8% for an asymmetry of 10⁻⁴.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["freeze_out.jl", "axions.jl", "sterile.jl"]
Private = false
```
