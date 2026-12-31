# Cosmic

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://aburousan.github.io/Cosmic.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://aburousan.github.io/Cosmic.jl/dev/)
[![Build Status](https://github.com/aburousan/Cosmic.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/aburousan/Cosmic.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/aburousan/Cosmic.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/aburousan/Cosmic.jl)

[Cosmic](https://github.com/aburousan/Cosmic.jl) is a cosmology library in pure Julia,
following Baumann's *Cosmology* and Dodelson & Schmidt's *Modern Cosmology*.
It grew out of a cosmology course at the Indian Association for the Cultivation of Science. For a brief overview see [this](https://rousan.netlify.app/pages/physics/courses/cosmology/main_page)

## The idea

A cosmology is a **list of species**, each of which knows only its own ρ(a):

```julia
E(a)² = Σ_s ρ_s(a) / ρ_c0
```

Everything above that — the expansion rate, every distance, the thermal history —
is generic in the composition. Adding a new component costs one method, not a new
struct in every file. That is what lets massive neutrinos, arbitrary dark energy,
and extra relativistic relics coexist without special-casing.

## Installation

Requires Julia 1.12 or newer (tested on 1.12.6 and 1.13.6).

```
pkg> add https://github.com/aburousan/Cosmic.jl
```

## Usage

```julia
using Cosmic

c = cosmology()                      # Planck 2018 ΛCDM
age(c)                               # 13.787 Gyr
luminosity_distance(c, 1.0)          # Mpc
z_equality(c)                        # 3389

# Things a fixed Ω_m/Ω_r/Ω_Λ struct cannot express:
cosmology(m_ν = [0.1, 0.1, 0.1])     # degenerate massive neutrinos
cosmology(w0 = -0.9, wa = -0.3)      # CPL dark energy
cosmology(w_func = a -> -1 + 0.1*(1-a)^2)   # arbitrary w(a)
cosmology(Ω_k = 0.01)                # open universe

# Thermal history
r = recombination(c)
x_e(r, 1100.0)                       # free-electron fraction
z_star(r)                            # 1089.8  — last scattering
r_drag(r)                            # 147.2 Mpc — the BAO standard ruler
```

## Physics

| Layer | Contents |
|---|---|
| `constants.jl` | CODATA constants; internal Mpc / c=1 unit system |
| `species.jl` | γ, massless ν, **massive ν** (full Fermi-Dirac phase-space integral), CDM, baryons, curvature, dark energy with arbitrary w(a) |
| `background.jl` | E(a), conformal time, all distances with correct curvature, ages |
| `bbn.jl` | Big Bang nucleosynthesis: 63-reaction / 12-nuclide network, n↔p weak rates derived from the Born integral with Coulomb + radiative + finite-mass + thermal-QED corrections, Monte-Carlo error propagation (`bbn_mc`). Y_p and D/H are **solved for**, not read from a table |
| `neutrino_decoupling.jl`, `neutrino_qke.jl` | Neutrino decoupling momentum by momentum with flavour oscillations and the complete two-body collision term; N_eff, the ν spectra for BBN and structure formation. Also reads FortEPiaNO output |
| `hyrec.jl` | Hydrogen recombination at HyRec-2020 accuracy: effective four-level atom from tabulated multilevel rates, SWIFT radiative-transfer correction |
| `thermodynamics.jl` | Recombination (HyRec-2020 hydrogen and RECFAST 1.5 helium; `hydrogen = :recfast` for RECFAST throughout), exotic energy injection (DM annihilation/decay), dark matter–baryon scattering, x_e, τ, visibility, sound horizon |
| `nuclear_deposition.jl` | Post-BBN ³H beta-decay and ⁷Be recombination/electron-capture histories sourced by the solved nuclear abundances; electromagnetic energy only, with neutrino energy excluded |
| `perturbations.jl` | Einstein-Boltzmann hierarchy in conformal Newtonian gauge: photon polarization, free-streaming massless neutrinos, and the momentum-resolved massive-ν hierarchy |
| `gauges.jl` | Transformations to synchronous / comoving / uniform-density / spatially-flat gauges; gauge invariants ℛ, ζ, Bardeen potentials |
| `observables.jl` | Transfer functions, P(k), σ₈, growth D(z) and f(z) |
| `halos.jl` | Press–Schechter, Sheth–Tormen and Tinker mass functions, late-time y-distortion of the hot gas, free-streaming and acoustic scales, minimal halo mass |
| `kinetic_decoupling.jl` | Cutoff of cold dark matter from the Fokker–Planck equation in the Standard Model plasma, joined to P(k) |
| `freeze_out.jl` | Thermal relic density with g_*(T) |
| `distance_data.jl` | BAO and supernova likelihoods for the DESI and Pantheon+ files (data not shipped) |
| `vectors.jl` | Primordial vector modes: TT, EE, BB, TE in flat space, with massive neutrinos |
| `cmb.jl`, `lensing.jl`, `tensors.jl` | C_ℓ by line-of-sight integration (Seljak & Zaldarriaga), lensed spectra, primordial tensors; projection on a GPU through a package extension |
| `second_order.jl`, `second_order_neutrinos.jl`, `second_order_solver.jl` | Second-order Einstein–Boltzmann system without tight-coupling or fluid approximations, with massive neutrinos at every momentum; intrinsic CMB bispectrum of T and E from scalars, vectors and tensors with time delay and lensing, and its bias on local f_NL |
| `planck.jl` | Planck 2018 likelihoods: `plik_lite` TT/TE/EE and low-ℓ TT, EE (data not shipped) |
| `sigw_plasma.jl` | Kernel of induced gravitational waves in the Standard Model plasma: QCD equation of state, neutrino damping |
| `gstar.jl` | g_*(T) of the Standard Model: calculated below 10 MeV from the solved neutrino decoupling, tabulated above with the lattice QCD equation of state |
| `distortions.jl` | CMB spectral distortions μ, y, and the residual (r-type) signal, by the exact Green's-function / PCA method (Chluba & Jeong 2014) |
| `thermalization.jl` | μ and y **derived from scratch**: solves the photon Boltzmann equation with the exact Klein–Nishina ⊗ Maxwell–Jüttner redistribution kernel, exact double Compton, and exact free–free Gaunt factors — no Green's-function table |

The CMB source function is decomposed into its four physical terms — Sachs-Wolfe,
integrated Sachs-Wolfe, Doppler, and the polarization quadrupole — each with a
weight you can set to zero to see what it contributes:

```julia
cmb_spectra(c, r; dop = 0.0)   # what the spectrum looks like with no Doppler term
```

The perturbation equations as implemented — including a derivation of the adiabatic
initial conditions, so they can be checked rather than taken on faith — are written
out in [`docs/src/perturbation_equations.md`](docs/src/perturbation_equations.md).

Massive neutrinos are integrated over the real Fermi-Dirac distribution rather than
interpolated between a⁻⁴ and a⁻³ power laws. As a check, the code reproduces the
standard Ω_ν h² = Σm_ν / 93.14 eV relation to 0.1% without that number appearing
anywhere in it.

Helium recombination follows RECFAST 1.5, and `recombination(c; hydrogen = :recfast)`, the default of
CAMB, does so for hydrogen too, including the corrections calibrated against the
multi-level-atom codes: a retuned hydrogen fudge factor and a double-Gaussian
correction to the Lyman-α escape rate (matched to HyRec and CosmoRec), and for
helium a Sobolev escape probability, H I continuum opacity (Switzer & Hirata 2008),
and the 2³P₁ → 1¹S₀ intercombination channel. Adding
`fudge_H = 1.14, gaussian_H = false, sobolev_He = false, triplets = false`
recovers the 1999 RECFAST, which makes the size of each correction easy to see.

The default `hydrogen = :hyrec` replaces the fudged three-level hydrogen atom
with HyRec-2020's model: an effective four-level atom whose recombination
coefficients α_2s(T_M, T_R), α_2p(T_M, T_R) come from the full l-resolved multilevel
calculation (tabulated in `data/hyrec/`), photoionization by detailed balance, and
the SWIFT fitted correction for the Lyman-α radiative transfer. It reproduces the
HyRec−RECFAST shift CLASS sees (Δz_star = −0.03 here vs −0.025 in CLASS).

`recombination(c; injection = Injection(p_ann = ...))` adds exotic energy injection —
dark-matter annihilation and/or decay heating and ionizing the gas, in CLASS's
parameterisation with Chen–Kamionkowski channel splitting. The extra ionization
floor after freeze-out and the corresponding τ shift are how the CMB constrains
⟨σv⟩/m_DM; the deposition enters the x_e, T_b equations and, through them,
everything downstream.

## Validation

**Against CAMB 1.6.5 and CLASS 3.3.4**, both run at high accuracy with the same cosmology
(flat, massless neutrinos, Y_p = 0.2454, z_reio = 7.67) and the same recombination model. Not a table of round numbers, these are
live code outputs:

| Quantity | Cosmic | reference | diff |
|---|---|---|---|
| Age | 13.80376600 Gyr | 13.80376598 (CLASS) | 2e-9 |
| z_eq | 3388.3696 | 3388.3641 (CLASS) | 0.00016% |
| z_* | 1089.7965 | 1089.7965 (CAMB) | 4e-8 |
| z_drag | 1059.960 | 1059.992 (CAMB) | 0.003% |
| r_s(z_drag) | 147.2328 Mpc | 147.2296 (CAMB) | 0.002% |
| 100 θ_* | 1.0397288 | 1.0397268 (CAMB) | 0.0002% |
| σ₈ | 0.822079 | 0.822089 (CAMB) | 0.001% |
| P(k), 1e-3 < k < 5 /Mpc, z = 0 and 2, massless or massive ν | | CAMB | **≤ 0.003%** |
| P(k), HMcode-2020 | | CAMB | ≤ 0.07% |
| suppression by baryons, `logT_AGN` = 7.6 to 8.0, z ≤ 2, k ≤ 10 /Mpc | | CAMB | ≤ 0.1% |
| φφ lensed by HMcode, 20 ≤ ℓ ≤ 3000 | | CAMB | ≤ 0.2% |
| Planck 2018 `plik_lite` χ², 613 band powers, with RECFAST and Σm_ν = 0.06 eV | 587.32 | 587.02 (CLASS), 587.72 (CAMB) | 0.3, 0.4 |

Largest difference of the scalar spectra:

| | TT | EE | φφ | lensed TT | lensed EE | lensed BB |
|---|---|---|---|---|---|---|
| CAMB, 2 ≤ ℓ < 30 | 0.07% | 0.10% | 0.04% | 0.07% | 0.10% | 0.04% |
| CAMB, 30 ≤ ℓ ≤ 2000 | 0.02% | 0.03% | 0.03% | 0.02% | 0.03% | 0.08% |
| CLASS, 2 ≤ ℓ < 30 | 0.01% | 0.07% | | 0.01% | 0.07% | |
| CLASS, 30 ≤ ℓ ≤ 2000 | 0.02% | 0.03% | 0.07% | 0.02% | 0.03% | |

The lensed CAMB spectra come from a run carried to ℓ = 5000, because lensing takes power from beyond the
last multipole; with ℓ_max = 2500 CAMB's own BB is 4% low at the end. The differences are as large as
those between CAMB and CLASS.

Massive neutrinos and `w0`, `wa` give the same picture. For a dark energy that is not a cosmological
constant CAMB and CLASS use the PPF description by default and Cosmic the fluid equations; that
changes TT by 0.3% at ℓ = 3. With the fluid in CAMB as well the difference is 0.06%.

The linear P(k) of CLASS differs from Cosmic by up to 0.06%, and by 0.09% with massive neutrinos; CAMB and
CLASS differ by the same amounts. Halofit agrees with CLASS to 0.02%. CAMB's own halofit differs from both by up to 0.3% at z = 0.

The perturbation layer is separately checked against limits it cannot fake:

- The superhorizon potential in radiation domination reproduces the analytic
  Φ = (1 + 2f_ν/5)/(3/2 + 2f_ν/5) to four digits.
- Φ drops by **9/10** across matter-radiation equality — the canonical test of a
  Boltzmann hierarchy, which fails if the photon, neutrino or metric equations
  have a sign error anywhere.
- The Poisson equation k²Φ = -(3/2)H₀²Ω_m δ_m/a holds sub-horizon.
- P(k) turns over at k_eq = a_eq H(a_eq), predicted independently by the background.

### Curved geometry and tensors

A non-flat model never falls back to flat Bessel functions, at any wavenumber.
The radial functions are the true hyperspherical ones (Frobenius series near the
origin, Miller/forward recurrence away from it), scalars live at k² = q² − K and
tensors at k² = q² − 3K, and a closed universe gets its actual discrete eigenmode
sum with the exact weight q√K/k² — not a quadrature pretending the spectrum is
continuous. CLASS switches to rescaled flat Bessels above ν = 4000 as a precision
option; there is deliberately no such branch here.

Largest differences, for Ω_k = ±0.02:

| | reference | 2 ≤ ℓ < 10 | 10 ≤ ℓ |
|---|---|---|---|
| open TT, EE (ℓ ≤ 2500) | CLASS | 0.07% | 0.08% |
| closed TT, EE (ℓ ≤ 2500) | CLASS | 0.07% | 0.09% |
| flat tensor TT, EE, BB (ℓ ≤ 500) | CAMB | 0.6% | 0.12% |
| flat tensor TT, EE, BB (ℓ ≤ 500) | CLASS | 0.26% | 0.17% |
| open tensor TT, EE, BB (ℓ ≤ 500) | CAMB | 0.2% | 0.2% |
| closed tensor TT, EE, BB (ℓ ≤ 500) | CAMB | 0.45% | 0.35% |

In curved space CLASS 3.3.4 differs from CAMB and from Cosmic by 1% in the tensor E and B modes at ℓ < 8 for
Ω_k = 0.02. It evolves one polarization hierarchy for tensors, which is exact in flat space only
([Pitrou, Pereira & Lesgourgues](https://arxiv.org/abs/2005.12119)); Cosmic did the same up to version 0.5 and then
agreed with it. The full hierarchies of Θ, E and B are used now, and the error of the short one grows to 5% for Ω_k = 0.1.
CLASS also keeps only five photon multipoles for tensors by default. The flat numbers above are with
`l_max_g_ten = 40`; with its default the difference reaches 2% in EE.

### CMB lensing

`lensed_cmb_spectra(c, rec)` returns the lensed TT/TE/EE/BB and, alongside them,
the lensing-potential spectrum C_ℓ^φφ and the ISW–lensing cross C_ℓ^Tφ — all
from one scalar mode sweep. The potential is the line-of-sight integral of the
Weyl potential φ+ψ against the geometric lensing kernel; the lensed spectra come
from the full-sky correlation-function method of Challinor & Lewis (2005), the
same algorithm as CLASS's `lensing.c` — the deflection variance σ²(β) is kept
inside the exponential (not expanded in C_ℓ^φφ), which is what makes the lensed
B-modes and the smoothed damping tail come out right.

Two things need their own resolution and are easy to get wrong. C_ℓ^φφ at high ℓ draws on much
larger k than the temperature transfer does, because the kernel reaches small distances. And lensing
couples multipoles that are far apart, so the unlensed spectra are carried `dl_buffer` = 3000 beyond
`lmax`; without it BB is several percent low near the end. Both are set automatically.

Two comparison traps are worth recording, because each cost real time and each
produces numbers that *look* like physics bugs. Low-ℓ C_ℓ takes large
contributions from k ≫ ℓ/η₀ — 35% of TT at ℓ = 20, and a factor of ~9 for tensor
EE/BB, whose radial functions tend to −j_ℓ/2 and j_ℓ′/2 at large argument instead
of decaying — so reference runs must be matched in *absolute* k_max, not in ℓ
range; CLASS and CAMB tie k_max to ℓ_max and an isolated low-ℓ_max reference run
is silently under-converged. And the tensor transfer oscillates in k with period
2π/η₀, so a grid coarser than ~40 points per cycle aliases EE and BB against each
other by several percent. The `tensor_cmb_spectra` defaults encode both lessons.

Run the suite with `] test Cosmic` — offline, no plotting.

### Errors worth knowing about

Each was caught only by comparing against CAMB or CLASS, and each is the kind that
produces a *plausible* answer rather than an obviously broken one:

- **Gauge.** The matter power spectrum is conventionally the comoving-gauge δ_m, not
  the Newtonian-gauge one. They agree deep inside the horizon and diverge badly
  outside it: using the wrong one is **72% wrong at k = 5e-4 /Mpc** while looking
  fine at k ≳ 0.01. See [`δ_matter_comoving`](src/perturbations.jl).
- **The Doppler sign** in the line-of-sight source. With it flipped, the acoustic
  *peaks* still land in the right places — they are set by geometry — but the
  troughs, which the Doppler term fills, come out up to 4× too deep. The spectrum
  looks like a CMB spectrum and is wrong.
- **The baryon sound speed.** c_s² = k_B T_b/(μ m_H c²)·(1 − ⅓ dlnT_b/dlna). Two things
  are easy to miss: the mean molecular weight μ = (1+4f_He)/(1+f_He+x_e) ≈ 0.59 before
  recombination (not 1), and the bracket equals 4/3 only while T_b ∝ 1/a — after thermal
  decoupling the gas cools as 1/a² and it becomes 5/3. Getting either wrong misplaces
  the baryon Jeans scale and costs ~1% in P(k) at k ≳ 1.
- **Hierarchy truncation.** ℓ_max = 12 for the photons is a common textbook choice and it
  leaves a **2% error in P(k) at k = 1/Mpc** — power reflected off the top of the truncated
  hierarchy leaks back down into the low multipoles that source the metric. The upper part of
  each hierarchy here absorbs what reaches it, which leaves P(k) within 0.003% of CAMB.
- **k-sampling.** The BAO wiggles are periodic in *linear* k with period 2π/r_s ≈ 0.04 /Mpc,
  so a log grid that resolves the turnover at k_eq gives 2–3 points per wiggle by k ~ 0.2 and
  the interpolated P(k) comes out visibly kinked. `bao_k_grid` follows CLASS: 10 points per
  decade in general, 70 inside the BAO window.

## Status

Complete and CAMB/CLASS-validated: species composition, background, recombination,
reionization, the Boltzmann hierarchy (including the momentum-resolved massive-ν
hierarchy), P(k), scalar CMB C_ℓ (TT/EE/TE), tensor C_ℓ (TT/TE/EE/BB), CMB lensing
(C_ℓ^φφ, C_ℓ^Tφ, and the lensed TT/TE/EE/BB), and gauge transformations — in flat,
open, and closed geometry, with exact hyperspherical radial functions everywhere
K ≠ 0.

Spectral distortions μ, y (and the residual r-type signal) use the **exact**
Green's-function / PCA method of Chluba & Jeong (2014): the branching between
distortion types comes from Chluba's thermalization Green's function G_th(x,z)
(shipped in `data/`, computed by CosmoTherm from the full Compton + double-Compton
+ bremsstrahlung problem), and the Silk-damping heating rate reproduces CLASS's
integrand exactly. Validated against a live CLASS 3.3.4 run
(`sd_branching_approx = exact`, FIRAS detector) on the same cosmology:

| | Cosmic | CLASS | |
|---|---|---|---|
| μ | 2.0916e-8 | 2.0921e-8 | 0.02% |
| y | 3.3753e-9 | 3.3760e-9 | 0.02% |
| k_D(z) | — | matches r_d to <0.5% | |

The near-unobservable temperature shift g is UV-sensitive and reproduced only
roughly (it needs CLASS's separate high-z WKB module); it is a monopole absorbed
into T_CMB. `distortion_spectrum` returns the full ΔI(ν); `firas_chi2` scores it
against COBE/FIRAS.

### μ and y derived from first principles

`thermalization.jl` does not read the Green's function at all — it *solves* the photon
Boltzmann equation (exact Klein–Nishina redistribution, double Compton, and
bremsstrahlung, linearised around Planck and stiff-integrated in ln(1+z)) and
projects the evolved spectrum. The Compton trace is generated with FORM; its
thermal Maxwell–Jüttner integral is evaluated in Double64 and cached only after
detailed-balance, conservation, H-theorem, node-doubling, and Kompaneets-limit
gates:

```julia
c = cosmology(m_ν = Float64[])
thermalization_distortions(c, recombination(c); sources = (nuclear = false,))
# (μ = 1.63e-8, y = 3.73e-9, Δρ_ρ = 2.77e-8)   visibility-split convention
```

(`nuclear = false` drops the ³H/⁷Be trace-decay heating so the source list matches
what CLASS integrates; it is on by default.)

The evolved spectrum is one physical Δn(x); μ and y depend on which estimator
reads it. Both, at nx = 512, against their proper references:

| same spectrum, read as | μ | y | reference | agreement |
|---|---|---|---|---|
| visibility split (Chluba 2013) | 1.631e-8 | 3.730e-9 | 1.647e-8, 3.657e-9 | 1.0%, 2.0% |
| FIRAS-band PCA (CLASS's) | 2.086e-8 | 3.326e-9 | 2.0921e-8, 3.3760e-9 | 0.3%, 1.5% |

The PCA readoff converges as the frequency grid refines — μ/CLASS =
1.035, 1.006, 0.999, 0.997 at nx = 64, 128, 256, 512 — and swapping the exact
kernel in for the Kompaneets operator moved the converged closure by ~0.1%: the
exact treatment is physics-neutral where it should be and removes the
approximation everywhere else.

Energy is conserved to machine precision and photon number to 1e-16. The
double-Compton matrix element is independently FORM-derived and soft-factorization
gated (I₄ = ∫x⁴n_Pl(1+n_Pl)dx = 4π⁴/15 is the Bose stimulated-emission factor).

> **On the μ vs CLASS discrepancy (resolved — convention, not physics).** An earlier
> version of this file argued CLASS's `FIRAS_branching_ratios.dat` was unphysical because
> its J_μ exceeds the 1.401 photon-number ceiling. That argument was wrong: the ceiling
> only binds when the decomposition has no temperature-shift component, and CLASS's has
> one (negative), with which the file conserves energy exactly. The ~17% gap itself is
> real but is bookkeeping: μ depends on how a distortion is split between a chemical
> potential and a temperature shift. Much of ΛCDM's dissipation lands at z ≈ 5×10⁴–3×10⁵
> where the spectrum is genuinely between the μ and y shapes; the visibility split books
> that signal as y and residuals, the FIRAS-band PCA fit books more of it as μ against a
> negative ΔT. The ΔI(ν) is identical either way. This is closed by experiment, not
> assertion — reading the same evolved spectrum with CLASS's own estimator reproduces
> CLASS to 0.3%, and the check is pinned in the test suite. μ alone is not an observable:
> quote it only together with its convention.

See [`docs/src/spectral_distortions.md`](docs/src/spectral_distortions.md) for the
four bugs that each, on their own, silently zero out the answer.

## Big Bang nucleosynthesis

Y_He is not an input. `cosmology(Yp = :bbn)` solves the nuclear network for it:

```julia
b = bbn(ω_b = 0.02242, N_eff = 3.044)
b.Y_p     # 0.24569   helium mass fraction
b.DH      # 2.44e-5   deuterium (PRIMAT chain; rates = :parthenope gives 2.50e-5)
```

The n↔p weak rates are *derived* — a single Born integral over the electron momentum
(Pitrou et al., Phys. Rep. 754 (2018), eqs 77–78, 81), with the zero-temperature
Coulomb (Fermi function) and resummed Sirlin radiative corrections. G_F, V_ud and g_A
never appear: the overall constant is fixed by the measured neutron lifetime, since
that is exactly what τ_n measures.

The network is 63 reactions among 12 nuclides (through ⁶Li, ⁸Li, ⁷Be, ⁸B, ⁶He;
`network = :small` runs the 12-reaction core alone). Nuclear cross-sections *are*
measured — nobody computes ⁴He photodisintegration from QCD — so the forward rates
are a tabulated compilation: **PRIMAT throughout, by default**. One chain, one
provenance; `rates = :parthenope` swaps the 12 core reactions for PArthENoPE 3.0's
post-LUNA fits. The tables are verified as far as theory permits: the three
deuterium-burning rates are recomputed in the test suite by Gamow integration of the
published LUNA-era S-factors (they match to 0.1%, cross-checked independently in the
Wolfram engine), and all 63 reverse-rate coefficient sets are re-derived from AME
masses and ground-state spins by `detailed_balance` (they match to 0.5%, and one
transcription error in an upstream reaction label was caught exactly this way). The
tabulated 1σ envelopes are not decoration either: `bbn_mc` propagates them, redrawing
every rate lognormally plus τ_n within its error, and returns the abundance
distributions.

Against both sBBN tables CLASS ships (τ_n = 878.4 s in all three codes):

| ω_b | ΔN_eff | Cosmic | PRIMAT | diff | PArthENoPE | diff |
|---|---|---|---|---|---|---|
| 0.0224 | −1 | 0.23112 | 0.23127 | −0.06% | 0.23087 | +0.11% |
| 0.0200 | 0 | 0.24459 | 0.24457 | +0.01% | 0.24422 | +0.15% |
| 0.0224 | 0 | 0.24568 | 0.24567 | +0.01% | 0.24531 | +0.15% |
| 0.0240 | 0 | 0.24634 | 0.24633 | +0.00% | 0.24597 | +0.15% |
| 0.0224 | +1 | 0.25828 | 0.25816 | +0.05% | 0.25782 | +0.18% |

Within 0.06% of the PRIMAT table at every point (0.01% for ΔN_eff = 0) — the correct
comparison, since the default chain *is* PRIMAT's — while the two reference codes
disagree with each other by 0.15% at identical inputs.

The sharpest check is against PRyMordial run here on the same inputs with the same
compilation, which isolates the network solver itself from every data choice:

| | Cosmic (`rates=:primat`) | PRyMordial | diff |
|---|---|---|---|
| Y_p | 0.245692 | 0.245612 | +0.03% |
| D/H | 2.4387e-5 | 2.4365e-5 | +0.09% |
| ³He/H | 1.0310e-5 | 1.0384e-5 | −0.7% |
| ⁷Li/H | 5.489e-10 | 5.493e-10 | −0.07% |

With `rates = :parthenope` the same network gives D/H = 2.5029e-5 against PArthENoPE's
own published 2.51e-5 at these inputs (Pisanti et al 2021, eq. 16): −0.3%. The 2.6% D/H
and 13% ⁷Li/H moves between the two configurations are the genuine spread between the
compilations — mostly d(p,γ)³He and the d+d channels for deuterium, ³He(α,γ)⁷Be and the
⁷Be destruction rates for lithium (swapping just those four moves ⁷Li/H from 4.75e-10 to
5.37e-10 with Y_p and D/H untouched). Quoting any abundance without naming the rate
compilation is meaningless at this precision.

Fiducial abundances (ω_b = 0.02242, default chain), with the errors of all 63 rates and τ_n
propagated by `bbn_mc` (500 draws):

| | value | 68% range of the draws |
|---|---|---|
| Y_p | 0.24569 | 0.24559 – 0.24579 |
| D/H | 2.439e-5 | 2.412e-5 – 2.464e-5 |
| ³He/H | 1.031e-5 | 1.019e-5 – 1.044e-5 |
| ⁷Li/H | 5.49e-10 | 5.18e-10 – 5.63e-10 |

The value is the network at the central rates. The ⁷Li/H draws are skewed, with a long tail to
low values, so their mean (5.34e-10) lies below it.

⁷Li/H is about three times what is seen in old, metal-poor stars. Every standard BBN code finds
this. It is the lithium problem, an open question in physics and not an error of the network.

How the Y_p residual changed as each piece of physics was added during development, against
the PRIMAT table that CLASS ships:

| | Y_p − table |
|---|---|
| Born rate only | −1.66% |
| + Coulomb (Fermi function) + resummed Sirlin radiative | −0.34% |
| + finite nucleon mass (Fokker-Planck, Pitrou §III.G) | +0.18% |
| + non-instantaneous ν decoupling *(then a ramp; now the solved history)* | +0.013% |
| + finite-temperature plasma QED (Brown & Sawyer) | +0.020% |
| + solved decoupling history everywhere: T_νe in the weak rates, a(T_γ) as the clock, n_b/m̄ | −0.08% |
| + one consistent rate compilation (PRIMAT chain) | −0.035% |
| + QED interaction energy in the expansion rate of the network | −0.066% |
| + spline instead of straight-line reading of the tabulated rates and clock | −0.060% |
| + ν decoupling solved momentum by momentum with oscillations, distorted ν_e spectrum in the weak rates | **+0.006%** |

The finite-temperature correction is computed, not read: `bbn_thermal.jl` does the four
integrals (thermal-photon exchange, differenced bremsstrahlung, thermal mass shift,
e–e scattering) with deterministic Gauss–Legendre quadrature. PRIMAT and PRyMordial ship
precomputed tables and use adaptive/Monte-Carlo integration — but a table is a *cache*,
not a new physical input. Cosmic's cache (`data/bbn/thermal_qed.dat`) is generated by
`generate_thermal_cache()` from the same Brown–Sawyer integrands. The photon and
bremsstrahlung pieces have an infrared cancellation and kinematic thresholds, so the
production result is the Richardson limit `2L(256)-L(128)`.

Three things about this calculation fail *silently*, and all three did:

- **N_eff is not constant during nucleosynthesis.** 3.044 is a *late-time* number: the
  excess over 3 is energy handed to the neutrinos *by* e± annihilation, because decoupling
  is not quite complete when the positrons go. Before the annihilation that transfer has
  not happened and there are exactly three species at T_ν = T_γ. Using 3.044 throughout
  overstates ρ_ν by 1.5%, hence H by 0.36%, hence — through T_freeze ∝ H^{1/3} and
  n/p = e^{−Q/T} — **Y_p by 0.18%**. It survives every other correction and looks like
  nothing.
- **Starting the network at T9 = 10.** That is where the rate tables begin, but Γ/H ≈ 1.6
  there — the weak interactions are *already freezing out*, so imposing weak equilibrium
  as an initial condition forces n/p low, and every missing neutron is two missing helium
  nucleons. It costs 7% of Y_p. The fix is the same split PRIMAT makes: run n↔p alone from
  T9 = 100 (where Γ/H ≈ 900 and equilibrium is genuinely exact) and hand over at T9 = 10.
- **Normalising a corrected rate with an uncorrected phase-space factor.** The naive argument
  says the QED corrections cancel — K = 1/(τ_n·C·λ₀) against Γ = K·C·Λ — and they would, if C
  were constant. It is not: the Coulomb factor F(b) → 2πα/b diverges for *slow* electrons,
  which is the free-decay regime, while the thermal rates at T ~ 1 MeV sit at b → 1 where
  F → 1.02. So the normalisation is enhanced more than the rates it normalises. Getting this
  wrong is worth 1.7% of Y_p, in the direction that looks like "close enough".

## N_eff, derived

`N_eff = 3.044` was the last hardcoded number in the code, and it is not a free
parameter — it is a prediction. `neff()` computes it.

It exceeds 3 for two reasons, and both are calculated rather than assumed. Neutrinos do
not decouple *quite* instantaneously, so when e± annihilate a little of their entropy
leaks into the neutrinos instead of all of it going to the photons; and the e±γ plasma is
not an ideal gas, so the amount of entropy that has to be dumped is not the free-field one.

PRIMAT reads the neutrino history from precomputed NEVO tables, and PRyMordial ships the
collision rates of NUDEC_BSM. Here the quantum kinetic equation is solved: every momentum of the
three-flavour density matrix, with oscillations in vacuum and matter, and all two-body collisions
with electrons, positrons and other neutrinos.

| | without oscillations | with oscillations |
|---|---|---|
| Cosmic, parameters of Froustey et al. | 3.0433 | 3.0439 |
| Froustey, Pitrou & Volpe 2020 | 3.0434 | 3.0440 |
| Cosmic, default parameters | | **3.04393** |
| Bennett et al. 2020 | 3.04341 | 3.04398 |

| ingredient | how | check |
|---|---|---|
| QED plasma pressure | closed form: Frenkel–Galitskii–Migdal at O(e²), Blaizot ring at O(e³) | **0.03%** vs PRIMAT's table, 0.005–40 MeV |
| collision kernels | exact integrals over the exchanged momentum | 1e-7 vs the D functions in appendix A of Bennett et al. |
| collision term | full matrix structure and Pauli blocking | equilibrium is stationary to 1e-14; energy conserved to 1e-6 |

```julia
qke = standard_qke_history()               # the shipped solution, used by bbn() and g_star_ρ()
qke_neff(qke)                              # 3.04393
ν1 = qke_distribution(qke, 1; basis=:mass)
h = neutrino_decoupling(Δm²31 = -2.45e-3)  # inverted ordering; about a minute on many cores
bbn(ω_b = 0.02242, qke_history = h)
```

## Not done yet

The known limits:

- **Vector modes** at first order are for flat space.
- **Second order** is for flat space, adiabatic initial conditions and a cosmological constant.
- **GPU**: the projection of flat spectra (scalar and tensor) and the kernel of induced gravitational waves.
  The Boltzmann hierarchies are solved on CPU threads.
- **Late y-distortion**: gas that shocks between halos (about 5% of the total) and relativistic corrections.
- **Neutrino decoupling with a lepton asymmetry.** The solution assumes none. BBN with ξ_ν ≠ 0 applies its
  spectral distortions to the degenerate spectra.
- **QED corrections to the weak rates of neutrino decoupling.** Two calculations put them at +0.0001
  ([Jackson & Laine](https://arxiv.org/abs/2412.03958), massless electrons) and −0.00003 or less
  ([Drewes et al.](https://arxiv.org/abs/2402.18481)) in N_eff.

## Contributing

Open an issue or pull request on [GitHub](https://github.com/aburousan/Cosmic.jl).
New features should come with tests and a bumped minor version.
