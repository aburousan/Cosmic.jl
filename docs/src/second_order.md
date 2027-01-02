```@meta
CurrentModule = Cosmic
```

# Second order and the intrinsic bispectrum

Gravity and scattering are non-linear, so the CMB is slightly non-Gaussian even when the
primordial perturbation is exactly Gaussian. Cosmic.jl solves the Einstein–Boltzmann equations to
second order and computes the bispectrum that results.

```julia
c   = cosmology(; h = 0.6777, Ω_b = 0.0483, Ω_c = 0.2589, N_eff = 3.04, m_ν = [0.0, 0.0, 0.0])
rec = recombination(c; reionization = no_reionization)

s = second_order_evolution(c, rec, 0.05, 0.04, 0.03)      # one triangle k₁, k₂, k in 1/Mpc
s.Φ, s.I, s.E, s.b0                                       # against s.τ

b = intrinsic_bispectrum(c, rec; ℓmax = 500)              # start Julia with several threads
reduced_bispectrum(b, 10, 200, 200)
fisher_fNL(b)                                             # bias of a local f_NL measurement
fisher_fNL(b; lensing = true)                             # with lensing by the late potentials
```

## What is solved

Every quantity is expanded as ``X = \bar X + X^{(1)} + X^{(2)}/2``. A second-order mode
``\mathbf k = \mathbf k_1 + \mathbf k_2`` obeys the linear equations of a first-order mode with a
source quadratic in the first-order solutions. The metric (scalars, vectors and tensors), photon
intensity and polarization, neutrinos, baryons, cold dark matter and the free electrons are
evolved together from the radiation era to today. The equations are those of
[Pettinari's thesis](@cite Pettinari:2013ieg). There is no tight-coupling, streaming or
fluid approximation: the implicit solver is stable without them.

Massive neutrinos are not in the thesis. Their distribution ``f = \bar f + F + G/2`` is followed at
fixed comoving momentum ``q``. With ``v = q/\epsilon``, ``D = q\,\partial_q``, ``d = D\bar f`` and
``\partial_n`` the gradient along the momentum, a geodesic of the perturbed metric gives

```math
\begin{aligned}
F' + v\,\partial_n F &= -d\,(\Phi' - \partial_n\Psi/v),\\
G' + v\,\partial_n G &= -d\left(\Phi^{(2)\prime} - \partial_n\Psi^{(2)}/v
  - [\omega_n' + \mathcal H(1-v^2)\,\omega_n]/v - \gamma_{nn}'\right)\\
 &\quad - 2\left[v(\Phi+\Psi)\,\partial_n F + (\Phi' - \partial_n\Psi/v)\,DF
  - \nabla(\Psi/v + v\Phi)\cdot\nabla_{\!n} F + d\,(2\Phi\Phi' - (\Phi-\Psi)\,\partial_n\Psi/v)\right],
\end{aligned}
```

that is time delay, redshift, lensing and the non-linear redshift. Every momentum node has its own
hierarchy (`nq` nodes for each mass), and so has the slope ``DF``, which is integrated and not
differenced between nodes.

Dark energy with ``w(a) \neq -1`` is the scalar field that has this ``w(a)``, with sound speed 1. With ``N^2 = 1+2\Psi``, ``B^2 = 1-2\Phi`` and ``P = \phi' B^3/N``
its equations contain no time derivative of the metric,

```math
\phi' = \frac{N}{B^3}P,\qquad P' + 2\mathcal H P = \nabla\cdot(NB\,\nabla\phi) - a^2NB^3\,\frac{dU}{d\phi},
```

and are expanded to second order. The potential ``U`` is not needed: its first three derivatives along the background follow from ``w(a)`` and the expansion rate. For ``w < -1`` the
kinetic term has the other sign. The Einstein equation that the solver does not use then holds to ``10^{-9}`` for waves of the size of the horizon, where the field matters most. A wrong
factor in any one of the products that were tried raises this to between ``10^{-3}`` and ``10^{-1}``.

The primordial waves need not be adiabatic. `second_order_evolution(c, rec, k₁, k₂, k; ic = (:adiabatic, :cdi))` follows the product of an adiabatic wave and a wave
in the cold dark matter alone, and `:bi` stands for the baryons. In the early universe the matter of such a region is ``\rho_X\propto\rho_\gamma^{3/4}(1+S_X)``, and it does not
gravitate yet.

`intrinsic_bispectrum(c, rec; ic = (adiabatic = 1, cdi = 0.3))` gives the bispectrum when the matter entropy is 0.3 times the curvature everywhere, as curvaton models have it, and `ic = :cdi` that of
entropy alone. A product of two mixed waves is the sum of the products of their parts to ``10^{-9}``.

The electron density has its own perturbation, computed with the hydrogen model of the
background recombination, following
[Senatore, Tassev & Zaldarriaga](@cite Senatore:2008vi).

The observed temperature is

- the second-order sources along unperturbed paths, in the variable ``\ln(1+\Delta)`` of
  [Huang & Vernizzi](@cite Huang:2012ub),
- **time delay**: ``\Phi+\Psi`` along the way moves the points of emission along the ray,
- **lensing**: it also moves them across the ray, and turns the direction of emission.

The last two are products of first-order fields and are computed without the Born-type shortcut
of a single source plane: every source, early ISW included, is displaced by the potentials in
front of it. `delay` is on in [`fisher_fNL`](@ref) by default, `lensing` is off, because it is
usually treated as a separate signal.

At second order the temperature needs a definition, because scattering distorts the spectrum. Here it is
the bolometric one: ``\Delta T/T`` is the change of the fourth root of the total brightness, and E belongs to the
matrix ``\Theta_{ab}`` whose fourth power ``(1+\Theta)^4`` is the polarized brightness
([Fidler et al.](@cite Fidler:2014oda), section 3.2). A region that looks hotter by ``\Delta T/T`` then has
its T and E patterns enhanced by the same factor. Versions 0.4.0 and 0.4.1 used brightness units for E and
temperature units for T; their bispectra and ``f_{\rm NL}`` with E must be recomputed.

Time delay is often neglected. Here it matters for consistency: the response of ``C_\ell`` to a very
long mode, for which the answer is known exactly, comes out right only when the delay is included
(see the checks below). For a cosmology close to the one above and ``\ell_{\max}=500`` it moves the bias on local
``f_{\rm NL}`` from about ``-0.27`` to ``-0.10``.

## Projection

The kernels depend on three wavenumbers and an angle. They are expanded in Legendre polynomials
of ``\hat{\mathbf k}_1\cdot\hat{\mathbf k}_3``, which separates the legs, and the remaining angular
algebra is done with 3j symbols. Only real triangles are evaluated and no flat-sky or squeezed
limit is used.

## Checks

* **Long modes.** A mode much longer than the horizon is a change of coordinates, so the
  second-order solution is a combination of derivatives of the first-order one. All variables of
  the solver reproduce it. This is a test in `test/second_order.jl`.
* **Long isocurvature modes.** A long wave in the dark matter or the baryons is a universe with more of them at the same photon temperature, so the second-order solution
  is known from first-order runs in two other universes. Through recombination all variables agree, the potentials to about ``10^{-4}``. This is a test as well. The start values are the leading order
  in ``\rho_m/\rho_r``. Starting ten times earlier changes the potentials today by less than ``10^{-7}``.
* **Response of ``C_\ell``.** Including time delay, the change of ``C_\ell`` caused by such a mode
  must be the shift of the observer's time plus the tilt. The two sides agree to better than 0.01 in
  ``\delta C_\ell/C_\ell`` for ``50\le\ell\le490``. The straight paths and the delay are up to 2.8 in size
  separately and largely cancel, for example ``1.734-1.892=-0.158`` at ``\ell=100``, where the exact
  answer is ``-0.158``.
* **Squeezed triangles.** For ``\ell_1\ll\ell_2,\ell_3`` the long mode rescales angles and temperatures, and the bispectrum is
  known from the power spectrum ([Lewis](@cite Lewis:2012tc)). A fit of
  ``a\,C_{\ell_1}^{TT}\,2C_\ell + b\,C^{T\zeta}_{\ell_1}\,\mathrm d(\ell^2C_\ell)/(\ell\,\mathrm d\ell)`` to
  ``b_{\ell_1\ell\ell}`` for ``100\le\ell\le1900`` gives ``a=1.05, 1.07, 1.09`` and ``b=0.99, 0.99, 1.00`` for ``\ell_1=4,6,10``,
  where the formula has ``a=b=1`` up to corrections that grow with ``\ell_1``. This includes the displacement of the sources by the time
  delay. Without it ``a`` is 2.0, so the straight-path bispectrum alone does not have the right limit, as
  [Huang & Vernizzi](@cite Huang:2013qua) also found. TEE follows the same formula to about 0.01 of
  the local shape with ``f_{\rm NL}=5`` for ``\ell\le200``, and to 0.03 up to 280.
* **Momentum constraint.** It is not used by the solver and holds to
  ``2\times10^{-5}`` for the triangle of the tests.
* **Massive neutrinos.** Three neutrinos of ``10^{-6}`` eV give the massless solution to ``10^{-7}`` for scalars,
  vectors and tensors. For three of 0.3 eV the long-mode test holds for their density, momentum and
  stress as well, and the momentum constraint is violated by ``3\times10^{-4}`` with 14 nodes and by
  ``2\times10^{-5}`` with 60.
* **SONG.** For ``(k_1,k_2,k) = (0.05, 0.04, 0.03)``/Mpc all fluid variables agree to 3–4 digits when SONG uses
  its Poisson equation (`phi_equation_song = P`). Its default equation violates the momentum
  constraint by up to 5 %.
* **CAMB, local shape.** The primordial local bispectrum agrees with CAMB 1.6.5 to 0.2 % for the
  triples ``(6,\ell,\ell+\Delta)``, ``\Delta=0,2,4``, from ``\ell=6`` to 1950.
* **CAMB, lensing.** The lensing part reduces to ``C_\ell^{T\phi}C_{\ell'}`` to a few parts in
  ``10^4`` when the lens is much larger than the lensed structure. CAMB puts the lensed
  ``C_\ell`` into this formula, which is a higher-order effect; here they are the unlensed ones. The two
  differ by 6 % at ``\ell=1900`` for this reason. At ``\ell<20`` the result is up to 10 % below the formula.
* **Published bispectra.** For ``\ell_{\max}=2000``, temperature only, without lensing. The runs here have no reionization,
  whose uniform damping of the high multipoles drops out of both numbers.

  | | bias on local ``f_{\rm NL}`` | signal to noise |
  |---|---|---|
  | *Straight paths, scalar second-order modes* | | |
  | Cosmic.jl | 0.53 | 0.46 |
  | Pettinari's thesis ([arXiv:1405.2280](@cite Pettinari:2013ieg), eq. 6.85) | 0.51 | 0.47 |
  | *Straight paths, with vectors and tensors* | | |
  | Cosmic.jl | 0.53 | 0.46 |
  | Pettinari's thesis | 0.44 | 0.50 |
  | *Time delay and lensing of the sources, without the products with the observed sky* | | |
  | Cosmic.jl | 0.74 | 0.47 |
  | Cosmic.jl, time delay only | 0.71 | 0.47 |
  | Huang & Vernizzi ([arXiv:1311.6105](@cite Huang:2013qua)) | 0.73 | |
  | *Complete time delay* | | |
  | Cosmic.jl | 0.64 | 0.44 |

  Huang & Vernizzi integrate the displacement of the photon path by parts. One part displaces the sources. The other
  is a potential times the derivative of the observed temperature, which they treat as lensing or
  neglect as a small time delay. The third block is this split, applied to the bispectrum computed here with
  parameters close to theirs. Neglecting the product changes the bias by 0.07. An earlier paper by the same authors
  ([arXiv:1212.3573](@cite Huang:2012ub)) gave 0.82, without any displacement and without the
  late second-order effects; they later attributed a difference of 10 % mainly to its binning.

  The fall from 0.51 to 0.44 in the thesis, where vectors and tensors are added, most likely comes from a sign. With the
  parameters of the thesis the public version of SONG (v1.0-beta3, 5 % precision file, sources of recombination only) gives

  | ``\ell_{\max}=2000`` | bias | signal to noise |
  |---|---|---|
  | SONG, scalars | 0.541 | 0.484 |
  | SONG, with vectors and tensors | 0.484 | 0.511 |
  | SONG, the same with the sign of the vectors reversed | 0.565 | 0.463 |

  The formula of the thesis, eq. 6.36, is right: for a product of two fields, whose bispectrum is known without helicities, it returns
  the known value exactly (checked with exact arithmetic for five triples of multipoles). It has the factor ``i^{L_1+\ell_2+L_3}``. `bispectra2.c` has
  ``i^{\ell_3+L_3-\ell_1-L_1}`` in its place, and since ``\ell_1+L_1+m`` is even this differs by ``(-1)^m``, apart from a phase that does not depend on
  ``m``. With the factor of the code the same product comes out wrong, and with one more ``(-1)^m`` it is exact. So the vectors enter with the wrong sign. The code behind the thesis itself is not public, and the thesis gives its non-scalar part
  an accuracy of 10 %. In the same version the integrated Sachs-Wolfe term of the tensors in `perturbations2.c` sits in a branch that is never reached.

  "Scalars" does not mean the same in the two codes. SONG cuts the products of first-order fields at a
  multipole ``L`` and splits them into helicities. Here they are taken on the sky, which includes every ``L`` and ``m``, so the number hardly changes when
  the rest of the vectors and tensors is added. Treated as in SONG, with ``L\le8``, they give 0.185 for ``\ell_{\max}=1000`` with scalars, 0.224 with vectors and
  0.206 with tensors; the complete products give 0.204.
* **Polarization.** [arXiv:1406.2981](@cite Pettinari:2014iha) gives the bispectra of T and E for ``\ell_{\max}=3000``
  without noise, with reionization and straight paths. With its parameters (scalar second-order modes here), and with the
  lensed spectra in the Gaussian covariance, as in the paper, or the unlensed ones:

  | ``\ell_{\max}=3000`` | T | E | T and E | signal to noise, T and E |
  |---|---|---|---|---|
  | *Lensed spectra in the covariance* | | | | |
  | Cosmic.jl | 1.18 | 1.48 | 1.39 | 3.5 |
  | SONG of June 2014, 10 % file, scalar modes | | | 1.29 | 3.4 |
  | SONG of June 2014, 5 % file, scalar modes | | | 1.45 | 3.5 |
  | arXiv:1406.2981 | 1.33 | 1.50 | 1.51 | 3.8 |
  | *With the lensing variance* | | | | |
  | Cosmic.jl | 0.82 | 0.59 | 0.54 | 2.63 |
  | SONG of June 2014, 10 % file, scalar modes | | | 0.49 | 2.64 |
  | SONG of June 2014, 5 % file, scalar modes | | | 0.60 | 2.72 |
  | arXiv:1406.2981 | 0.95 | 0.61 | 0.66 | 2.7 |
  | *Unlensed spectra* | | | | |
  | Cosmic.jl | 1.23 | 1.51 | 1.44 | 3.7 |
  | SONG of June 2014, 10 % file, scalar modes | 1.21 | | | |
  | SONG v1.0-beta3, scalar modes | 1.23 | 1.55 | | |

  The time delay is not in these numbers. The lensing variance is the non-Gaussian part of the covariance that comes from lensing
  ([arXiv:1101.2234](@cite Lewis:2011fk), section 5). The rows of SONG were run for this comparison with the parameters of the paper and the two
  finest precision files of the public code of June 2014, the month of the paper. Its result still moves with the resolution: from 1.29 to 1.45, and from 0.49 to 0.60 with lensing variance.
  The finer run is 4 and 9 % below the printed 1.51 and 0.66, and Cosmic.jl, which lies between the two runs, 8 and 18 %. The signal to noise of the finer run agrees with the one here
  to 1 % without and to 3 % with lensing variance.
  For ``\ell_{\max}=2000`` the three precision files that come with SONG give 0.550, 0.576 and 0.552 for T, in order of increasing
  resolution. They cut the line-of-sight sources at multipoles 6, 8 and 10. With sources up to 17 and first- and second-order hierarchies
  to match, the 5 % file gives 0.529 in place of 0.576, and the value here is 0.535. Finer hierarchies alone leave 0.576 as it is. The cut acts on the shortest scales: ``a`` in the
  fit to squeezed triangles above, which should not depend on ``\ell``, falls to 0.66 at ``\ell>1400`` with it and is
  0.94 without it, against 1.04 here.
* **The first SONG paper.** [arXiv:1302.0832](@cite Pettinari:2013he), table 1, has 0.50 for the bias in T at ``\ell_{\max}=2000``
  with WMAP7 parameters, without lensing and time delay, and signal to noise 0.47 for the bispectrum and 0.24 for the local shape. With the
  same parameters and the scalar sources of recombination, 0.53, 0.45 and 0.243 here.
* **Convergence.** For ``\ell_{\max}=2000`` the biases are 0.535 in T, 0.342 in E and 0.556 in T and E. A grid of wavenumbers
  finer by 1.4 changes them by ``10^{-4}``, and twice as many multipoles by 0.002 or less. All settings refined at once
  give 0.535, 0.341 and 0.555. For ``\ell_{\max}=300``, refining the default grid of wavenumbers by 1.5 changes the bias on
  local ``f_{\rm NL}`` by less than ``4\times10^{-4}`` in T, E and TE. Halving the time step or the spacing of the
  first-order grid, or raising the number of source multipoles or the angular resolution, changes it by ``3\times10^{-4}`` or less.
* **Symmetry.** Nothing imposes that the two first-order legs can be exchanged. The norm of the
  antisymmetric part is a measure of the numerical error.

## Limits

Flat space, adiabatic and matter isocurvature initial conditions, photons, baryons, cold dark matter, neutrinos with or without mass,
and dark energy with any ``w(a)`` on one side of -1; anything else is refused. That includes warm dark matter: the equations of the massive neutrinos
hold for it, but the numerical error of their second order grows as the particles become slow, and is of the size of the result above about 100 eV.

The polarized spectra and the scattering during reionization are included. Reionization is a given
function of time in the background, and its perturbation follows [`Reionization`](@ref): regions differ
in age, and dense regions are ionized earlier by a scale-dependent bias. Its default was measured in published
simulations; the galaxies themselves are not modelled.

The gas exchanges heat with the CMB during reionization, and [`Reionization`](@ref) takes the heating by
ultraviolet light as a parameter. Both matter only for the pressure of the baryons at ``z < 10`` and very small scales.

## API

```@docs
second_order_evolution
intrinsic_bispectrum
IntrinsicBispectrum
reduced_bispectrum
fisher_fNL
multipole_nodes
```
