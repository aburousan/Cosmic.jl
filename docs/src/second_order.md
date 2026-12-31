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
[Pettinari's thesis](https://arxiv.org/abs/1405.2280). There is no tight-coupling, streaming or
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

The electron density has its own perturbation, computed with the hydrogen model of the
background recombination, following
[Senatore, Tassev & Zaldarriaga](https://arxiv.org/abs/0812.3652).

The observed temperature is

- the second-order sources along unperturbed paths, in the variable ``\ln(1+\Delta)`` of
  [Huang & Vernizzi](https://arxiv.org/abs/1212.3573),
- **time delay**: ``\Phi+\Psi`` along the way moves the points of emission along the ray,
- **lensing**: it also moves them across the ray, and turns the direction of emission.

The last two are products of first-order fields and are computed without the Born-type shortcut
of a single source plane: every source, early ISW included, is displaced by the potentials in
front of it. `delay` is on in [`fisher_fNL`](@ref) by default, `lensing` is off, because it is
usually treated as a separate signal.

At second order the temperature needs a definition, because scattering distorts the spectrum. Here it is
the bolometric one: ``\Delta T/T`` is the change of the fourth root of the total brightness, and E belongs to the
matrix ``\Theta_{ab}`` whose fourth power ``(1+\Theta)^4`` is the polarized brightness
([Fidler et al.](https://arxiv.org/abs/1401.3296), section 3.2). A region that looks hotter by ``\Delta T/T`` then has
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
  the solver reproduce it. This is a test in `test/runtests.jl`.
* **Response of ``C_\ell``.** Including time delay, the change of ``C_\ell`` caused by such a mode
  must be the shift of the observer's time plus the tilt. The two sides agree to better than 0.01 in
  ``\delta C_\ell/C_\ell`` for ``50\le\ell\le490``. The straight paths and the delay are up to 2.8 in size
  separately and largely cancel, for example ``1.734-1.892=-0.158`` at ``\ell=100``, where the exact
  answer is ``-0.158``.
* **Squeezed triangles.** For ``\ell_1\ll\ell_2,\ell_3`` the long mode rescales angles and temperatures, and the bispectrum is
  known from the power spectrum ([Lewis](https://arxiv.org/abs/1204.5018)). A fit of
  ``a\,C_{\ell_1}^{TT}\,2C_\ell + b\,C^{T\zeta}_{\ell_1}\,\mathrm d(\ell^2C_\ell)/(\ell\,\mathrm d\ell)`` to
  ``b_{\ell_1\ell\ell}`` for ``100\le\ell\le1900`` gives ``a=1.05, 1.07, 1.09`` and ``b=0.99, 0.99, 1.00`` for ``\ell_1=4,6,10``,
  where the formula has ``a=b=1`` up to corrections that grow with ``\ell_1``. This includes the displacement of the sources by the time
  delay. Without it ``a`` is 2.0, so the straight-path bispectrum alone does not have the right limit, as
  [Huang & Vernizzi](https://arxiv.org/abs/1311.6105) also found. TEE follows the same formula to about 0.01 of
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
  | Pettinari's thesis ([arXiv:1405.2280](https://arxiv.org/abs/1405.2280), eq. 6.85) | 0.51 | 0.47 |
  | *Straight paths, with vectors and tensors* | | |
  | Cosmic.jl | 0.53 | 0.46 |
  | Pettinari's thesis | 0.44 | 0.50 |
  | *Time delay and lensing of the sources, without the products with the observed sky* | | |
  | Cosmic.jl | 0.74 | 0.47 |
  | Cosmic.jl, time delay only | 0.71 | 0.47 |
  | Huang & Vernizzi ([arXiv:1311.6105](https://arxiv.org/abs/1311.6105)) | 0.73 | |
  | *Complete time delay* | | |
  | Cosmic.jl | 0.64 | 0.44 |

  Huang & Vernizzi integrate the displacement of the photon path by parts. One part displaces the sources. The other
  is a potential times the derivative of the observed temperature, which they treat as lensing or
  neglect as a small time delay. The third block is this split, applied to the bispectrum computed here with
  parameters close to theirs. Neglecting the product changes the bias by 0.07. An earlier paper by the same authors
  ([arXiv:1212.3573](https://arxiv.org/abs/1212.3573)) gave 0.82, without any displacement and without the
  late second-order effects; they later attributed a difference of 10 % mainly to its binning.

  Vectors and tensors change the bias by less than 0.001 here and by 0.07 in the thesis, which gives its
  non-scalar part an accuracy of 10 %. The separation into helicities is not the same, because products of two
  first-order fields are taken on the sky here and then contain all of them, but this does not affect the total.
  The later paper of the same group ([arXiv:1406.2981](https://arxiv.org/abs/1406.2981)) gives 3 % of the signal
  for the non-scalar modes.
* **Polarization.** [arXiv:1406.2981](https://arxiv.org/abs/1406.2981) gives the bispectra of T and E for ``\ell_{\max}=3000``
  without noise, with reionization and straight paths. With its parameters (scalar second-order modes here), and with the
  lensed spectra in the Gaussian covariance, as in the paper, or the unlensed ones:

  | ``\ell_{\max}=3000`` | T | E | T and E | signal to noise, T and E |
  |---|---|---|---|---|
  | Cosmic.jl, lensed spectra in the covariance | 1.18 | 1.48 | 1.46 | 3.5 |
  | arXiv:1406.2981 | 1.33 | 1.50 | 1.51 | 3.8 |
  | Cosmic.jl, unlensed spectra | 1.21 | 1.51 | 1.43 | 3.6 |
  | SONG v1.0-beta3, scalar modes, unlensed spectra | 1.23 | 1.55 | | |

  The time delay is not in these numbers, nor is the lensing variance, the non-Gaussian part of the covariance that comes from
  lensing; the paper finds that it lowers the bias to 0.95, 0.61 and 0.66. T and E together agree with the paper to 3 %, E alone
  to 2 %. T is 11 % below the printed number. The public version of SONG, run for this comparison, does not give the
  printed number for T either but a value within 2 % of the one here. What differed in the published run is not known.
  For ``\ell_{\max}=2000`` the three precision files that come with SONG give 0.550, 0.576 and 0.552 for T, in order of increasing
  resolution. They cut the line-of-sight sources at multipoles 6, 8 and 10. With sources up to 17 and first- and second-order hierarchies
  to match, the 5 % file gives 0.529 in place of 0.576, and the value here is 0.535. Finer hierarchies alone leave 0.576 as it is. The cut acts on the shortest scales: ``a`` in the
  fit to squeezed triangles above, which should not depend on ``\ell``, falls to 0.66 at ``\ell>1400`` with it and is
  0.94 without it, against 1.04 here.
* **The first SONG paper.** [arXiv:1302.0832](https://arxiv.org/abs/1302.0832), table 1, has 0.50 for the bias in T at ``\ell_{\max}=2000``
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

Flat space, adiabatic initial conditions, photons, baryons, cold dark matter, neutrinos with or without mass,
and a cosmological constant; anything else is refused.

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
