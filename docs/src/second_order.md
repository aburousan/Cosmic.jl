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
* **Momentum constraint.** It is not used by the solver and holds to
  ``10^{-5}`` for the triangle of the tests.
* **SONG.** For ``(k_1,k_2,k) = (0.05, 0.04, 0.03)``/Mpc all fluid variables agree to 3–4 digits when SONG uses
  its Poisson equation (`phi_equation_song = P`). Its default equation violates the momentum
  constraint by up to 5 %.
* **CAMB, local shape.** The primordial local bispectrum agrees with CAMB 1.6.5 to 0.2 % for the
  triples ``(6,\ell,\ell+\Delta)``, ``\Delta=0,2,4``, from ``\ell=6`` to 1950.
* **CAMB, lensing.** The lensing part reduces to ``C_\ell^{T\phi}C_{\ell'}`` to a few parts in
  ``10^4`` when the lens is much larger than the lensed structure. CAMB puts the lensed
  ``C_\ell`` into this formula, which is a higher-order effect; here they are the unlensed ones. The two
  differ by 6 % at ``\ell=1900`` for this reason. At ``\ell<20`` the result is up to 10 % below the formula.
* **Published bispectra.** For ``\ell_{\max}=2000``, straight paths and WMAP7 parameters (those of
  Huang & Vernizzi; Pettinari et al. use slightly different ones):

  | | bias on local ``f_{\rm NL}`` | signal to noise |
  |---|---|---|
  | Cosmic.jl | 0.52 | 0.45 |
  | Pettinari et al. ([arXiv:1302.0832](https://arxiv.org/abs/1302.0832)), all but time delay and lensing | 0.50 | 0.47 |
  | Huang & Vernizzi ([arXiv:1212.3573](https://arxiv.org/abs/1212.3573)) | 0.82 | 0.47 |

  With time delay the bias is 0.63 here. The three calculations do not divide the effects along the
  path in the same way, and the difference from Huang & Vernizzi is not explained. In this
  run reionization enters only as ``e^{-2\tau}`` in the amplitude.
* **Source multipoles.** The number of multipoles kept in the line-of-sight integral matters at high
  ``\ell``. For ``\ell_{\max}=2000`` and a cosmology close to the one above, the bias with time delay is
  0.82, 0.624 and 0.619 for 5, 15 (the default) and 22 of them. Finer grids in time and wavenumber change
  it by 0.001.
* **Symmetry.** Nothing imposes that the two first-order legs can be exchanged. The norm of the
  antisymmetric part is a measure of the numerical error.

## Limits

Flat space, adiabatic initial conditions, photons, baryons, cold dark matter, massless neutrinos
and a cosmological constant; anything else is refused. The bispectrum uses the scalar (``m=0``)
modes and temperature only: `second_order_evolution` evolves vectors and tensors (`m = 1, 2`), but
they are not projected. The pressure of the baryons is neglected at second order. During
reionization every gas element is taken to be ionized at the same proper time, which is exact beyond the
horizon and leaves out the bubbles of a patchy reionization. The photons scattered then carry high
multipoles, which the sources cut off at `lmax_los`, so use `no_reionization` for precise bispectra.

## API

```@docs
second_order_evolution
intrinsic_bispectrum
IntrinsicBispectrum
reduced_bispectrum
fisher_fNL
multipole_nodes
```
