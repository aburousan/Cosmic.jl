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
* **Published bispectra.** For ``\ell_{\max}=2000``, without time delay and lensing, each with the cosmological
  parameters of the paper it is compared to. The runs here have no reionization, whose uniform damping of
  the high multipoles drops out of both numbers.

  | | bias on local ``f_{\rm NL}`` | signal to noise |
  |---|---|---|
  | Cosmic.jl, scalar second-order modes | 0.53 | 0.46 |
  | Pettinari's thesis ([arXiv:1405.2280](https://arxiv.org/abs/1405.2280), eq. 6.85), scalars | 0.51 | 0.47 |
  | Cosmic.jl, with vectors and tensors | 0.53 | 0.46 |
  | Pettinari's thesis, with vectors and tensors | 0.44 | 0.50 |
  | Cosmic.jl, scalars, parameters of Huang & Vernizzi | 0.53 | 0.46 |
  | Huang & Vernizzi ([arXiv:1212.3573](https://arxiv.org/abs/1212.3573)), recombination | 0.82 | 0.47 |

  With time delay the bias is 0.64 here. Two differences are not explained. Vectors and tensors change the
  bias by less than 0.001 here and by 0.07 in the thesis, which gives its non-scalar part an accuracy of 10 %.
  The separation into helicities is not the same, because products of two first-order fields are taken on the
  sky here and then contain all of them, but this does not affect the total. Huang & Vernizzi divide the
  effects along the path in another way.
* **Convergence.** For ``\ell_{\max}=300``, refining the default grid of wavenumbers by 1.5 changes the bias on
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

The gas temperature ignores reionization, as in CAMB. CLASS lets the new electrons exchange heat with the
CMB (6.9 K against 1.1 K at ``z = 6``), and by default neither has the heating by ultraviolet light, which is far
larger. It matters only for the pressure of the baryons at ``z < 10`` and very small scales.

## API

```@docs
second_order_evolution
intrinsic_bispectrum
IntrinsicBispectrum
reduced_bispectrum
fisher_fNL
multipole_nodes
```
