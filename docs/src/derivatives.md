```@meta
CurrentModule = Cosmic
```

# Automatic derivatives

Every parameter of a cosmology may be a ForwardDiff dual number, and the derivative of the answer
comes out with the answer. It is the derivative of the computation itself, so there is no step size
to choose and no noise from subtracting two nearly equal results.

```julia
using Cosmic, ForwardDiff

function S8_and_ruler(p)
    h, ω_b, ω_c, lnA, n_s = p
    c = cosmology(; h, Ω_b=ω_b / h^2, Ω_c=ω_c / h^2, A_s=1e-10exp(lnA), n_s)
    r = recombination(c)
    [σ8(matter_power_spectrum(c, r)), r_drag(r)]
end

ForwardDiff.jacobian(S8_and_ruler, [0.6766, 0.0224, 0.119, 3.047, 0.9665])
```

A Fisher matrix follows from the Jacobian ``J`` of the observables and their covariance ``C`` as
``F = J^T C^{-1} J``.

## What is covered

The background with massive neutrinos, curvature, decaying dark matter and scalar fields; BBN;
recombination and reionization; the linear perturbations; the matter power spectrum with halofit and
HMcode; the scalar, lensed and tensor ``C_\ell``; the Planck likelihoods; the spectral distortions,
both the Green's-function amplitudes and the solved photon spectrum; the induced gravitational waves,
Gaussian or not, and the primordial black holes; and the second-order perturbations with their
bispectrum and ``f_{NL}``. With `backend` set, the derivatives are projected on the GPU together with the spectra.

A parameter may also sit in the primordial spectrum that is handed to `sigw_spectrum` or `pbh_abundance`:

```julia
peak(σ) = k -> 0.01 / (sqrt(2π) * σ) * exp(-log(k / 1e6)^2 / 2σ^2)
ForwardDiff.derivative(σ -> sigw_spectrum(peak(σ), c; kmin=1e5, kmax=1e7, ks=[1e6]).Ωh²[1], 0.5)
```

For one second-order triangle, five derivatives together cost less than three evaluations.

## How the exceptions are handled

* A root search only compares numbers. The derivative of its result is supplied by the implicit
  function theorem, ``dx = -df/f'(x)``.
* The wavenumbers and times at which functions are sampled carry no derivatives. A spectrum is
  differentiated at fixed ``k``. Finite differences move the grid as well, and differ by its
  interpolation error.
* The step-size control of the Boltzmann hierarchy includes the derivatives, each measured against
  the effect of its parameter on the coefficients. The units of a parameter do not matter.
* Curvature is differentiable at ``\Omega_k = 0``. The radial functions are computed in units of length and
  not of the curvature radius, and near flat space ``\sin(\sqrt K r)/\sqrt K`` is a power series in ``K r^2``.
  At ``\Omega_k=0`` the derivatives of ``C_\ell`` agree with finite differences to three or four digits.
* The Planck low-``\ell`` EE likelihood is a table with steps of ``10^{-4}\,\mu\mathrm K^2``. Its value is that of the
  table; its derivatives are those of the smooth function that the table samples.

Against central differences the derivatives of the perturbations agree to ``10^{-6}`` or better for ``\Omega_b``,
``\Omega_c``, ``N_{\rm eff}``, ``T_{\rm CMB}``, ``w_0``, annihilation and dark-matter scattering, and
``dY_p/d\omega_b`` to ``10^{-6}``. A derivative costs about 1.1 times as many steps of the hierarchy, and roughly
three times the time for a gradient in three parameters.
