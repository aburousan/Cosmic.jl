```@meta
CurrentModule = Cosmic
```

# The matter power spectrum

## Linear

`matter_power_spectrum` runs the Boltzmann hierarchy over a ``k``-grid (with
sampling boosted through the BAO range) and stores the matter transfer
function; `power` evaluates ``P(k)``, `transfer` the transfer function itself,
and `σ_R`/`σ8` the variance in spheres. The gauge subtlety matters at large
scales: `δ_matter` is the Newtonian-gauge density contrast while
`δ_matter_comoving` is the comoving (CAMB-convention) one that behaves like
the textbook growth function outside the horizon.

## Nonlinear

Three routes, in increasing rigour about their own regime of validity:

Halofit (Takahashi calibration with the Bird neutrino correction) as the
fast baseline — the coefficients are a published fit to N-body simulations,
and are labelled as such. Against CLASS's implementation: 0.25%.

HMcode-2020, the current standard for weak-lensing accuracy: spherical-collapse
``\delta_c`` and ``\Delta_v``, a Sheth–Tormen mass function, NFW profiles with
the bloating and two-halo damping parameters of Mead et al., and the BAO
de-wiggling treatment. Sub-percent against CAMB's `mead2020` to
``k = 1\,h/\mathrm{Mpc}``; the remaining few-percent residual at
``k \gtrsim 3\,h/\mathrm{Mpc}`` traces to the halo-concentration formation
history and is being tightened.

The effective field theory of large-scale structure for the mildly nonlinear
regime (``k \lesssim 0.3\,h/\mathrm{Mpc}``) where it is exact perturbation
theory rather than a fit: the standard 1-loop integrals ``P_{22}`` and
``P_{13}`` evaluated by direct quadrature over the linear spectrum (in
variables chosen so the mode-coupling ridge is resolved), the effective
sound-speed counterterm ``c_s^2`` exposed as the free parameter it is, and IR
resummation of the BAO wiggle. The loop integrals match FAST-PT — an entirely
independent FFTLog implementation — to better than 0.5% across
``0.01 < k < 0.5\,h/\mathrm{Mpc}``, and each kernel is verified against its
known analytic limits.

## Halos and the smallest structures

`halo_mass_function` gives the Press–Schechter or Sheth–Tormen abundance of halos from
the computed linear spectrum, and `σ_M` the variance it rests on. Below the scales a
spectrum resolves, cold dark matter has a cutoff set by its kinetic decoupling.
`KineticDecoupling` describes a particle that exchanges momentum with the plasma, and
`decoupling_transfer` solves its Fokker–Planck equation through and after decoupling:
friction, acoustic oscillations and free streaming together, in the plasma of the Standard
Model. Given a decoupling model, `matter_power_spectrum` continues a computed spectrum to
those scales, for `σ_M` and `halo_mass_function`. `free_streaming_k`, `acoustic_k` and
`minimal_halo_mass` are the usual estimates of the scales.

```julia
P = matter_power_spectrum(c, r; kmax = 1000.0)
halo_mass_function(c, P, 1e12)                    # dn/dlnM [Mpc⁻³], M in M⊙
d = KineticDecoupling(c; m = 1e5, T_kd = 30.0)    # m and T_kd in MeV
halo_mass_function(c, matter_power_spectrum(P, d), 1e-5)
```

`relic_density` integrates the freeze-out of an annihilating particle with ``g_*(T)``, and
`thermal_cross_section` gives the cross section that makes it all the dark matter. They agree
with the tables of Saikawa & Shirai (2020) to 0.13%.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["observables.jl", "nonlinear.jl", "hmcode.jl", "eft.jl", "halos.jl",
           "kinetic_decoupling.jl", "freeze_out.jl"]
Private = false
```
