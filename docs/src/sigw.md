```@meta
CurrentModule = Cosmic
```

# Scalar-induced gravitational waves

Scalar and tensor perturbations decouple at first order, but not at second:
curvature perturbations source gravitational waves through the quadratic terms
of the Einstein equations. For a nearly scale-invariant spectrum the effect is
negligible, but any model that enhances small-scale power — the inflationary
feature scenarios that produce primordial black holes above all — radiates a
stochastic background that pulsar-timing arrays and space interferometers can
reach. The induced background is the unavoidable counterpart of PBH
formation, which makes it both a discovery channel and a constraint.

## Implementation

The waves are generated in the real plasma. `PlasmaHistory` follows the expansion, the
equation of state ``w`` and the sound speed ``c_s^2`` of the Standard Model from 10⁸ MeV to
the end of electron–positron annihilation. Below 10 MeV this is the plasma of the neutrino
decoupling solve; above, it comes from the ``g_*(T)`` table of Saikawa & Shirai (2018), which
contains the lattice QCD equation of state. `sigw_kernel` solves the potential and the
Green's function on that background, including the damping of the potential by neutrino
viscosity. When the plasma is pure radiation again, the rest of the time integral is done in
closed form, with the resonance logarithm.

For a flat spectrum the waves that enter near the QCD transition change by several tens of
percent. Relative to a constant ``w = 1/3`` with the ``g_*`` dilution below, the ratio is
0.93 at ``k = 10^6``/Mpc and 1.33 at ``5\times10^6``/Mpc. Not included: free streaming of the
neutrinos, which matters below ``k \sim 10^5``/Mpc, and the damping of the gravitational waves
themselves.

`sigw_spectrum` and `sigw_spectrum_ng` use this kernel for ``k > 10^5``/Mpc. Below that, or when
`g_factor` is given, they use the kernel for pure radiation of Kohri & Terada (2018),

```math
\Omega_{\rm GW,RD}(k) \;=\; \frac{1}{12}\int_0^\infty \!dt \int_{-1}^{1}\!ds\;
\mathcal{K}(t,s)\; \mathcal{P}_\zeta(k u)\,\mathcal{P}_\zeta(k v),
```

with the kernel carrying the resonance structure (a logarithmic amplification
where the source oscillates at twice the potential's frequency) evaluated in
closed form. `Ω_gw_rd` performs this integral for any spectrum callable —
including an `InflatonSpectrum`, so the chain from a potential ``V(\phi)`` to
an observable ``\Omega_{\rm GW}(f)`` has no hand-offs. The implementation
reproduces the published anchors of the method exactly: the scale-invariant
result ``\Omega_{\rm GW} = 0.8222\,A_\zeta^2``, the power-law coefficients
``Q(n_s)``, and the monochromatic closed form (`sigw_monochromatic`), against
which the numerical kernel converges in the delta-function limit.

The radiation-era result maps to today through

```math
\Omega_{\rm GW,0} = \Omega_{\rm GW,RD}\;\Omega_{\gamma,0}\,\frac{g_\rho(T_k)}{2}
\left(\frac{g_{s,0}}{g_s(T_k)}\right)^{4/3},
```

and returns frequencies in Hz (``f = 1.55\times10^{-15}\,k\,\mathrm{Mpc}``). ``T_k`` is the
temperature at horizon entry (`horizon_temperature`). `g_star_ρ` and `g_star_s` are the
Standard Model values. Above 10 MeV they are the table of Saikawa & Shirai (2018), since
lattice QCD cannot be recomputed here. Below 10 MeV they are calculated from the QED plasma
and the solved neutrino decoupling. The table is 0.5% low near 0.3 MeV, where it only
adjusts the instantaneous-decoupling formula; the decoupling solve of PRyMordial agrees with
the calculation here to 0.03%. The same functions set
the horizon mass and the dilution in `pbh_abundance`, whose threshold parameters may be
functions of temperature. Every horizon mass makes black holes of many masses, ``M=\mathcal K M_H(\delta-\delta_c)^\gamma``; the
mass function and the cut at the mass that has evaporated follow this distribution.

The number of peaks of the density is the high-peak limit of Bardeen, Bond, Kaiser & Szalay (1986), with ``(\mu^2 r^2/3\sigma^2)^{3/2}``.
Versions up to 0.6.0 followed eqs. 26 and 28 of Young, Musco & Byrnes (2019), which lack the ``3^{3/2}``, and their abundances were at least 5.2
times too large. The maxima in random boxes confirm the factor: 300 above ``3\sigma``, where the formula gives 302 now and gave 2157 before.

With `f_NL` the legs of the source are sums of two waves, so the background extends to four times the wavenumbers of the
spectrum instead of twice. Versions up to 0.6.0 cut it at twice, 15 times too low at 2.5 times the peak of a narrow spectrum.

## The integrated bound

A gravitational-wave background is radiation, and its integral over frequency
counts toward ``N_{\rm eff}``:

```math
\Delta N_{\rm eff} = \frac{8}{7}\left(\frac{11}{4}\right)^{4/3}
\frac{1}{\Omega_{\gamma,0}} \int \Omega_{\rm GW,0}\, d\ln k .
```

`sigw_ΔNeff` evaluates this, and because the BBN network lives in the same
package, the background can be fed straight back: `cosmology(ΔN_eff = gw)` adds it to the
expansion, to nucleosynthesis and to the CMB. Spectra with large
peaks that clear a detector's sensitivity curve but fail this integral
constraint are not viable, and checking is one function call.

## Reference

```@autodocs
Modules = [Cosmic]
Pages   = ["sigw.jl", "sigw_plasma.jl", "pbh.jl", "gstar.jl"]
Private = false
```
