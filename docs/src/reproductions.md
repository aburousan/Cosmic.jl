# Published results

Runs of Cosmic.jl with the parameters printed in papers of CAMB, CLASS and SONG, compared with the figures
and tables of those papers. Curves were taken from the vector graphics of the arXiv sources. Agreement with an old figure is a coarser
test than the comparisons with the current codes on the other pages, but it covers models that are not run every day.

## Closed and flat models: Lewis, Challinor & Lasenby (1999)

[arXiv:astro-ph/9911177](@cite Lewis:1999bs), figure 1: ``H_0=65``, ``\Omega_m=0.4``, ``\Omega_b=0.045``,
``\Omega_{\rm tot}=1`` and ``1.2``. The figure has no vertical scale, so the scalar and the tensor spectra are normalized to
TT at ``\ell=10``.

| difference from the figure | flat | closed |
|---|---|---|
| scalar TT, ``2\le\ell<1400`` | 0.8 to 2.4 % | 0.3 to 2.2 % |
| scalar EE, ``\ell>10`` | up to 5 % | up to 5 % |
| tensor TT and EE, ``\ell<700`` | −17 to −36 % at ``\ell>200`` | the same |
| the same without the stress of neutrinos | within 4 % | within 6 % |

The tensor spectra of the figure do not include the damping of gravitational waves by free-streaming neutrinos
([Weinberg 2003](@cite Weinberg:2003ur)), which was worked out later. Without it, the curves are those of the
figure; with it, which is the physical case and the default, they are lower. The B modes of the figure were not compared.

This comparison found an error. For ``\Omega_k\lesssim-0.1`` the recurrence of the radial functions ran past the point where they
have decayed, and spectra at ``\ell\gtrsim400`` were wrong. It was present up to version 0.5. At ``\Omega_k=-0.2`` the scalar spectra
now agree with CAMB 1.6.5 to 0.3 % in TT and 0.8 % in EE, and the tensor spectra to 0.6 %, except BB at ``\ell=2`` and 3, where they
differ by 9 % and 5 %. That difference comes from one mode, ``\beta=4``, for which the finite hierarchy and the line-of-sight
projection here give the same B/E to ``10^{-6}``.

## Massive neutrinos and warm dark matter: CLASS IV (2011)

[arXiv:1104.2935](@cite Lesgourgues:2011rh). The paper does not list its other parameters; those of CLASS III were used.

* **Normal and inverted ordering (figure 5).** Ratio of ``P(k)`` at equal total mass. With the mass splitting printed in the
  text, ``2.4\times10^{-3}`` eV², the effect on small scales is 0.167, 0.057 and 0.027 % for total masses of 0.100, 0.115 and 0.130 eV,
  and the current CLASS (3.3.4) gives the same to 0.008 %. The figure shows 0.220, 0.070 and 0.033 %. The smallest total mass quoted in
  the text, 0.0994 eV, belongs to ``2.43\times10^{-3}`` eV², and with that splitting CLASS gives 0.227, 0.073 and 0.035 %. The sign is the
  opposite of the figure's: at equal mass the normal ordering has *more* power on small scales, and the curves
  labelled “normal vs. inverted” are inverted over normal.
* **A spectrum with a peak (figure 6).** Three neutrinos of 1 eV with a Gaussian peak at ``q=10.5`` added to the Fermi–Dirac spectrum. The
  printed ``N_{\rm eff}=3.98486`` is reproduced (3.98484). The printed ratios of spectra are not, by Cosmic.jl or by the
  current CLASS: with these numbers the ratio of ``P(k)`` to that of thermal neutrinos falls from 0.96 to 0.81, not from 0.993 to 0.965.
  The two codes agree with each other to ``3\times10^{-5}`` once CLASS is given 60 momentum nodes for each neutrino; its
  default sampling is off by 2 % here.
* **Warm dark matter (figure 7).** A sterile neutrino of 1 keV with the temperature of the active ones,
  `cosmology(m_wdm = 1.0, Ω_wdm = 0.25, T_wdm = 1.0)`. The figure is reproduced to 1 % for ``k<3\,h``/Mpc, where ``P(k)`` is
  7 times below that of cold dark matter, and to 5 % at 5. Further out the results depend on the momentum sampling: CLASS moves towards the curve of Cosmic.jl
  as it is refined, and with 100 nodes agrees to 1 % at ``k=8.5``, where the power is ``4\times10^{-5}`` of that of cold dark matter.

These two models made it necessary to integrate the slope of the momentum distribution exactly, not at the nodes. Ten nodes now
give ``P(k)`` to ``10^{-5}`` for neutrinos of any spectrum tried. The number of nodes of warm dark matter grows with ``k``.

## Lensing: Lewis & Challinor (2006)

[arXiv:astro-ph/0601594](@cite Lewis:2006fu) quotes numbers for typical models. With ``A_s=2.5\times10^{-9}``, ``n_s=0.99``:

| | paper | Cosmic.jl |
|---|---|---|
| half the variance of the deflection | ``\sim3\times10^{-7}`` | ``2.8\times10^{-7}`` |
| rms deflection | 2.7′ | 2.6′ |
| rms gradient of the temperature | 14 μK/arcmin | 14.6 μK/arcmin |
| ``\sqrt{C_\ell^{BB}}`` from lensing at low ``\ell`` | 5 μK arcmin | 5.1 μK arcmin |

## Lensing bispectrum and its variance: Lewis, Challinor & Hanson (2011)

[arXiv:1101.2234](@cite Lewis:2011fk), table 1, for ``\ell_{\max}=2000``: errors on local ``f_{\rm NL}`` and on the amplitude of the ISW-lensing
bispectrum with lensing variance, the correlation of the two, and the bias on ``f_{\rm NL}`` when lensing is ignored. Paper first, then
`fisher_fNL(b, c, s)`.

| | ``\sigma(f_{\rm NL})`` | ``\sigma`` (lensing) | correlation | bias |
|---|---|---|---|---|
| T | 4.31, 4.32 | 0.19, 0.18 | 0.24, 0.25 | 9.5, 9.7 |
| T and E | 2.14, 2.15 | 0.12, 0.11 | 0.022, 0.025 | 2.6, 2.5 |
| T, noise of Planck | 5.92, 5.93 | 0.26, 0.26 | 0.22, 0.22 | 6.4, 6.6 |
| T and E, noise of Planck | 5.19, 5.21 | 0.22, 0.22 | 0.13, 0.13 | 4.3, 4.4 |

## Second order: SONG

The intrinsic bispectrum is compared with SONG and its papers on [the page of second order](second_order.md).
