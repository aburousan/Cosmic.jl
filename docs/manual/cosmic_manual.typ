#import "style.typ": *
#show: setup

#let repo = link("https://github.com/aburousan/Cosmic.jl")[github.com/aburousan/Cosmic.jl]
#let web = link("https://aburousan.github.io/Cosmic.jl/dev/")[aburousan.github.io/Cosmic.jl]
#let MeV = "MeV"
#let GeV = "GeV"
#let Mpc = "Mpc"

// ---------------------------------------------------------------- title page
#page(header: none, numbering: none)[
  #v(0.2cm)
  #align(center)[
    #text(10pt, fill: ink2, tracking: 1.5pt)[A MANUAL WITH CODE AND OUTPUT]
    #v(0.5cm)
    #text(28pt, weight: "semibold", fill: c-blue.darken(15%))[Cosmic.jl]
    #v(0.1cm)
    #text(15pt, fill: ink2, style: "italic")[The universe in Julia,\ from the first nuclei to the galaxies]
    #v(0.8cm)
    #text(12pt)[Kazi Abu Rousan] \
    #text(10pt, fill: ink2)[School of Physical Sciences, NISER, Bhubaneswar] \
    #v(0.35cm)
    #text(11pt)[Source code at #repo]
    #v(0.4cm)
    #image("../src/assets/sky.png", width: 100%)
    #v(-0.15cm)
    #text(8pt, fill: ink2)[A microwave sky drawn from the spectra that the package calculates, and the spectra themselves.]
  ]
  #v(0.3cm)
  #dbox("What this manual is", c-pink)[
    It shows what Cosmic.jl can calculate, one topic per chapter, with the physics in a few lines and the code next to it. Each important function is explained in a violet box the first time it is used. The box says what the function takes and what it gives back.

    Every grey box marked *In [n]* is real code. All of them were run in this order in one Julia session, and the box under it marked *Out [n]* is what came out. Nothing in the output boxes was typed by hand.
  ]
]

#page(header: none)[
  #set text(9.5pt)
  #show outline.entry.where(level: 1): it => { v(6pt, weak: true); strong(it) }
  #outline(depth: 2, indent: 1em)
]

// ======================================================================== 1
= Getting started

== Install

Cosmic.jl needs Julia 1.12 or newer, on Linux, macOS or Windows. In Julia, press `]` and type
```
pkg> add https://github.com/aburousan/Cosmic.jl
```
The first installation compiles the package once. This takes some minutes, and later sessions start in seconds.

Start Julia with threads, because every wavenumber is solved on its own and the work is shared between the cores:
```bash
julia -t auto
```
#cell("load")
`CairoMakie` is only used for the plots of this manual. Any plotting package will do.

== Five lines to a full calculation

#cell("tour")
These lines solve big bang nucleosynthesis for the helium, then recombination, the perturbations of photons, neutrinos, baryons and dark matter, the CMB with its lensing and the matter spectrum. Everything below changes or extends one of these steps.

#dbox("Units", c-grey)[
  Lengths are in #Mpc, wavenumbers in 1/#Mpc (without $h$), and $c = 1$. CMB spectra are in $mu K^2$. Masses of neutrinos are in eV, those of warm dark matter in keV and of heavy particles in #MeV.
]

== Which function for which question

#table(columns: (26%, 74%),
  table.header([*question*], [*functions*]),
  [ages and distances], [`cosmology`, `age`, `luminosity_distance`, `angular_diameter_distance`, `H`]
  ,
  [light elements], [`bbn`, `bbn_mc`, `rate_from_S_factor`],
  [neutrinos], [`neutrino_decoupling`, `qke_neff`, `ThermalRelic`, `DecayingRelic`],
  [recombination], [`recombination`, `x_e`, `z_star`, `r_drag`, `Injection`, `Reionization`],
  [CMB], [`cmb_spectra`, `lensed_cmb_spectra`, `tensor_cmb_spectra`, `vector_cmb_spectra`],
  [matter and halos], [`matter_power_spectrum`, `hmcode_power`, `halofit_power`, `eft_power`, `halo_mass_function`, `σ8`],
  [dark matter], [`relic_density`, `minimal_halo_mass`, `KineticDecoupling`, `DarkMatterScattering`],
  [modified gravity], [`HorndeskiEFT`, `stable_basis_solve`],
  [early universe], [`inflaton_spectrum`, `sigw_spectrum`, `pbh_abundance`],
  [spectral distortions], [`distortion_amplitudes`, `thermalization_distortions`, `late_y_distortion`],
  [infrared background], [`CIBHalos`, `CIBModel`, `cib_spectra`],
  [second order], [`intrinsic_bispectrum`, `fisher_fNL`, `second_order_evolution`],
  [data and fits], [`load_bao`, `load_supernovae`, `load_planck_lite`, `Posterior`, `sample_posterior`],
)
In Julia, `?` followed by a name shows the help of a function. All of them are listed at #web.

== Threads, memory and time

Most of the time goes into the perturbations, one wavenumber after the other. They run in parallel, so more threads help directly. Only `intrinsic_bispectrum` at high $ell$ needs a server. Chapter 15 lists how long each example took.

The results for the standard cosmology are stored in the package, for laptops and for quick looks:
```julia
s = standard_results()
D_ℓ(s.lensed, :TT)            # the CMB, without calculating it
power(s.matter_power, 0.1)
s.distortion.Δn               # the CMB spectrum minus a blackbody
```
A table is used only for exactly these parameters. For any other universe everything is calculated.

// ======================================================================== 2
= The expanding universe

A cosmology is a list of species, and each species knows only its own density $rho_s (a)$. The expansion rate follows from the sum,
$ E(a)^2 = (H(a)^2)/(H_0^2) = sum_s (rho_s (a))/(rho_(c 0)) $
so a new component needs one new function and nothing else changes.

#func("cosmology(; h, Ω_b, Ω_c, Ω_k, m_ν, N_eff, w0, wa, w_func, ...)")[
  Builds a universe. Without arguments it is the Planck 2018 standard model.
  - `h`, `Ω_b`, `Ω_c`, `Ω_k`: the Hubble constant in units of 100 km/s/#Mpc and the shares of baryons, cold dark matter and curvature
  - `m_ν`: neutrino masses in eV
  - `w0`, `wa`, `w_func`: dark energy, either $w = w_0 + w_a (1 - a)$ or any function of $a$
  - `m_wdm`, `Ω_wdm`: warm dark matter. `Γ_dcdm`, `Ω_dcdm_ini`: decaying dark matter. `V_scf`, `dV_scf`: a scalar field with your potential
  - `A_s`, `n_s`, `primordial`: the primordial spectrum
  - dark energy fills what the other species leave. The helium fraction comes from nucleosynthesis unless `Yp` is given.
]
The parameters that are used when nothing is given:
#align(center, table(columns: 4, stroke: none, inset: 4pt, align: left,
  table.hline(stroke: 0.6pt),
  [`h`], [0.6766], [`Tcmb`], [2.7255 K],
  [`Ω_b`], [0.04897], [`N_eff`], [3.044],
  [`Ω_c`], [0.2607], [`m_ν`], [0.06, 0, 0 eV],
  [`Ω_k`], [0], [`w0`, `wa`], [$-1$, 0],
  table.hline(stroke: 0.6pt)))
#cell("bg")
Distances follow from the expansion rate. Light that reaches us from redshift $z$ has crossed the comoving distance
$ chi(z) = c integral_0^z (dif z')/(H(z')), quad D_L = (1 + z) D_M, quad D_A = D_M / (1 + z), $
where $D_M = chi$ in flat space and $D_M = sin(sqrt(K) chi) \/ sqrt(K)$ in a closed one.
#cell("distances", fig: 74%)
The angular diameter distance turns over near $z = 1.6$: beyond it, the same galaxy looks larger again the further away it is.

== Who dominates when

#cell("species", fig: 82%)
Radiation comes first, then matter, then dark energy. The neutrino with a mass of 0.06 eV starts as radiation and ends as matter. Its density is the integral over its momentum distribution at every $a$, so the change between the two is exact.

== Other universes

#cell("universes")
The last one has the age of the standard universe to three digits, because extra radiation matters only at early times.

== A field as dark energy

Instead of $w(a)$ you can give the potential $V(phi)$ of a scalar field. Its equation of motion,
$ dot.double(phi) + 3 H dot(phi) + V'(phi) = 0, $
is solved together with the expansion, and the height of the potential is adjusted until the densities add up to one today. The field starts at rest.
#cell("field")
The field is frozen at high redshift, where $w = -1$, and starts to roll when dark energy takes over. Its fluctuations are included in the perturbations.

// ======================================================================== 3
= Light elements and neutrinos

== Big bang nucleosynthesis

In the first minutes, neutrons and protons turn into helium and traces of deuterium, helium-3 and lithium-7. The ratio of neutrons to protons freezes when the weak interaction becomes slower than the expansion, and the rates of $n arrow.l.r p$ decide how much helium is made.

#func("bbn(; ω_b, N_eff, τ_n, rates, reactions, qke_history)")[
  Solves the network of 62 reactions between 12 nuclides.
  - `ω_b`: the baryon density $Omega_b h^2$
  - `τ_n`: the neutron lifetime in seconds
  - `rates`: `:primat` (the default) or `:parthenope`
  - returns the helium mass fraction `Y_p` and the ratios `DH`, `He3H`, `Li7H` by number. Tritium and beryllium-7 are counted as the helium-3 and lithium-7 that they decay into
]
#cell("bbn")
The weak rates are calculated, with Coulomb and radiative corrections, the finite mass of the nucleons and the heat bath. The nuclear rates are measured, so they have errors. `bbn_mc` draws all of them, and the neutron lifetime, at random within their errors and gives the mean and the spread:
#cell("bbnmc")
The rate at which neutrons turn into protons is an integral over the energy of the electron,
$ Gamma_(n -> p) prop integral dif p thin p^2 E_nu^2 thin [1 - f_e (E)] thin f_nu (E_nu) times ("Coulomb and radiative corrections"), $
normalized by the measured lifetime of the neutron. Below 0.7 #MeV it is slower than the expansion, and about one neutron is left for six protons. Most of them end in helium.
#cell("bbnfig", fig: 74%)
The dashed line is the baryon density measured by the CMB. The lithium seen in old stars is about three times lower than calculated. All standard codes find this, and the reason is not known.

== Your own nuclear rate

#func("rate_from_S_factor(name, S)")[
  The thermal rate of a reaction from its S-factor $S(E)$ in #MeV b, with $E$ in #MeV. Give the result to `bbn` in `reactions`. Any function of the temperature can be given there too.
]
#cell("bbnrate")

== More neutrinos than antineutrinos

An excess of electron neutrinos, $xi = mu\/T > 0$, turns neutrons into protons, so less helium is made. Helium is the best measure of such an asymmetry.
#cell("xi")
In `cosmology(ξ_ν = ...)` the same number also changes the expansion and the CMB. If the flavours begin with different asymmetries, `asymmetric_neutrino_decoupling((ξ_e, ξ_μ, ξ_τ))` follows how oscillations and collisions mix them, and `cosmology(neutrinos = ...)` takes the result.

== How many neutrinos

Neutrinos decouple while electrons and positrons are still annihilating, and take a little of that heat. This is why the effective number is a little more than 3.
#func("neutrino_decoupling(; relics, Δm²31, ...),  qke_neff(h)")[
  Solves the neutrino spectra momentum by momentum, with oscillations and all two-body collisions. It takes about a minute on many cores. `standard_qke_history()` is the stored solution for the default parameters.
]
#cell("neff")
The solution is the whole spectrum, not only a temperature. Fast neutrinos scatter more often and take more of the heat:
#cell("nuspec", fig: 74%)
Electron neutrinos gain more than the others, because electrons reach them also through the charged current.

A new light particle that gives its heat to the photons changes this number, and the helium with it:
#cell("relic")

// ======================================================================== 4
= Recombination

At $z approx 1100$ electrons and protons form hydrogen and the universe becomes transparent.
#func("recombination(c; reionization, injection, scattering, hydrogen)")[
  Integrates the ionized fractions and the temperature of the gas.
  - `hydrogen`: `:hyrec` (HyRec-2020, the default) or `:recfast`
  - `reionization`: a `Reionization(z_reio = ...)` or `no_reionization`
  - `injection`: energy from annihilating or decaying dark matter, `Injection(p_ann = ...)`
  - `scattering`: dark matter that scatters on baryons, `DarkMatterScattering(m = ..., σ0 = ...)`
  - read the result with `x_e(r, z)`, `T_matter(r, z)`, `z_star(r)`, `r_drag(r)`, `τ_reio(r)`
]
#cell("rec")
Hydrogen does not recombine directly to its ground state, because the photon that is set free ionizes the next atom. It has to go through the slow decay of the 2s state or through photons that are redshifted out of the Lyman-$alpha$ line. Their competition delays recombination. HyRec follows it with four levels and with corrections from the radiation in the lines.
#cell("visibility", fig: 84%)
The left curve is the surface of last scattering. Its standard deviation is about 80 in redshift. On the right, the gas follows the light down to $z approx 150$, because the few free electrons keep scattering. After that it cools faster, until the first stars heat it. In this run the stars ionize the gas and give it no extra heat.

The sound horizon $r_d$ is the ruler of galaxy surveys. Energy from dark matter keeps more electrons free after recombination, and the CMB would show it:
#cell("recfig", fig: 74%)

== The first stars

Stars and quasars ionize the gas again near $z = 8$. You can give the redshift or the optical depth, and the heat that comes with the ultraviolet light:
#cell("reio")

// ======================================================================== 5
= One wave at a time

Everything in the following chapters is built from the growth of single waves. For each wavenumber $k$ the package solves the Einstein equations together with the equations of all species. The matter part is short. For cold dark matter, with density contrast $delta$ and velocity divergence $theta$,
$ delta' = -theta + 3 Phi', quad theta' = -cal(H) theta + k^2 Psi, $
and the baryons feel in addition their own pressure and the pull of the light,
$ theta_b ' = -cal(H) theta_b + c_s^2 k^2 delta_b + k^2 Psi + dot(kappa) R (theta_gamma - theta_b). $
Photons and neutrinos are followed in all directions, by a hierarchy of multipoles. Neutrinos with mass are followed separately for each momentum. Nothing is replaced by a fluid, and there is no approximation for tight coupling. The equations are stiff before recombination, and an implicit solver takes care of that.

#func("solve_perturbations(c, bg, k; ic, mg, reltol)")[
  Solves one wave with $cal(R) = 1$ at the start. `bg = BackgroundCache(c, r)` holds the background and serves all wavenumbers.
  - `ic`: `:adiabatic`, or `:cdi`, `:bi`, `:nid`, `:niv` for isocurvature
  - read it with `δ_cdm(p, a)`, `δ_baryon`, `δ_photon`, `θ_baryon`, `Φ`, `Ψ`, `Θ(p, ℓ, a)`, ...
]
#cell("mode", fig: 92%)
Left: dark matter grows from the beginning, while light and baryons swing as sound waves until recombination. Afterwards the baryons fall into the dark matter. Right: waves that enter the horizon during radiation lose their potential, and at the end dark energy weakens the potential on all scales.

== Gauges

Outside the horizon a density depends on how space-time is cut into slices. The results can be read in any of five gauges, and some combinations do not depend on the choice at all:
#cell("gauge")
The curvature $cal(R)$ stays at its starting value while the wave is outside the horizon. The solver does not assume this, so it is a test of the solution.

// ======================================================================== 6
= The cosmic microwave background

The temperature today at multipole $ell$ is an integral of the sources along the line of sight,
$ Theta_ell (k) = integral dif eta thin S(k, eta) thin j_ell (k(eta_0 - eta)), quad C_ell = 4 pi integral (dif k)/k thin Delta^2_cal(R) (k) thin Theta_ell (k)^2 $
and the sources come from the Einstein and Boltzmann equations of all species. They are solved without the tight-coupling approximation.

#func("lensed_cmb_spectra(c, r; lmax, nonlinear)")[
  Returns `(lensed, unlensed)`. `lensed` has TT, EE, TE and BB at every $ell$ from 2. `unlensed` has selected $ell$, listed in `unlensed.ℓ`, and also the spectrum `φφ` of the lensing potential. `D_ℓ(s, :TT)` gives $ell(ell+1) C_ell \/ 2 pi$.
  - `nonlinear = :hmcode` includes non-linear structure in the lensing
]
#func("tensor_cmb_spectra(c, r; r, n_t),  vector_cmb_spectra(c, r; A_v, n_v)")[
  The same for primordial gravitational waves with tensor-to-scalar ratio `r`, and for primordial vortical modes.
]
#cell("cmbfig", fig: 84%)

== Lensing

Galaxies and dark matter bend the light on its way. This smooths the peaks and turns a part of the E polarization into B:
#cell("lens", fig: 92%)
The full correlation functions on the sphere are used. Lensing only moves light around, so the total variance of the sky has to stay the same, and it does, to one part in $10^7$.

== Taking the spectrum apart

Each physical effect has a switch. Without the Doppler effect of the moving gas the valleys between the peaks become much deeper:
#cell("doppler", fig: 74%)

== Curved space

The peaks move when space is curved, because the same length is seen under another angle. The radial functions of curved space are used at every wavenumber, never rescaled flat ones.
#cell("curved", fig: 74%)

== Other beginnings

Inflation with one field makes adiabatic fluctuations, in which all species are dense at the same places. With more fields one species can be dense where another is not. Such starts put the peaks at other multipoles, which is why we know that they play at most a small role:
#cell("iso", fig: 74%)
A `PrimordialMatrix` with several modes mixes them, with any correlation.

// ======================================================================== 6
= Matter and halos

#func("matter_power_spectrum(c, r; z, kmax, total, mg)")[
  The linear spectrum at redshift `z`. `power(P, k)` reads it in #Mpc#super[3]. By default it is the spectrum of cold dark matter and baryons. `total = true` adds massive neutrinos.
]
#func("hmcode_power(P; logT_AGN),  halofit_power(P),  eft_power(P; cs2, rd)")[
  The non-linear spectrum from HMcode-2020, from halofit, or from perturbation theory at one loop. `logT_AGN` from 7.6 to 8.0 includes the gas that active galaxies blow out of halos.
]
#cell("pk", fig: 74%)
#cell("halos")
The number of halos depends on how rare a dense region is. In terms of $nu = delta_c \/ sigma(M, z)$ it is
$ (dif n)/(dif ln M) = overline(rho)/M thin nu f(nu) thin abs((dif ln sigma)/(dif ln M)), $
with $f(nu)$ of Sheth and Tormen or of Tinker et al.
#cell("massfunction", fig: 92%)
On the right, neutrinos are too fast to fall into small structures, and they slow down the growth of the rest. The suppression reaches $approx 8 Omega_nu \/ Omega_m$ on small scales.
#cell("eft")
The last numbers are the ratio of the one-loop to the linear spectrum at three wavenumbers.

// ======================================================================== 7
= Dark matter, dark energy and gravity

== A particle as dark matter

A heavy particle that annihilates in the hot plasma is left over when the annihilation becomes too slow.
#func("relic_density(c; m, σv),  thermal_cross_section(c; m),  minimal_halo_mass(c; m, T_kd)")[
  The density $Omega h^2$ left from a particle of mass `m` (#MeV), the cross section in cm#super[3]/s for which it makes up all dark matter, and the mass of the smallest halos in solar masses if it stops scattering at the temperature `T_kd` (#MeV).
]
#cell("freeze")

== Warm dark matter

A light relic moves fast enough to wash out small structures. The lighter it is, the larger the scale of the cutoff:
#cell("wdm", fig: 74%)

== Axions

An axion field starts at some angle and begins to swing when the universe expands more slowly than it swings. Its swings are the dark matter.
#func("axion_density(c; m_a, θ),  axion_isocurvature(c; m_a, θ, H_inf)")[
  The density $Omega_a h^2$ and the fluctuations that inflation with the expansion rate `H_inf` (#GeV) leaves in it. The mass is in eV. For the QCD axion it depends on temperature as lattice QCD finds.
]
#cell("axion")
Below $10^(-20)$ eV the wave of an axion is as large as a galaxy, and matter on smaller scales stays smooth. `cosmology` takes such a field with `m_axion` and `Ω_axion`:
#cell("lightaxion", fig: 74%)
The field equation is solved for the background and for the fluctuations until the field swings a hundred times faster than the universe expands. Later both are averaged over the swings.

== Sterile neutrinos

A neutrino that feels only gravity is still made in the early universe if it mixes a little with the ordinary ones. With a lepton asymmetry the mixing passes through a resonance and much more is made.
#func("sterile_neutrinos(c; m, sin2_2θ, flavor, asymmetry)")[
  The spectrum and the density of a sterile neutrino of `m` keV, made between $10 thin #GeV$ and $10 thin #MeV$. `cosmology_args` puts it into a cosmology with its own spectrum.
]
#cell("sterile")
The resonance is narrower than any practical grid of momenta, so it is integrated analytically over every cell.

== Dark matter that scatters on baryons

Dark matter that feels the protons is dragged along with the sound waves of the gas, and its small structures grow less:
#cell("scatter")

== Dark matter that decays

#cell("decay")
The mother particles, the radiation that they leave and the fluctuations of both are followed.

== Modified gravity

Scalar-tensor theories of the Horndeski class are described by functions of time. They are given in a form in which the theory is stable whenever the first three functions are positive and the last is above $-1$.
#func("HorndeskiEFT(; D_kin, M_star2, c_s2, α_T, α_B0),  stable_basis_solve(c, spec)")[
  - `D_kin`, `M_star2`, `c_s2`: kinetic term, Planck mass squared and sound speed squared of the scalar, each a function of $x = ln a$
  - `α_T`: the speed of gravitational waves, $c_T^2 = 1 + alpha_T$. It is zero if not given, as GW170817 found for today
  - `α_B0`: the mixing of the scalar with the metric today
  - the result goes as `mg` into `cmb_spectra`, `tensor_cmb_spectra` and `matter_power_spectrum`
]
#cell("mg")
The numbers are the ratio to general relativity. The expansion is the same in both, so all of the change is in the growth of structure.

Gravitational waves may also have their own speed:
#cell("speed", fig: 74%)
A slower wave starts to oscillate later, so the signal from recombination moves to smaller angles.

// ======================================================================== 8
= The early universe

== Inflation

#func("inflaton_spectrum(V, dV; φ0, N_pivot)")[
  Solves the quantum fluctuations of the field in the potential `V` mode by mode, without the slow-roll approximation. The result has `n_s`, `r` and `A_s`, and can be given to `cosmology(primordial = ...)`.
]
#cell("inflation")
A potential with a small step is no more work, since the equation of every wave is solved as it is:
#cell("features", fig: 74%)

== Gravitational waves from density fluctuations

Large fluctuations on small scales make gravitational waves at second order when they enter the horizon.
#func("sigw_spectrum(Pζ, c; kmin, kmax)")[
  The spectrum today for any curvature spectrum `Pζ(k)`, in the plasma of the Standard Model with its changing equation of state. Returns `k`, the frequency `f` in Hz and `Ωh²`.
]
#cell("gw", fig: 74%)

== Primordial black holes

The highest of these fluctuations collapse to black holes.
#func("pbh_abundance(Pζ, c; kmin, kmax, δc)")[
  Mass function `f` against `M` (solar masses) and the total share `f_pbh` of the dark matter. The result depends exponentially on the threshold `δc` and on the height of the spectrum.
]
#cell("pbh")
With a peak of 0.01 in the spectrum, black holes as heavy as an asteroid make up a tenth of the dark matter. A peak higher by a fifth gives 350 times as many.

// ======================================================================== 9
= Spectral distortions of the CMB

Energy released before recombination leaves a small trace in the spectrum of the CMB. Before $z approx 2 times 10^6$ light and gas erase every trace. Between that and $z approx 5 times 10^4$ Compton scattering still brings the photons into balance with the electrons, but cannot create enough new ones, and a $mu$ distortion remains. Later, only a $y$ distortion is made.
#func("distortion_amplitudes(c, r),  late_y_distortion(c, r)")[
  The first gives $mu$ and $y$ from the damping of sound waves, the cooling of the gas, and nuclear decays. The second gives $y$ from hot gas in galaxy clusters. `thermalization_distortions` solves the photon equation itself, without precomputed branching ratios.
]
#cell("mu")
#cell("firas", fig: 74%)
The signal of hot gas in galaxies is hundreds of times stronger than the one from the early universe. The package does not use ready-made shapes for the solution: photon production, Compton scattering and the expansion are solved on a grid of frequencies.

== Photons put into the spectrum

A decaying particle can add photons and not only heat. `photons` takes lines (`PhotonLine`), decays into two photons (`PhotonDecay`) and any spectrum (`PhotonSpectrum`). A line that is added late stays visible; one added early is spread out:
#cell("inject", fig: 74%)

== Large distortions

If the release is not small, the spectrum changes the way in which light scatters, and the universe before the release was another one: with colder photons, more baryons for each photon, and neutrinos that count for less today.
#func("large_distortion(c, r; heat),  bbn_before_release(c, released)")[
  The first solves the full equation for a heating rate `heat(z)`, a fraction of the photon energy per unit $z$. The second gives the light elements of that universe.
]
#cell("large")

== Distortions over the sky

The distortion is not the same in every direction. Regions that are hotter or denser heat and cool at another rate, and motion and gravity shift their light.
#func("distortion_spectra(c, r; lmax, f_NL, heat)")[
  Spectra of $mu$ and $y$ over the sky, with each other and with the temperature and polarization. With `f_NL` the heat of the small waves follows the large waves. `heat(z)` is further heat that follows the dark matter.
]
#cell("sky", fig: 74%)
The whole spectrum is solved for each wave, on a grid of frequencies, from $z = 4 times 10^6$ to today. The dip is a change of sign.

// ======================================================================== 10
= The cosmic infrared background

Dust in galaxies absorbs starlight and shines in the infrared. The model puts galaxies into halos and gives the spectra between any two frequencies and with CMB lensing.
#func("CIBHalos(c, r),  CIBModel(; T0, β, ...),  cib_spectra(halos, model; ν, ℓs)")[
  `CIBHalos` is the slow part and serves any number of models. The default parameters of `CIBModel` are those of Planck 2013 results XXX. `sum(s)[i, a, b]` is the spectrum at `ℓs[i]` between the frequencies `a` and `b`. The constant noise of the galaxies has to be added.
]
#cell("cib")
#cell("cibfig", fig: 92%)

// ======================================================================== 11
= Second order

Gravity is not linear, so the CMB is a little non-Gaussian even if the universe began perfectly Gaussian. This signal imitates primordial non-Gaussianity and has to be known to measure it.
#func("intrinsic_bispectrum(c, r; ℓmax, polarization),  fisher_fNL(b)")[
  The first solves the Einstein and Boltzmann equations at second order and returns the bispectrum. The second gives the bias `f_NL` on a measurement of the local shape and the error `σ`. Small `ℓmax` runs on a laptop. `ℓmax = 2000` needs a server for about six hours.
]
#cell("bispectrum")
The equations contain all products of two first-order fields, recombination that runs faster in dense places, polarization, and the bending and delay of light on the way.
`standard_results().fNL_bias` holds the values for every $ell_max$ up to 2000 in the standard cosmology, computed in advance:
#cell("table", fig: 74%)

Dark energy with another $w(a)$ is followed as a field, also at second order. `second_order_evolution` gives the waves themselves, and its two first-order waves can be of different kinds:
#cell("kinds")

// ======================================================================== 12
= Derivatives and fits to data

== Exact derivatives

The whole package can be differentiated automatically, through the differential equations. There is no step size to choose.
#cell("ad")
The rows are the sound horizon and $sigma_8$, the columns $h$, $Omega_b h^2$ and $Omega_c h^2$.

== A forecast

With exact derivatives a Fisher forecast is a few lines. The information in the temperature spectrum of a sky without noise is $F_(i j) = sum_ell (2 ell + 1)\/2 thin partial_i ln C_ell thin partial_j ln C_ell$:
#cell("fisher")

== A fit to DESI

#func("Posterior(loglikelihood; priors...),  sample_posterior(p; n, warmup, chains)")[
  A likelihood is any function of named parameters. The sampler is the No-U-Turn sampler of AdvancedHMC.jl, which uses the gradient. Trust a result if `rhat` is below 1.01.
]
#cell("fit")
`supernova_χ²`, `planck_lite_χ²` and `planck_lowℓ_χ²` are used in the same way, and the terms can be added. The data files are public and not part of the package.

== Maps of the sky

Cosmic.jl calculates spectra. Maps on the sphere are the work of #link("https://github.com/JuliaAstro/Healpix.jl")[Healpix.jl], which reads the files of Planck. `Examples/planck_map.jl` uses both: from two half-mission maps of SMICA and their mask to a power spectrum beside the prediction. Simulated skies come back from the same steps without a bias, to 0.1 to 0.4 % in every bin above $ell = 30$.

== On a graphics card

With `using KernelAbstractions, CUDA` the projection of the CMB spectra and the kernel of induced gravitational waves can run on a GPU:
```julia
cmb_spectra(c, r; backend = CUDABackend())
```

// ======================================================================== 13
= How far to trust it

Two kinds of checks stand behind the numbers in this manual.

*Against other codes*, all run at high accuracy for the same cosmology:
#align(center, table(columns: 3, stroke: none, align: (left, left, left), inset: 5pt,
  table.hline(stroke: 0.6pt),
  [*quantity*], [*largest difference*], [*with*],
  table.hline(stroke: 0.4pt),
  [age of the universe], [2 parts in $10^9$], [CLASS],
  [sound horizon $r_d$], [0.002 %], [CAMB],
  [T and E spectra, $30 <= ell <= 2000$], [0.03 %], [CAMB, CLASS],
  [T and E spectra, $ell < 30$], [0.1 %], [CAMB, CLASS],
  [B from lensing], [0.08 %], [CAMB],
  [linear matter spectrum], [0.003 %], [CAMB],
  [HMcode-2020], [0.07 %], [CAMB],
  [helium], [0.01 %], [PRIMAT],
  [$mu$ and $y$ with the heating of CLASS], [0.02 %], [CLASS],
  table.hline(stroke: 0.6pt)))

*Against nothing but physics.* Two codes can share a mistake, so the tests also use statements that are exact.
- The energy in a distorted CMB spectrum equals the heat that was put in, to 3 parts in $10^8$.
- A cold neutron decays with its measured lifetime, slowed down only by its own motion, $1 - 3/2 thin T\/m_n$. At one common temperature, neutrons and protons are in the equilibrium that their masses demand, to 4 parts in $10^5$ at 1 #MeV.
- As long as atoms are in equilibrium with the light, the number of free electrons follows from the Saha equation, to 1 part in $10^6$.
- Matter that grows without pressure follows the growth equation, to 3 parts in $10^5$.
- Halos of all masses together are as clustered as the matter they are made of.
- Light axions of $10^(-28)$ and $10^(-26)$ eV give the same matter spectrum when every swing of their field is followed until today, to 0.1 %.

#figure(image("../src/assets/checks.png", width: 100%), caption: [Results beside data and beside other calculations. Planck: the default parameters without any fit. DESI: the measured distances, a w₀wₐ universe fitted to DESI and the Pantheon+ supernovae (line) and the default universe (dashed); below, the data against the line. Axions: 5 % of the critical density, against the same universe with none. Last row: an asymmetry that begins in the electron neutrinos, helium for thermal neutrinos with the asymmetry $xi$, and dark matter that is partly axions, partly decaying or both.])

== What is not included

- An axion that swings fast while gravity is already modified is refused.
- Second order works in flat space. Dark energy may have any $w(a)$ on one side of $-1$.
- Graphics cards take over the projection of flat CMB spectra and the kernel of induced gravitational waves. The differential equations are solved on the processor.
- The late $y$ distortion counts the gas in halos and the gas heated by reionization, not the gas that shocks between the halos.
- The pressure of gas in halos, the non-linear matter spectrum and the infrared galaxies rest on fits to simulations or data. They are as good as those fits.

== Run this manual yourself

All cells are in `docs/manual/cells.jl`, and `run_cells.jl` in the same folder runs them.

// ======================================================================== 15
= How long it takes

Seconds for each example of this manual, on 16 threads of a server that was busy with other work. The first use of a function includes its compilation.
#timings()

== If something goes wrong

- *An input that makes no sense* is refused with a message that says what is allowed. Masses of neutrinos are in eV, those of warm dark matter in keV, those of particles in #MeV.
- *"The integrator stopped"* means that the equations have no solution with these parameters, for example a model of gravity that becomes unstable.
- *More accuracy*: `reltol` of `solve_perturbations`, `nk` and `lmax_γ` of the spectra. The defaults keep the errors below those in the table of chapter 14.
- *The first call is slow* because Julia compiles it. Keep the session open.

// ======================================================================== 16
= The papers behind the code

What was taken from each of them is listed by subject on the page "References" of the documentation. If you use a part of Cosmic.jl in a paper, please cite the work behind that part as well.

#set text(size: 8.5pt)
#bibliography("../src/refs.bib", title: none, full: true, style: "american-physics-society")
