"""
CMB spectral distortions: μ, y, the temperature shift g, and the residual (r-type)
distortion, by the exact Green's-function / PCA method of Chluba & Jeong (2014).

The CMB is a blackbody to ~1e-4. The residual is not noise: it records how much
energy entered the photon bath and *when*, because whether an injection
thermalizes into a blackbody, a μ-distortion, or a y-distortion depends on the
redshift at which it happened. The physics is in `docs/src/spectral_distortions.md`.

# No approximation

Earlier versions of this file used a sharp μ/y visibility split. That is gone. The
branching between distortion types is now taken from the *exact* thermalization
Green's function G_th(x, z) that Chluba computed with CosmoTherm by solving the full
photon Boltzmann equation (Compton + double Compton + bremsstrahlung). The
redshift-dependent branching ratios J_T(z), J_y(z), J_μ(z) and the residual PCA
eigenvectors E_k(z) -- the projection of G_th onto the orthonormalised
(G, M, Y_SZ) spectral basis (Chluba & Jeong 2014, App. A) -- are shipped in
`data/FIRAS_branching_ratios.dat`, and the matching spectral shapes in
`data/FIRAS_distortions_shapes.dat`. They were computed for a standard baryon density and expansion history.

The heating history is computed here from first principles: Silk damping of
acoustic modes (reproducing CLASS's `noninjection_rate_acoustic_diss` integrand
exactly) plus adiabatic cooling of the baryons.

The distortion amplitudes are then

    X = ∫ dz  J_X(z)  (dQ/dz)/ργ,    X ∈ {g, y, μ, residual_k}

CLASS 3.3.4 (`sd_branching_approx = exact`) gives the same μ and y to 0.03% and the same residual
amplitudes to 0.3%. The
temperature shift g is UV-sensitive (it draws on the thermalization-era heating
above z ≈ 1e6, where CLASS switches to a separate WKB treatment) and is reproduced
only approximately; it is a monopole shift, absorbed into the definition of T_CMB,
and not an observable.
"""

using QuadGK: quadgk
using Interpolations: interpolate, Gridded, Linear

# --- Data tables (cosmology-independent, lazily loaded) ---------------------

const _DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))
const _BRANCHING = Ref{Any}(nothing)
const _SHAPES = Ref{Any}(nothing)
const _FIRAS = Ref{Any}(nothing)

"Read a CLASS distortions .dat file (skip comments and the leading `Nrows Ncols` line)."
function _read_class_dat(path)
    lines = filter(l -> !startswith(strip(l), "#") && !isempty(strip(l)), readlines(path))
    reduce(vcat, [permutedims(parse.(Float64, split(strip(l)))) for l in lines[2:end]])
end

"""
Branching ratios J_T(z), J_y(z), J_μ(z) and residual eigenvectors E_k(z), as
interpolants over log(1+z). Columns of the data file: z, J_T, J_y, J_μ, E_1..E_6.

The eigenvectors of the file are unit vectors over its rows, and the signals S_k contain the step Δln z of
these rows. As functions under an integral over ln z the eigenvectors are therefore E_k/Δln z.
"""
function _branching()
    if _BRANCHING[] === nothing
        M = _read_class_dat(joinpath(_DATA_DIR, "FIRAS_branching_ratios.dat"))
        lnz = log.(M[:, 1] .+ 1)
        itp(col) = interpolate((lnz,), M[:, col], Gridded(Linear()))
        nE = size(M, 2) - 4
        M[:, 5:end] ./= log(M[2, 1] / M[1, 1])
        _BRANCHING[] = (
            z=M[:, 1], zmin=M[1, 1], zmax=M[end, 1],
            J_T=itp(2), J_y=itp(3), J_mu=itp(4),
            E=[itp(4 + k) for k in 1:nE], nE=nE,
        )
    end
    _BRANCHING[]
end

"""
Change of the intensity 2hν³/c² n(x) in 10⁻²⁶ W/(m² Hz sr), x = hν/kT, for a unit temperature shift g, distortion y and
chemical potential μ. μ is at fixed photon number, which takes the 1/2.1923 = π²/18ζ(3).
"""
function _distortion_shapes(ν_GHz, Tcmb)
    K = Constants
    x = 2π * K.ħ_SI * ν_GHz * 1e9 / (K.k_B_SI * Tcmb)
    G = 1e26 * 4π * K.ħ_SI * (ν_GHz * 1e9)^3 / K.c_SI^2 * x * exp(-x) / expm1(-x)^2
    (G=G, Y=G * (x * coth(x / 2) - 4), M=G * (π^2 / (18 * K.ζ3) - 1 / x))
end

"Temperature (K) of the CMB for which the residual signals are tabulated."
const _SHAPES_TCMB = 2.7255

"""
Residual signals S_k(ν) for the CMB of temperature `_SHAPES_TCMB`, as
interpolants over frequency in GHz. Units: 10⁻¹⁸ W/(m² Hz sr).
"""
function _shapes()
    if _SHAPES[] === nothing
        M = _read_class_dat(joinpath(_DATA_DIR, "FIRAS_distortions_shapes.dat"))
        ν = M[:, 1]
        nS = size(M, 2) - 4
        _SHAPES[] = (νmin=ν[1], νmax=ν[end], S=[_smooth_table(ν, M[:, 4+k]) for k in 1:nS], nS=nS)
    end
    _SHAPES[]
end

"FIRAS monopole uncertainty σ(ν) in 10⁻²⁶ W/(m² Hz sr), from Fixsen et al. 1996."
function _firas()
    if _FIRAS[] === nothing
        M = _read_class_dat(joinpath(_DATA_DIR, "FIRAS_nu_delta_I.dat"))
        _FIRAS[] = (ν=M[:, 1], σ=M[:, 2])
    end
    _FIRAS[]
end

# --- Heating sources --------------------------------------------------------

"""
    silk_heating_rate(c, rec, z)

Fractional heating rate (dQ/dz)/ρ_γ from Silk damping of acoustic modes,
reproducing CLASS's `noninjection_rate_acoustic_diss` integrand exactly
(Chluba, Khatri & Sunyaev 2012):

    (dQ/dz)/ργ = ∫ dk  4 A²  k  Δ²_ℛ(k)  e^{-2k²/k_D²}  · 𝒟(z)

    A    = 1 / (1 + 4f_ν/15)                        neutrino anisotropic-stress factor
    Δ²_ℛ = A_s (k/k_pivot)^(n_s-1)                  dimensionless primordial spectrum
    𝒟(z) = 1/(H κ̇) · [16/15 + R²/(1+R)] / [6(1+R)]   how fast the damping scale sweeps

k_D falls as the diffusion length grows, so the heating at redshift z probes P(k) at
k ≈ k_D(z). In the μ era that is k ~ 10²–10⁴ /Mpc -- scales no other observable
reaches, which is why a μ measurement constrains inflation.

The baryons that move with the light make the waves slower, and the energy of a wave, like its frequency times its conserved
action, falls as (1+R)^(-1/2). This factor is left out in CLASS; `baryon_loading = false` leaves it out here too.
"""
function silk_heating_rate(c::Cosmology, rec::RecombinationSolution, z;
    kmin=0.12, kmax=1.0e6, baryon_loading=true)
    _check_recombination(c, rec)
    a = scale_factor(z)
    R = R_baryon(c, a)
    Hz = H_Mpc(c, a)                       # proper H in 1/Mpc
    κ̇ = -τ_dot(rec, a)                     # a nₑ σ_T in 1/Mpc (CLASS index_th_dkappa)
    𝒟 = 1 / (Hz * κ̇) * (16 / 15 + R^2 / (1 + R)) / (6 * (1 + R))   # Mpc²
    kD = damping_scale(c, rec, a)

    # f_ν counts every free-streaming relativistic species. A 0.06 eV neutrino is
    # radiation throughout the distortion eras, so leaving out the massive slots
    # (as an earlier version did) lowers f_ν from 0.409 to 0.315 in the default
    # cosmology and overstates the heating by 4%. ρ_radiation takes the 3P share of
    # each massive species; CLASS defines the same number as 1 - ρ_γ/ρ_r.
    f_ν = 1 - (Ω_γ(c) / a^4) / ρ_radiation(c, a)
    A = 1 / (1 + 4 * f_ν / 15)

    # Integrate in u = k/k_D, not k. The envelope e^{-2u²} sits at u ~ 1 whatever
    # k_D is, and k_D sweeps five decades with redshift (0.3/Mpc near recombination,
    # 4000/Mpc in the μ era). A fixed k-grid that resolves the envelope in the μ
    # era misses it entirely near recombination -- the adaptive quadrature then
    # samples only k ≫ k_D, sees zero, and reports zero heating, silently killing
    # the whole y-era signal. In u the integrand is always well sampled. The upper
    # cap u = 10 is where e^{-2u²} ≈ 1e-87; nothing physical lives beyond it.
    integrand(u) = begin
        k = u * kD
        4 * A^2 * k * primordial_power(c, k) * exp(-2 * u^2) * 𝒟 * kD / (baryon_loading ? sqrt(1 + R) : 1)
    end
    lo = kmin / kD
    hi = min(kmax / kD, 10.0)
    hi <= lo && return 0.0
    _integral(integrand, lo, hi; rtol=1e-8)
end

"""
    damping_scale(c, rec, a)

Photon diffusion (Silk) wavenumber k_D, in CLASS's k_D = 2π/r_d normalisation
(envelope e^{-2k²/k_D²}):

    k_D⁻² = ∫₀^a da'/(a'³ H nₑ σ_T) · [16/15 + R²/(1+R)]/[6(1+R)]

Checked against CLASS's `r_d` (index_th_r_d): agrees to <0.5% across 10³ < z < 10⁶.
"""
function damping_scale(c::Cosmology, rec::RecombinationSolution, a; rtol=1e-6)
    _check_recombination(c, rec)
    integrand(a′) = begin
        z′ = redshift(a′)
        R = R_baryon(c, a′)
        ne = n_e(rec, z′) * Constants.Mpc_SI^3          # 1/Mpc³
        (16 / 15 + R^2 / (1 + R)) / (6 * (1 + R)) /
        (a′^3 * H_Mpc(c, a′) * ne * Constants.σ_T_Mpc2)
    end
    inv_kD2 = _integral(integrand, 1e-8, a; rtol)
    1 / sqrt(inv_kD2)
end

"""
    adiabatic_cooling_rate(c, rec, z)

Fractional heating (dQ/dz)/ργ from baryon cooling -- a *negative* source. The
baryons cool adiabatically as (1+z)² and, while Compton coupling holds, drain heat
from the photons: the one guaranteed source of the opposite sign to Silk damping.

    (dQ/dz)/ργ = -(3/2) N_tot k_B [2T_m - dT_m/dln(1+z)] / ργ · 1/(1+z),   N_tot = nₑ + n_H + n_He

The bracket is T_γ while the gas has the temperature of the light, and it goes to zero below z ≈ 150, when the gas cools on its own. What the gas of
the reionized universe gives to the light is in [`late_y_distortion`](@ref), and the rate here is zero for z < 30.
Dark matter that scatters on the gas takes heat from it in the same way, with its own temperature.
"""
function adiabatic_cooling_rate(c::Cosmology, rec::RecombinationSolution, z)
    _check_recombination(c, rec)
    ργ_SI = Constants.a_rad_SI * (c.Tcmb * (1 + z))^4
    nH = n_H_of_z(c, z)
    N_tot = nH * (1 + f_He(c) + x_e(rec, z))
    z < 30 && return zero(N_tot / ργ_SI)
    l = log(1 + z)
    drain(T) = 2T(l) - ForwardDiff.derivative(T, l)
    heat = N_tot * drain(l -> T_matter(rec, expm1(l)))
    if rec.dm !== nothing
        heat += Ω_c(c) * Constants.ρ_crit_SI(c.h) * (1 + z)^3 * Constants.c_SI^2 / (rec.dm.model.m * _GeV_SI) *
                drain(l -> T_dark_matter(rec, expm1(l)))
    end
    -(3 / 2) * heat * Constants.k_B_SI / ργ_SI / (1 + z)
end

"""
    injection_heating_rate(c, rec, z)

Fractional heating (dQ/dz)/ρ_γ from the [`Injection`](@ref) that `rec` was computed with.
While the gas is ionized all the deposited energy ends in the photons; later only the part
that heats the gas, (1 + 2x_e)/3, is counted.
"""
function injection_heating_rate(c::Cosmology, rec::RecombinationSolution, z, inj=rec.injection)
    _check_recombination(c, rec)
    _has_injection(inj) || return 0.0
    # the barrier keeps the compiler from unrolling nested adaptive integrals, which takes minutes
    T = typeof(H_SI(c, z))
    t = inj.Γ_dec > 0 ? convert(T, Base.inferencebarrier(age)(c, z))::T * Constants.Gyr_SI : zero(T)
    χ = (1 + 2 * min(x_e(rec, z), 1.0)) / 3
    ργ = Constants.a_rad_SI * (c.Tcmb * (1 + z))^4
    χ * injection_rate(inj, c, z, t) / (ργ * H_SI(c, z) * (1 + z))
end

"""
    heating_rate(c, rec, z; silk = true, cooling = true, nuclear = true, injection = true, baryon_loading = true)

Total fractional heating rate (dQ/dz)/ρ_γ: the guaranteed sources and the energy injection
of `rec`.
"""
function heating_rate(c::Cosmology, rec::RecombinationSolution, z;
    silk=true, cooling=true, nuclear=true, injection=true, nuclear_history=nothing, baryon_loading=true)
    q = injection ? injection_heating_rate(c, rec, z) : 0.0
    silk && (q += silk_heating_rate(c, rec, z; baryon_loading))
    cooling && (q += adiabatic_cooling_rate(c, rec, z))
    nuclear && (q += nuclear_heating_rate(c, rec, z; history=nuclear_history))
    q
end

# --- Distortion amplitudes --------------------------------------------------

"""
    distortion_amplitudes(c, rec; silk = true, cooling = true, nuclear = true, injection = true, baryon_loading = true)

Compute all spectral-distortion amplitudes at once by convolving the heating
history with the exact branching ratios:

    X = ∫ dz  J_X(z)  (dQ/dz)/ργ

Returns a NamedTuple `(g, y, μ, residual)` where `residual` is the vector of PCA
residual amplitudes μ_k. The integral runs over the redshift range of the
branching-ratio table (z ≈ 10³–5×10⁶), which brackets the μ and y eras. The ratios are
linear between the rows of the table, so each interval gets its own Gauss rule of `order`
points, shared by all the components.
"""
function distortion_amplitudes(c::Cosmology, rec::RecombinationSolution;
    silk=true, cooling=true, nuclear=true, injection=true, baryon_loading=true, order=3)
    br = _branching()
    nh = nuclear ? trace_nuclear_history(c, rec) : nothing
    l = log.(br.z .+ 1)
    x, w = gauss(order)
    lz = [(l[i] + l[i+1] + (l[i+1] - l[i]) * t) / 2 for i in 1:length(l)-1 for t in x]
    wz = [(l[i+1] - l[i]) / 2 * t for i in 1:length(l)-1 for t in w]
    q = zeros(typeof(first(wz) * heating_rate(c, rec, exp(lz[1]) - 1; silk, cooling, nuclear, injection,
        baryon_loading, nuclear_history=nh)), length(lz))
    Threads.@threads for i in eachindex(lz)
        z = exp(lz[i]) - 1
        q[i] = wz[i] * (z + 1) * heating_rate(c, rec, z; silk, cooling, nuclear, injection,
            baryon_loading, nuclear_history=nh)
    end
    conv(J) = sum(J(lz[i]) * q[i] for i in eachindex(lz))
    (g=conv(br.J_T), y=conv(br.J_y), μ=conv(br.J_mu), residual=[conv(Ek) for Ek in br.E])
end

"μ chemical-potential distortion. Planck-cosmology ΛCDM ≈ 2e-8; FIRAS |μ| < 9e-5."
μ_distortion(c::Cosmology, rec::RecombinationSolution; kws...) =
    distortion_amplitudes(c, rec; kws...).μ

"y (Compton) distortion from the pre-recombination sources. FIRAS |y| < 1.5e-5."
y_distortion(c::Cosmology, rec::RecombinationSolution; kws...) =
    distortion_amplitudes(c, rec; kws...).y

"Temperature-shift (g-type) amplitude. A monopole shift, absorbed into T_CMB."
g_distortion(c::Cosmology, rec::RecombinationSolution; kws...) =
    distortion_amplitudes(c, rec; kws...).g

# --- Distortion spectrum ----------------------------------------------------

"""
    distortion_spectrum(c, rec, ν_GHz; y_late = 0, kws...)

The spectral distortion ΔI(ν) in 10⁻²⁶ W/(m² Hz sr), summing every component:

    ΔI(ν) = g·G_T(ν) + y·Y_SZ(ν) + μ·M_μ(ν) + Σ_k μ_k S_k(ν)

The residual sum Σ μ_k S_k is the r-type distortion -- the part of the signal that
is neither a pure μ, y, nor temperature shift, and which distinguishes energy-
release *histories* rather than just totals. Its signals S_k are tabulated for 68 to 639 GHz at 2.7255 K, and in
hν/kT for another temperature; other frequencies are an error. `ν_GHz` may be a scalar or array.
`y_late` adds the distortion by hot gas in the late universe, from [`late_y_distortion`](@ref),
for non-relativistic electrons.
"""
function distortion_spectrum(c::Cosmology, rec::RecombinationSolution, ν_GHz; y_late=0.0, kws...)
    amp = distortion_amplitudes(c, rec; kws...)
    sh = _shapes()
    t = c.Tcmb / _SHAPES_TCMB
    function _one(ν)
        s = _distortion_shapes(ν, c.Tcmb)
        sh.νmin <= ν / t <= sh.νmax || throw(ArgumentError(
            "the residual distortion is tabulated from $(sh.νmin * t) to $(sh.νmax * t) GHz, not at $ν"))
        # the table is in 1e-18 W/m²/Hz/sr
        amp.g * s.G + (amp.y + y_late) * s.Y + amp.μ * s.M +
        1e8 * t^3 * sum(amp.residual[k] * sh.S[k](ν / t) for k in 1:sh.nS)
    end
    ν_GHz isa Number ? _one(ν_GHz) : _one.(ν_GHz)
end

# --- Observational constraints ----------------------------------------------

"""
    firas_chi2(c, rec; kws...)

Size of the predicted distortion in units of the COBE/FIRAS errors (Fixsen et al.
1996): Σ_i [ΔI(ν_i)/σ_i]², at the best temperature of the blackbody, which is fitted to the same data. The
correlations between the channels and the Galactic foreground, also fitted there, are not included. A ΛCDM distortion is ~4 orders of magnitude below the
FIRAS noise, so this is ≪ 1 -- FIRAS does not constrain standard cosmology, which
is exactly why a next-generation spectrometer (PIXIE) is the goal.
"""
function firas_chi2(c::Cosmology, rec::RecombinationSolution; kws...)
    f = _firas()
    G = [_distortion_shapes(ν, c.Tcmb).G for ν in f.ν] ./ f.σ
    ΔI = distortion_spectrum(c, rec, f.ν; kws...) ./ f.σ
    sum(abs2, ΔI .- G .* (sum(ΔI .* G) / sum(abs2, G)))
end

# Observational limits, for convenience.
const FIRAS_μ_limit = 9e-5      # 95% CL, Fixsen et al. 1996
const FIRAS_y_limit = 1.5e-5    # 95% CL
const PIXIE_μ_target = 1e-8     # forecast sensitivity
