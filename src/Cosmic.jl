"""
    Cosmic

A cosmology library in pure Julia, following Baumann's *Cosmology* and
Dodelson & Schmidt's *Modern Cosmology*.

The package is built in layers, each resting on the one below:

1. `constants.jl`      -- CODATA constants, internal Mpc/c=1 unit system
2. `species.jl`        -- energy components: γ, ν (massless and massive), CDM,
                          baryons, curvature, dark energy with arbitrary w(a)
3. `background.jl`     -- E(a), distances, times, conformal time
4. `thermodynamics.jl` -- recombination, x_e(z), optical depth, visibility
5. `perturbations.jl`  -- the Boltzmann hierarchy
6. `observables.jl`    -- P(k), σ₈, growth, CMB C_ℓ

The organising idea is that a cosmology is a *list of species*, each of which
knows only its own ρ(a). Everything above the species layer is generic in the
composition, so a new component costs one method rather than a new struct in
every file.
"""
module Cosmic

include("constants.jl")
include("derivatives.jl")
using .Constants

include("species.jl")
include("background.jl")
include("curvature.jl")
include("modified_gravity.jl")
include("bbn.jl")
include("bbn_thermal.jl")
include("neff.jl")
include("bbn_expansion.jl")
include("neutrino_qke.jl")
include("neutrino_decoupling.jl")
include("neutrino_asymmetry.jl")
include("hyrec.jl")
include("thermodynamics.jl")
include("nuclear_deposition.jl")
include("perturbations.jl")
include("chain_solver.jl")
include("gauges.jl")
include("observables.jl")
include("gstar.jl")
include("halos.jl")
include("inflation.jl")
include("sigw.jl")
include("sigw_plasma.jl")
include("kinetic_decoupling.jl")
include("freeze_out.jl")
include("axions.jl")
include("sterile.jl")
include("pbh.jl")
include("second_order.jl")
include("cmb.jl")
include("second_order_neutrinos.jl")
include("second_order_solver.jl")
include("lensing.jl")
include("planck.jl")
include("distance_data.jl")
include("nonlinear.jl")
include("hmcode.jl")
include("cib.jl")
include("eft.jl")
include("tensors.jl")
include("vectors.jl")
include("distortions.jl")
include("compton_kernel.jl")
include("photon_injection.jl")
include("thermalization.jl")
include("large_distortions.jl")
include("distortion_sky.jl")
include("posterior.jl")
include("standard.jl")

# Species and composition
export Species, ρ_over_ρc0, w, Ω0
export Photons, MasslessNeutrinos, MassiveNeutrinos, ColdDarkMatter, Baryons,
    Curvature, AbstractDarkEnergy, CosmologicalConstant, W0WaDarkEnergy,
    GeneralDarkEnergy
export photons_from_Tcmb, massless_neutrinos, massive_neutrino, fermi_dirac_ρ
export NeutrinoDistribution, FermiDirac, TabulatedNu, degenerate_Neff_factor, nu_ρ_integral
export warm_dark_matter, LightAxion, DecayingCDM, DecayRadiation, QuintessenceDE

# Background
export Cosmology, cosmology
export E, E_z, H, H_Mpc, ℋ, scale_factor, redshift
export get_species, get_all_species
export Ω_b, Ω_c, Ω_γ, Ω_k, Ω_m, Ω_de, Ω_ν, Ω_r
export hubble_distance, hubble_time
export comoving_distance, transverse_comoving_distance, angular_diameter_distance,
    luminosity_distance, distance_modulus, comoving_volume
export age, lookback_time, conformal_time, conformal_time_today
export z_equality, scale_factor_of_time, ρ_matter, ρ_radiation

# Thermodynamics
export DarkMatterScattering, T_dark_matter
export RecombinationSolution, recombination, saha_x_e, saha_x_H, saha_state
export Reionization, no_reionization, reionization_x_e, τ_reio, z_reio_from_τ
export Injection, no_injection, injection_rate
export TraceNuclearHistory, trace_nuclear_history, nuclear_deposition_rate,
    nuclear_heating_rate
export x_e, T_matter, n_e, n_H_of_z, f_He, α_H, α_He
export optical_depth, drag_optical_depth, recombination_optical_depth, visibility, dτ_dz, τ_dot, z_star, z_drag
export R_baryon, sound_speed, sound_horizon, r_drag, r_star, θ_star
export bbn_density_response, bbn_expansion_modes, bbn_χ², BBN_OBSERVED
export bbn, bbn_mc, rate_from_S_factor, BBNSolution, Y_He_bbn, primordial_bbn, weak_rate, T_nu_over_T_gamma, NUCLIDES, detailed_balance
export thermal_weak_correction, generate_thermal_cache
export qed_pressure, qed_energy_density, neff, N_eff_sm, nu_temperatures, scale_factor_at
export ThermalRelic, DecayingRelic
export FlavorDensityHistory, load_flavor_density_history, standard_qke_history, neutrino_decoupling, asymmetric_neutrino_decoupling, neutrino_degeneracy,
    validate_flavor_density_history, flavor_density_matrix, flavor_count,
    qke_photon_temperature, qke_scale_variable, qke_scale_factor,
    qke_neutrino_temperature,
    qke_occupation, qke_neff, qke_distribution

# Perturbations
export PerturbationSolution, BackgroundCache, solve_perturbations, initial_conditions
export δ_cdm, θ_cdm, δ_baryon, θ_baryon, δ_photon, δ_neutrino, δ_matter, δ_matter_comoving, δ_matter_total_comoving, Θ, Φ, Ψ
export MassiveNuGrid

# Observables
export MatterPowerSpectrum, matter_power_spectrum, bao_k_grid, transfer, power,
    dimensionless_power, primordial_power, top_hat_window, σ_R, σ8,
    growth_factor, growth_rate
export HalofitSpectrum, halofit_power, nonlinear_scale
export HMcodeSpectrum, hmcode_power
export EFTSpectrum, eft_power, p22, p13

# CMB
export CMBSpectra, cmb_spectra, D_ℓ, SourceFunction, source_function, PrimordialMatrix
export InflatonSpectrum, inflaton_spectrum, inflation_background, tensor_power
export SIGWSpectrum, sigw_spectrum, Ω_gw_rd, sigw_monochromatic, sigw_ΔNeff
export PlasmaHistory, sigw_kernel
export sigw_spectrum_ng, sigw_hybrid, sigw_gnl_factor, sigw_omega_g_kernel
export sigw_Z_connected, sigw_C_connected, sigw_f4_reducible, sigw_gnl_reducible
export g_star_ρ, g_star_s, horizon_temperature
export axion_density, axion_density_after_inflation, axion_isocurvature, sterile_neutrinos, axion_mass, axion_decay_constant, topological_susceptibility
export free_streaming_k, acoustic_k, KineticDecoupling, decoupling_transfer, relic_density, thermal_cross_section, minimal_halo_mass, halo_mass_function, σ_M
export PBHAbundance, pbh_abundance, pbh_β, pbh_moments
export pbh_β_ng, pbh_compaction_variances
export BAOData, load_bao, bao_prediction, bao_χ², SupernovaData, load_supernovae, supernova_χ²
export PlanckLite, load_planck_lite, planck_lite_bandpowers, planck_lite_χ²
export PlanckLowℓ, load_planck_lowℓ, planck_lowℓ_χ²
export LensedCMBSpectra, lensed_cmb_spectra, lensed_from_cls
export second_order_evolution, intrinsic_bispectrum, fisher_fNL, IntrinsicBispectrum, reduced_bispectrum,
    multipole_nodes
export TensorPerturbationSolution, solve_tensor_perturbations, tensor_h, tensor_hdot
export TensorSourceFunction, TensorCMBSpectra, vector_cmb_spectra, solve_vector_perturbations, tensor_cmb_spectra

export Posterior, FlatPrior, GaussianPrior, physical, unbounded, log_posterior, log_posterior_gradient, parameter_names,
    sample_posterior
export standard_results

# Spectral distortions
export CIBModel, CIBHalos, CIBSpectra, cib_spectra
export late_y_distortion, distortion_amplitudes, μ_distortion, y_distortion, g_distortion,
    distortion_spectrum, firas_chi2, heating_rate, silk_heating_rate,
    damping_scale, adiabatic_cooling_rate,
    FIRAS_μ_limit, FIRAS_y_limit, PIXIE_μ_target
export thermalization_grid, solve_thermalization, distortion_from_spectrum, H_dc, g_dc_exact, K_emission,
    thermalization_distortions, large_distortion, distortion_spectra, bbn_before_release, PhotonLine, PhotonDecay, PhotonSpectrum, chluba_J_y, chluba_J_mu, chluba_J_vis
export single_electron_compton_kernel, thermal_compton_kernel,
    minimum_compton_momentum, compton_frequency_bounds,
    compton_detailed_balance_residual

# Gauges
export Gauge, Newtonian, Synchronous, Comoving, UniformDensity, SpatiallyFlat
export gauge_shift, δ_species, θ_species
export curvature_ℛ, curvature_ζ, bardeen_Φ, bardeen_Ψ

# --- precompilation workload -------------------------------------------------
# The first `cosmology()` in a fresh session otherwise pays a multi-minute
# just-in-time cost: the recombination and perturbation ODE solves force Julia
# to compile the OrdinaryDiffEq solver stack on the spot. Running that path here,
# inside `@compile_workload`, bakes the compiled methods into the package's
# precompile cache. An installed package pays this once per Julia and package
# version, a few minutes at `Pkg.add` time.
#
# That precompile is repaid on every later session, but it is charged again each
# time this source tree changes — so while actively developing the package, turn
# the workload off with
#
#     using PrecompileTools; PrecompileTools.set_preferences!(Cosmic, "precompile_workload" => false)
#
# (writes LocalPreferences.toml; set it back to `true` before tagging a release).
using PrecompileTools: @setup_workload, @compile_workload
@setup_workload begin
    @compile_workload begin
        try
            c = cosmology(; h=0.7)
            rec = recombination(c)
            solve_perturbations(c, BackgroundCache(c, rec), 0.1)
            few = (; lmax=50, ℓs=[2, 20, 50], kmax=0.01)
            cmb_spectra(c, rec; few...)
            tensor_cmb_spectra(c, rec; few...)
            vector_cmb_spectra(c, rec; few...)
            lensed_cmb_spectra(c, rec; lmax=30, dl_buffer=100, kmax=0.05)
            σ8(matter_power_spectrum(c, rec; kmax=0.5, nk=12))
            standard_results()
        catch e
            @warn "the install-time compilation stopped early; the package works, its first calls are slower" e
        end
    end
end

end # module
