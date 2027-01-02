@testset "wrong input is refused" begin
    c = cosmology()
    rec = recombination(c)
    for kw in ((; h=67.66), (; h=NaN), (; Ω_b=0.0), (; Ω_c=-0.1), (; Ω_k=NaN), (; Tcmb=2725.5), (; N_eff=-1.0), (; N_eff=:derivd),
        (; m_ν=[-0.06, 0.0, 0.0]), (; m_ν=[NaN, 0.0, 0.0]), (; Yp=1.5), (; Yp=:bnn), (; τ_n=-878.4), (; A_s=-2e-9),
        (; n_s=NaN), (; k_pivot=0.0), (; w0=NaN), (; m_wdm=-1.0, Ω_wdm=0.1), (; ξ_ν=NaN), (; ξ_ν=[0.1, Inf, 0.0]), (; ξ_νe=NaN), (; φ0_scf=NaN),
        (; Ω_wdm=0.1, m_wdm=1.0, T_wdm=Inf), (; ν_dist=qke_distribution(standard_qke_history(), 1), ξ_ν=0.2))
        @test_throws ArgumentError cosmology(; kw...)
    end
    for kw in ((; lmax=1), (; ℓs=[0, 1]), (; ℓs=[20, 2]), (; ℓs=[2, 2]), (; ℓs=[2, 900]), (; ℓs=Int[]), (; kmax=1e-4), (; nk=50),
        (; nη=30), (; lmax_γ=1), (; ic=:adiabtic))
        @test_throws ArgumentError cmb_spectra(c, rec; merge((; lmax=50), kw)...)
    end
    # the recombination of another universe gives a spectrum that looks right
    other = cosmology(h=0.6)
    @test_throws ArgumentError cmb_spectra(other, rec; lmax=50)
    @test_throws ArgumentError matter_power_spectrum(other, rec)
    @test BackgroundCache(cosmology(n_s=0.9), rec) isa BackgroundCache      # the primordial spectrum does not enter
    closed = cosmology(Ω_k=-0.02)
    @test_throws ArgumentError cmb_spectra(closed, recombination(closed); lmax=50, nk=2000)
    @test_throws ArgumentError matter_power_spectrum(c, rec; kmin=0.0)
    @test_throws ArgumentError matter_power_spectrum(c, rec; kmin=1.0, kmax=0.1)
    @test_throws ArgumentError σ8(matter_power_spectrum(c, rec; kmax=0.1, nk=12))
    @test_throws ArgumentError solve_perturbations(c, rec, -0.1)
    @test_throws ArgumentError tensor_cmb_spectra(c, rec; r=-0.1)
    @test_throws ArgumentError vector_cmb_spectra(c, rec; A_v=-1.0)
    @test_throws ArgumentError lensed_cmb_spectra(c, rec; lmax=-1)
    @test_throws ArgumentError relic_density(c; m=1e5, σv=-2e-26)
    @test_throws ArgumentError Y_He_bbn(0.0224, -2.0)
    @test_throws ArgumentError sigw_spectrum(k -> -0.01, c; kmin=1e6, kmax=2e6, nk=3)
    # two values of one thing, or a density below zero
    @test_throws ArgumentError cosmology(ξ_ν=0.1, ν_dist=FermiDirac(0.0))
    @test_throws ArgumentError cosmology(ΔN_eff=-4.0)
    @test_throws ArgumentError Y_He_bbn(0.02242, 3.044; w0=NaN)
    # a cache of another universe, in all three solvers
    bg = BackgroundCache(c, rec)
    heavy = cosmology(Ω_c=0.15)
    for f in (solve_perturbations, solve_tensor_perturbations, solve_vector_perturbations)
        @test_throws ArgumentError f(heavy, bg, 0.001)
        @test_throws ArgumentError f(c, bg, -0.001)
    end
    # a mode solved to z = 99 has no value today
    early = solve_perturbations(c, bg, 0.001; a_end=0.01)
    @test isfinite(δ_matter_comoving(early, 0.01))
    for f in (δ_matter_comoving, δ_cdm, Φ, Ψ)
        @test_throws ArgumentError f(early, 1.0)
    end
    @test_throws ArgumentError Cosmic.source_function(c, bg, early)
    @test_throws ArgumentError Θ(early, -1, 0.01)
    @test_throws ArgumentError Θ(early, early.lmax_γ + 1, 0.01)
    @test_throws ArgumentError σ8(matter_power_spectrum(c, rec; kmin=0.05, kmax=1.0, nk=40))
    @test_throws ArgumentError Cosmic.bao_k_grid(rec, 1e-4, 1.0; per_decade=0.0, per_decade_bao=0.0)
    @test_throws ArgumentError Cosmic.bao_k_grid(rec, 1e-4, 1.0; per_decade=1e20, per_decade_bao=1e20)
    # the braiding of this model has no solution back to early times
    @test_throws ErrorException stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 1.0))
    # no free observer moves with dark matter that scatters
    pushed = BackgroundCache(c, recombination(c; scattering=DarkMatterScattering(m=1.0, σ0=1e-25)))
    drag = solve_perturbations(c, pushed, 0.1; a_end=1e-3)
    @test_throws ArgumentError gauge_shift(drag, 1e-3, Synchronous)
    @test isfinite(δ_matter_comoving(drag, 1e-3))
end

@testset "one universe is never used for another" begin
    c, other = cosmology(), cosmology(Ω_c=0.30, h=0.70)
    rec = recombination(other)
    for f in (BackgroundCache, CIBHalos, cmb_spectra, lensed_cmb_spectra, tensor_cmb_spectra, vector_cmb_spectra, matter_power_spectrum,
        distortion_amplitudes, firas_chi2, late_y_distortion, thermalization_distortions)
        @test_throws ArgumentError f(c, rec)
    end
    for f in (silk_heating_rate, adiabatic_cooling_rate, heating_rate, nuclear_heating_rate, nuclear_deposition_rate, growth_factor, growth_rate)
        @test_throws ArgumentError f(c, rec, 1e4)
    end
    @test_throws ArgumentError damping_scale(c, rec, 1e-4)
    @test_throws ArgumentError intrinsic_bispectrum(c, rec; ℓmax=50)
    # nor does a calculation in between change a universe
    before = (age(c), r_drag(recombination(c)))
    bbn(ω_b=0.03); recombination(other)
    @test (age(c), r_drag(recombination(c))) == before
end

@testset "derivatives and limits that once were wrong" begin
    base(; kw...) = cosmology(; h=0.67, Yp=0.245, kw...)
    # warm dark matter is matter, not neutrinos
    @test Cosmic.Ω_ν(base(Ω_c=0.06, Ω_wdm=0.2, m_wdm=2.0)) ≈ Cosmic.Ω_ν(base()) rtol = 1e-12
    for f in (ξ -> Cosmic.nu_f0(FermiDirac(ξ), 1000.0), ξ -> Cosmic.nu_ρ_integral(1.0, FermiDirac(ξ)), ξ -> Cosmic.Ω_ν(base(ξ_ν=ξ)))
        @test ForwardDiff.derivative(f, 0.1) ≈ (f(0.1 + 1e-4) - f(0.1 - 1e-4)) / 2e-4 rtol = 1e-6 atol = 1e-12
    end
    @test Cosmic._electron_neutrino_xi(base(m_ν=Float64[], ν_dist=FermiDirac(0.1))) == 0.1
    # an asymmetry of neutrinos that are not there changes nothing
    @test cosmology(; N_eff=0.0, m_ν=Float64[], ξ_ν=0.2).Yp ≈ cosmology(; N_eff=0.0, m_ν=Float64[]).Yp rtol = 1e-12
    @test E(base(N_eff=0.0), 1e-6) ≈ E(base(N_eff=1e-9), 1e-6) rtol = 1e-9
    # the distance to a near object is D_H z
    for z in (1e-16, 1e-12, 1e-6)
        @test comoving_distance(base(), z) ≈ hubble_distance(base()) * z rtol = 1e-5
    end
    @test top_hat_window(-5.0) == top_hat_window(5.0)
    # the lensing of the quadrupole alone
    @test Cosmic._natural_spline([2.0], [3.0])(2.0) == 3.0
    # α_M before the first node of the table, for M*² = 1 + 0.01a
    c = cosmology()
    mg = stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 0.1exp(x), M_star2=x -> 1 + 0.01exp(x)))
    for x in (-17.0, -14.0, -10.0, -1.0)
        @test Cosmic._planck_mass_run(mg, x) ≈ 0.01exp(x) / (1 + 0.01exp(x)) rtol = 1e-6
    end
    # closed space: Φ₀ = sin(βχ)/(β sin χ) up to the antipode, through the switch to the series near the origin
    for r in (0.01, 0.033, 1.0, 2.0, 3.0, 3.13)
        P = Cosmic._hyperspherical_bessels(1, 3.0, 2, r)
        @test P[1][1] ≈ (1 + 2cos(2r)) / 3 atol = 1e-9
        @test P[3][1] ≈ -8cos(2r) / 3 atol = 1e-7
    end
    @test Cosmic._hyperspherical_bessels(1, 3.0, 2, Float64(π))[1][1] ≈ 1 atol = 1e-9
    @test_throws ArgumentError Cosmic._hyperspherical_bessels(1, 3.5, 2, 0.01)
end

@testset "extreme triangles, momenta and samples" begin
    # Wigner symbols: the closed form for zero magnetic numbers, and the sum rule ∑ (2j₃+1)(…)² = 1
    for l in (2, 20, 100, 200)
        @test Cosmic._wigner3j(l, l, l, 0, 0, 0)^2 ≈ Cosmic._wigner3j000_squared(l, l, l) rtol = 1e-9
    end
    for (l1, l2, m1, m2) in ((3, 4, 2, -1), (40, 35, 11, -20), (90, 70, -45, 30))
        @test sum((2l + 1) * Cosmic._wigner3j(l1, l2, l, m1, m2, -m1 - m2)^2 for l in abs(l1 - l2):l1+l2) ≈ 1 rtol = 1e-10
    end
    @test Cosmic._wigner3j(2, 2, 2, 1, 1, -2) ≈ -sqrt(3 / 35) rtol = 1e-14
    # a very short side keeps its direction
    t = Cosmic.SecondOrderTriangle(1e-16, 1.0, 1.0)
    @test t.cos1 ≈ 5e-17 atol = 1e-20
    @test t.sin1 ≈ 1
    t = Cosmic.SecondOrderTriangle(3.0, 4.0, 5.0)
    @test [t.cos1, t.sin1, t.cos2, t.sin2] ≈ [0.6, 0.8, 0.8, 0.6] rtol = 1e-14
    # time steps that never get to today
    c = cosmology()
    bg = BackgroundCache(c, recombination(c))
    for kw in ((; dτ=0.0), (; early=0.0), (; growth=0.9), (; a_start=0.0))
        @test_throws ArgumentError Cosmic.SecondOrderTimes(bg; kw...)
    end
    # neutrinos with a hot tail: the modes see all the energy of the background
    hot = TabulatedNu(q -> exp(-q / 5) / 625, q -> -q / 5)
    G = Cosmic.MassiveNuGrid(14; dist=hot)
    @test sum(G.w .* G.q .^ 3 .* G.f0) ≈ nu_ρ_integral(0.0, hot) rtol = 1e-6
    @test sum(G.w .* G.q .^ 3 .* G.f0 .* G.dlnf0) ≈ -4nu_ρ_integral(0.0, hot) rtol = 1e-5
    @test_throws ArgumentError Cosmic.MassiveNuGrid(10; dist=TabulatedNu(q -> 1 / (1 + q)^5, q -> -5q / (1 + q)))
    # the order of the wavenumbers does not change the energy
    s = SIGWSpectrum([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [1e-9, 2e-9, 1e-9])
    r = SIGWSpectrum([2.0, 3.0, 1.0], [2.0, 3.0, 1.0], [2e-9, 1e-9, 1e-9])
    @test sigw_ΔNeff(r, c) == sigw_ΔNeff(s, c) > 0
    @test_throws ErrorException Cosmic._sigw_mean(rng -> NaN, 100, 2)
    @test_throws ArgumentError Cosmic._sigw_mean(rng -> 1.0, 0, 2)
    K = Cosmic._plasma_kernel(Cosmic.RadiationHistory(1.0), 1.0, (0.8, 1.2); dx=0.03, x_c=25.0)
    @test isfinite(K(1.0, 1.1))
    @test_throws ArgumentError K(2.0, 2.0)
    # the support of a narrow spectrum has the width of the spectrum
    for w in (1e-3, 0.3)
        lo, hi = Cosmic._sigw_support(k -> Float64(abs(log(k / 1.1030787448822155)) < w), 0.1, 10.0)
        @test log(hi / lo) ≈ 2w rtol = 1e-6
    end
    # one-loop kernel: the slope at equal momenta is 2/63
    @test ForwardDiff.derivative(Cosmic._f13, 1.0) ≈ 2 / 63
    @test (Cosmic._f13(1 + 1e-4) - Cosmic._f13(1 - 1e-4)) / 2e-4 ≈ 2 / 63 rtol = 1e-5
    # both orders of perturbation theory expand the recombination fit around the same densities
    @test all(iszero, Cosmic._swift_offsets(cosmology(h=1.0, Ω_b=0.02242, Ω_c=0.14175 - 0.02242, Yp=0.246738546372, N_eff=3.046, m_ν=[0.0, 0.0, 0.0])) .|> x -> round(x; digits=12))
    @test Cosmic._softplus(750.0) == 750 && Cosmic._log_expm1(Cosmic._softplus(3.0)) ≈ 3
end

@testset "posteriors and NUTS" begin
    priors = (; h=FlatPrior(0.5, 0.9), ε=[GaussianPrior(1.0, 0.1), FlatPrior(-1.0, 2.0)])
    p = Posterior(θ -> -(θ.h - 0.7)^2 / 2e-4 - θ.ε[1] * θ.ε[2]^2; priors...)
    @test length(p) == 3
    @test Cosmic.parameter_names(p) == ["h", "ε[1]", "ε[2]"]
    θ = (h=0.68, ε=[1.05, 0.3])
    x = unbounded(p, θ)
    @test physical(p, x).h ≈ 0.68 && physical(p, x).ε ≈ θ.ε
    # the density of x integrates the prior to one
    for q in (FlatPrior(-1.0, 3.0), GaussianPrior(0.3, 2.0))
        @test quadgk(t -> exp(log_posterior(Posterior(_ -> 0.0; a=q), [t])), -40, 0, 40)[1] ≈ 1
    end
    f, g = LogDensityProblems.logdensity_and_gradient(p, x)
    @test f ≈ log_posterior(p, x) ≈ LogDensityProblems.logdensity(p, x)
    @test LogDensityProblems.dimension(p) == 3
    @test g ≈ [(log_posterior(p, x .+ 1e-5 .* (1:3 .== i)) - log_posterior(p, x .- 1e-5 .* (1:3 .== i))) / 2e-5 for i in 1:3] rtol = 1e-6
    for bad in (() -> FlatPrior(1, 1), () -> GaussianPrior(0, 0), () -> FlatPrior(0, Inf), () -> Posterior(_ -> 0.0),
        () -> Posterior(_ -> 0.0; a=3), () -> unbounded(p, (h=0.95, ε=[1, 0.3])), () -> unbounded(p, (; h=0.6)),
        () -> log_posterior(Posterior(_ -> NaN; a=FlatPrior(0, 1)), [0.0]))
        @test_throws ArgumentError bad()
    end
    # a correlated Gaussian cut by the prior: moments against a direct integral
    ℓ(a, b) = -(a^2 - 1.6a * b + b^2) / (2 * 0.36)
    q = Posterior(θ -> ℓ(θ.a, θ.b); a=FlatPrior(0.0, 6.0), b=GaussianPrior(0.0, 2.0))
    weight(a, b) = exp(ℓ(a, b) - b^2 / 8)
    norm, first_ = (quadgk(a -> a^i * quadgk(b -> weight(a, b), -12, 0, 12)[1], 0, 1, 6)[1] for i in 0:1)
    r = sample_posterior(q; n=4000, warmup=1000, chains=4, seed=3)
    @test all(<(1.01), r.rhat) && r.divergences <= 4
    @test r.mean[1] ≈ first_ / norm atol = 5 * r.std[1] / sqrt(r.ess[1])
    # parameters without a universe have probability zero, and the sampler goes on; a mistake at the start is an error
    cut(θ) = θ.a < 0.3 ? throw(ArgumentError("no such universe")) : -θ.a^2 / 2
    q = Posterior(cut; a=FlatPrior(-5.0, 5.0))
    @test log_posterior(q, unbounded(q, (; a=0.1))) == -Inf
    @test_throws ArgumentError sample_posterior(q; n=100, warmup=100, chains=1)
    r = sample_posterior(q; n=4000, warmup=1000, chains=2, start=(; a=0.5), seed=5)
    half = quadgk(a -> exp(-a^2 / 2), 0.3, 5.0)[1]
    @test minimum(r.samples) >= 0.3
    @test r.mean[1] ≈ quadgk(a -> a * exp(-a^2 / 2), 0.3, 5.0)[1] / half atol = 0.06
    # the package's own likelihood: one supernova-like distance measures h
    d0 = angular_diameter_distance(cosmology(h=0.7, Yp=0.2457), 1.0)
    w = Posterior(θ -> -((angular_diameter_distance(cosmology(; h=θ.h, Yp=0.2457), 1.0) / d0 - 1) / 0.01)^2 / 2; h=FlatPrior(0.5, 0.9))
    @test abs(Cosmic.log_posterior_gradient(w, unbounded(w, (; h=0.7)))[2][1]) < 1
end

@testset "every parameter reaches the results" begin
    # the change that a scaling law asks for, and a change of some size where there is none
    observe(c) = (r = recombination(c); s = cmb_spectra(c, r; lmax=250, ℓs=[2, 220]);
        (s.TT[2], s.EE[1], f_He(c), σ8(matter_power_spectrum(c, r; nk=40, kmax=1.0))))
    base = observe(cosmology())
    change(; kw...) = observe(cosmology(; kw...)) ./ base .- 1
    A = change(A_s=2.105e-9 * 1.01)
    @test A[1] ≈ 0.01 rtol = 1e-6
    @test A[2] ≈ 0.01 rtol = 1e-6
    @test A[3] == 0
    @test A[4] ≈ sqrt(1.01) - 1 rtol = 1e-6
    for kw in ((; h=0.683), (; Ω_b=0.0495), (; Ω_c=0.263), (; Ω_k=0.01), (; Tcmb=2.75), (; N_eff=3.1), (; ΔN_eff=0.1),
        (; m_ν=[0.12, 0.0, 0.0]), (; ξ_ν=0.1), (; w0=-0.9), (; wa=0.1), (; n_s=0.975))
        d = change(; kw...)
        @test all(x -> 1e-5 < abs(x) < 0.3, d[[1, 2, 4]])
    end
end

@testset "results computed in advance" begin
    # the tables must be what the functions give now, or they have to be generated again
    s = standard_results()
    c = cosmology()
    rec = recombination(c)
    @test s.cosmology.A_s == c.A_s && s.cosmology.h == c.h
    x = cmb_spectra(c, rec; lmax=5500, ℓs=[2, 30, 1000], lensing=true, kmax=40 * 5500 / 14000)
    for (i, l) in enumerate(x.ℓ), X in (:TT, :EE, :TE)
        j = findfirst(==(l), s.unlensed.ℓ)
        j === nothing || @test getfield(x, X)[i] ≈ getfield(s.unlensed, X)[j] rtol = 2e-4
    end
    @test power(matter_power_spectrum(c, rec; nk=60), 0.05) ≈ power(s.matter_power, 0.05) rtol = 2e-3
    t = tensor_cmb_spectra(c, rec; r=0.01, ℓs=[2, 80])
    @test t.BB ≈ [s.tensor.BB[findfirst(==(l), s.tensor.ℓ)] for l in t.ℓ] rtol = 1e-3
    @test s.lensed.ℓ == 2:2500 && all(>(0), s.lensed.BB)
    d = thermalization_distortions(c, rec)
    @test d.x ≈ s.distortion.x
    @test maximum(abs, d.x .^ 3 .* (d.Δn .- s.distortion.Δn)) < 1e-4 * maximum(abs, d.x .^ 3 .* d.Δn)
    @test s.fNL_bias.ℓmax == 2:2000 && all(>(0), s.fNL_bias.σ_TE)
end
