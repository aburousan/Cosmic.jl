@testset "cosmic infrared background" begin
    c = cosmology(h=0.67, Ω_b=0.049, Ω_c=0.265, Yp=0.2457)
    rec = recombination(c)
    H = CIBHalos(c, rec; nz=12, nM=32)
    m = CIBModel()
    ν, ℓs = [217.0, 545.0, 857.0], [100, 1000, 3000]
    s = cib_spectra(H, m; ν, ℓs)
    @test all(>(0), sum(s)) && all(>(0), s.φ) && all(>(0), s.mean)
    @test sum(s) ≈ permutedims(sum(s), (1, 3, 2))
    # nearly the same galaxies at neighbouring frequencies, never more than fully correlated
    ρ(i, a, b) = sum(s)[i, a, b] / sqrt(sum(s)[i, a, a] * sum(s)[i, b, b])
    @test all(ρ(i, 2, 3) > ρ(i, 1, 3) for i in 1:3) && all(ρ(i, a, b) <= 1 for i in 1:3, a in 1:3, b in 1:3)
    # quadratic in the luminosity, linear against lensing
    t = cib_spectra(H, CIBModel(L0=2m.L0); ν, ℓs)
    @test sum(t) ≈ 4sum(s) && t.φ ≈ 2s.φ && t.mean ≈ 2s.mean
    # colour corrections multiply the intensities
    q = [1.119, 1.068, 0.995]
    t = cib_spectra(H, m; ν, ℓs, colour=q)
    @test t.mean ≈ q .* s.mean && t.φ ≈ s.φ .* q' && sum(t) ≈ sum(s) .* reshape(q * q', 1, 3, 3)
    # the spectral shape is continuous with its slope where the two parts meet
    let Td = 30.0, f(ν) = log(Cosmic._cib_sed(m, exp(ν), Td))
        q = 3 + m.β + m.γ
        x0 = log(Cosmic.find_zero(x -> x + q * expm1(-x), (1.0, 20.0)) * Td / 0.0479924307)
        @test f(x0) ≈ 0 atol = 1e-8
        @test f(x0 + 1e-4) - f(x0) ≈ f(x0) - f(x0 - 1e-4) atol = 1e-7
        @test ForwardDiff.derivative(f, x0 + 1e-3) ≈ -m.γ rtol = 1e-10
    end
    # derivatives reach the model and the cosmology
    g = ForwardDiff.derivative(δ -> sum(cib_spectra(H, CIBModel(; δ); ν, ℓs))[2, 2, 2], 3.6)
    @test g ≈ (sum(cib_spectra(H, CIBModel(δ=3.601); ν, ℓs))[2, 2, 2] - sum(cib_spectra(H, CIBModel(δ=3.599); ν, ℓs))[2, 2, 2]) / 2e-3 rtol = 1e-5
    for bad in (() -> CIBModel(T0=-1.0), () -> CIBModel(β=NaN), () -> cib_spectra(H; ν=[-1.0]), () -> cib_spectra(H; ℓs=[0]), () -> cib_spectra(H; ν, colour=[1.0]),
        () -> CIBHalos(c, rec; Mmin=1e16, Mmax=1e10))
        @test_throws ArgumentError bad()
    end
end

@testset "one-loop matter spectrum" begin
    # P ∝ 1/k²: the loops are known exactly, (P₂₂ + P₁₃)/P = 55π²/392 · k³P/2π². The range of k cuts them by O(kmin/k).
    c = cosmology(; m_ν=[0.0, 0.0, 0.0], Yp=0.2457)
    lk = collect(range(log(1e-3), log(1e3); length=100))
    spectrum(f) = (δ = [sqrt(f(exp(x)) / primordial_power(c, exp(x))) for x in lk];
        MatterPowerSpectrum(c, 0.0, lk, δ, Cosmic.TransferTable(lk, δ)))
    P = spectrum(identity)
    loops(k) = (p22(P, k; rtol=1e-8) + p13(P, k; rtol=1e-9)) / power(P, k) / k
    @test 2loops(2.0) - loops(1.0) ≈ 55π^2 / 392 rtol = 1e-3
    # The resummed damping of the wiggles and the loops must not count the motion of the long waves twice:
    # at small k²Σ² the result is that of plain perturbation theory
    L = matter_power_spectrum(c, recombination(c); kmin=1e-4, kmax=10.0)
    e, plain = eft_power(L), eft_power(L; ir_resum=false)
    @test 50 < e.Σ2 < 75
    for k in (0.02, 0.05)
        @test power(e, k) ≈ power(plain, k) rtol = 5e-4
    end
    @test power(eft_power(L; cs2=2.0, ir_resum=false), 0.1) - power(plain, 0.1) ≈ -0.04 * power(L, 0.1) rtol = 1e-8
    @test p22(L, 0.1) > 0 > p13(L, 0.1)
    # a spectrum that misses the scales of the damping, and two that do not belong together
    @test_throws ArgumentError eft_power(matter_power_spectrum(c, recombination(c); kmin=0.2, kmax=2.0, nk=20))
    @test_throws ArgumentError hmcode_power(L; P_total=matter_power_spectrum(c, recombination(c); z=1.0, kmax=10.0, nk=40))
end

@testset "sigma integration knots" begin
    # sigma_R integrates a piecewise-linear transfer function. Every log-k
    # knot must be an explicit quadrature breakpoint; otherwise adaptive
    # error estimates drift with grid density and contaminate f*sigma8.
    c = cosmology(Yp=0.24568, m_ν=Float64[])
    logk = collect(range(log(1e-4), log(0.7); length=13))
    # jagged, but falling as k² on large scales like every real spectrum
    delta = [(isodd(i) ? 0.7 + 0.1i : 2.0 + 0.2i) * min(1, (exp(x) / 0.02)^2) for (i, x) in enumerate(logk)]
    interp = Cosmic.linear_interpolation(logk, delta;
        extrapolation_bc=Cosmic.Line())
    P = MatterPowerSpectrum(c, 0.0, logk, delta, interp)
    R = 8.0 / c.h
    integrand(x) = begin
        k = exp(x)
        dimensionless_power(P, k) * top_hat_window(k * R)^2
    end
    reference = sqrt(sum(quadgk(integrand, logk[i], logk[i + 1]; rtol=1e-10)[1]
                         for i in 1:(length(logk) - 1)))
    @test σ_R(P, R; rtol=1e-8) ≈ reference rtol = 1e-9
end

FULL_TESTS && @testset "HMcode-2020 (CAMB-validated)" begin
    # The non-linear boost P_HMcode/P_lin, validated against CAMB's own
    # mead2020 (halofit.f90) to <0.5% across 0.05 < k[h] < 10. These pins
    # guard the halo-model chain -- in particular the formation-redshift
    # concentration: it must solve g(a_f) = g(z)·δc/σ(γM) for a_f, NOT use
    # the g_f/g_z proxy that assumes g ∝ a. The proxy dropped the g(z)≈0.78
    # growth-suppression factor, under-concentrating small haloes ~28% and
    # deflating P(k) by ~9% at k ≈ 8 h/Mpc (the concentration shapes the
    # NFW window only at high k), which these high-k pins would catch.
    c = cosmology(m_ν=Float64[], Yp=0.24568)
    r = recombination(c; hydrogen=:hyrec)
    P = matter_power_spectrum(c, r; z=0.0, kmin=1e-4, kmax=80.0, nk=400)
    hm = hmcode_power(P)
    h = c.h
    @test power(hm, 1.0h) / power(P, 1.0h) ≈ 5.669 rtol = 0.01
    @test power(hm, 3.0h) / power(P, 3.0h) ≈ 19.107 rtol = 0.01
    @test power(hm, 8.0h) / power(P, 8.0h) ≈ 39.318 rtol = 0.01
    # concentration boosted above the base B = 5.196 for an early-forming
    # small halo (the fix; the old g∝a proxy sat far lower here)
    @test Cosmic._concentration(hm, 1e11, hm.par.B) > 15.0
    # flat-ΛCDM Dolag factor is identically 1 (no wCDM/curvature)
    @test Cosmic._hmcode_growth(c, 0.0).ginf_ratio ≈ 1.0 atol = 1e-9
end

FULL_TESTS && @testset "baryons in HMcode against CAMB" begin
    # CAMB 1.6.5 mead2020 and mead2020_feedback, HMCode_logT_AGN = 7.8, z = 0, k = 1, 5, 10 /Mpc
    c = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, N_eff=3.044, Yp=0.2454, A_s=2.1e-9, n_s=0.965,
        m_ν=[0.0, 0.0, 0.0])
    P = matter_power_spectrum(c, recombination(c); kmax=30.0)
    k = [1.0, 5.0, 10.0]
    gravity, gas = hmcode_power(P), hmcode_power(P; logT_AGN=7.8)
    @test power.(Ref(gravity), k) ≈ [832.17155, 60.446183, 14.750435] rtol = 3e-3
    @test power.(Ref(gas), k) ./ power.(Ref(gravity), k) ≈ [0.936923, 0.847867, 0.906010] rtol = 2e-3
    @test dimensionless_power(gas, 1.0) ≈ power(gas, 1.0) / 2π^2
end

@testset "halofit with massive neutrinos" begin
    # Massive neutrinos carry Ω_rel, not Ω, and a model may hold several of
    # them, so the halofit background must sum Ω0 over the species. Reading
    # a single `.Ω` threw a FieldError and took halofit down for every
    # cosmology with a neutrino mass -- which is the default one. The
    # coefficient tests above all run massless, so nothing caught it.
    # This targets `_halofit_background` directly rather than going through
    # matter_power_spectrum: the massive-ν hierarchy makes a full P(k) solve
    # minutes-long, and the defect lives entirely in this one function.
    # Explicit Yp, as the neighbouring tests do: the default Yp=:bbn solves
    # the whole 62-reaction network, which this test has no use for.
    c = cosmology(m_ν=[0.06, 0.0, 0.0], Yp=0.24568)
    @test !isempty(get_all_species(c, MassiveNeutrinos))
    bg = Cosmic._halofit_background(c, 0.0)   # threw a FieldError before
    # Σm_ν = 0.06 eV ⇒ Ω_ν h² = 0.06/93.14, so f_ν = Ω_ν/Ω_m ≈ 4.5e-3
    Ω_ν = (0.06 / 93.14) / c.h^2
    @test bg.fν ≈ Ω_ν / Ω_m(c) rtol = 0.02
    @test 0.0 < bg.fν < 0.05
    # a massless model must give exactly zero
    c0 = cosmology(m_ν=Float64[], Yp=0.24568)
    @test Cosmic._halofit_background(c0, 0.0).fν == 0.0
    # the density parameters themselves stay sane
    @test 0.0 < bg.Ω_m < 1.0
    @test bg.Ω_m + bg.Ω_v ≈ 1.0 atol = 1e-3
end

FULL_TESTS && @testset "HMcode massive-ν total matter (CAMB-validated)" begin
    # The halo model runs on the cold (cdm+baryon) spectrum; the total-matter
    # nonlinear P(k) is reconstructed as P_cb^NL·(P_mm^lin/P_cb^lin), the
    # neutrinos carrying their (scale-dependent, → f_cb² at high k) linear
    # suppression through unchanged. Validated against CAMB mead2020 with
    # Σmν = 0.15 eV to <0.25% across 0.05 < k[h] < 8; here we pin Cosmic's
    # own nonlinear total/cold ratio to the CAMB total/cold ratio.
    c = cosmology(m_ν=[0.15, 0.0, 0.0], Yp=0.24568)   # 1 massive + 2 massless
    r = recombination(c; hydrogen=:hyrec)
    Pc = matter_power_spectrum(c, r; z=0.0, kmin=1e-4, kmax=80.0, nk=250)
    Pt = matter_power_spectrum(c, r; z=0.0, kmin=1e-4, kmax=80.0, nk=250, total=true)
    hm_c = hmcode_power(Pc)                 # cold output (P_total defaults to Pc)
    hm_t = hmcode_power(Pc; P_total=Pt)     # total-matter reconstruction
    h = c.h
    ratio(k) = power(hm_t, k) / power(hm_c, k)
    @test ratio(0.1h) ≈ 0.9833 rtol = 0.005
    @test ratio(1.0h) ≈ 0.9779 rtol = 0.005
    @test ratio(8.0h) ≈ 0.9776 rtol = 0.005   # → f_cb² high-k limit
    # passing the cold spectrum as its own total is the identity (massless path)
    @test power(hmcode_power(Pc; P_total=Pc), 1.0h) == power(hm_c, 1.0h)
    # massless cosmology: total spectrum is bit-identical to cold
    cml = cosmology(m_ν=Float64[], Yp=0.24568)
    rml = recombination(cml; hydrogen=:hyrec)
    Pcl = matter_power_spectrum(cml, rml; z=0.0, kmin=1e-4, kmax=5.0, nk=60)
    Ptl = matter_power_spectrum(cml, rml; z=0.0, kmin=1e-4, kmax=5.0, nk=60, total=true)
    @test Pcl.δm == Ptl.δm
end
