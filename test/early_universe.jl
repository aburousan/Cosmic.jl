@testset "power-law inflation" begin
    # H ∝ e^{-εN} with a constant speed of sound is solved by Hankel functions
    for ε in (0.01, 0.1), cs in (1.0, 0.1)
        bg = Cosmic.InflationBackground(60.0, N -> sqrt(2ε), N -> ε, N -> 0.0, N -> 1e-5 * exp((1 - ε) * N))
        k, ν = bg.aH(25.0) / cs, 1.5 + ε / (1 - ε)
        y = cs * k / bg.aH(60.0) / (1 - ε)
        exact = k^3 / 2π^2 * y / (4π * cs * k) * Cosmic.gamma(ν)^2 * (2 / y)^2ν / (exp(120.0) * 2ε / cs^2)
        @test Cosmic._evolve_mode(bg, k; cs=N -> cs) ≈ exact rtol = 1e-4
    end
    # with a changing speed of sound the answer does not depend on where the vacuum is set
    bg = Cosmic.InflationBackground(60.0, N -> sqrt(0.02), N -> 0.01, N -> 0.0, N -> 1e-5 * exp(0.99N))
    cs(N) = 0.5 + 0.3tanh((N - 20) / 3)
    for N in (18.0, 20.0, 22.0)
        early, late = (Cosmic._evolve_mode(bg, bg.aH(N); cs, sub_horizon) for sub_horizon in (400.0, 50.0))
        @test late ≈ early rtol = 1.5e-4
    end
end

@testset "mass function of black holes" begin
    count(l) = (ν = l / 0.1; ν^3 * exp(-ν^2 / 2))
    @test Cosmic._pbh_fraction(count, 0.55, 4.0, 0.36; power=2) / Cosmic._pbh_fraction(count, 0.55, 4.0, 0.36) ≈
          0.62345 rtol = 1e-4
    c = cosmology(Yp=0.2457)
    p = pbh_abundance(k -> 0.008 * exp(-log(k / 1e6)^2 / 0.5), c; kmin=1e5, kmax=1e8, nk=80)
    lnM = log.(p.M_H)
    @test sum((p.f[i] + p.f[i+1]) / 2 * abs(lnM[i+1] - lnM[i]) for i in 1:79) ≈ p.f_pbh rtol = 2e-3
    @test p.f_evaporated == 0
    light = pbh_abundance(k -> 0.008 * exp(-log(k / 1e17)^2 / 0.5), c; kmin=1e15, kmax=1e19, nk=40)
    @test light.f_evaporated > 10light.f_pbh
end

FULL_TESTS && @testset "non-Gaussian induced waves" begin
    c = cosmology(Yp=0.2457)
    # a leg made of two waves reaches twice the wavenumber of the spectrum: waves at 2.5 times the peak exist,
    # as they do with the kernel of pure radiation, which has no such limits
    narrow(k) = 2.1e-3 * exp(-log(k / 1e7)^2 / 2 / 0.05^2)
    kw = (; kmin=5e6, kmax=2e7, ks=[2.5e7], f_NL=2.0)
    plasma = sigw_spectrum_ng(narrow, c; kw...).Ωh²[1]
    radiation = sigw_spectrum_ng(narrow, c; kw..., g_factor=k -> Cosmic._gw_dilution(c, k, nothing) /
        Cosmic._gw_dilution(c, k, k -> 1.0)).Ωh²[1]
    @test plasma ≈ radiation rtol = 0.15
    # the connected diagram, from an independent parametrization of the same integral
    broad(k) = exp(-log(k)^2 / 2 / 0.3^2)
    for (k, old) in ((0.5, 7.205e-2), (1.0, 5.345e-2), (1.5, 1.377e-2))
        Ω, err = sigw_C_connected(broad, k; f_NL=1.0, ksupp=(0.05, 20.0), N=2_000_000)
        @test Ω ≈ old rtol = 0.03
        @test err < 0.015Ω
    end
end

@testset "primordial spectrum & inflaton" begin
    # An arbitrary primordial override must replace the power law everywhere.
    c = cosmology(m_ν=Float64[], Yp=0.24568)
    @test Cosmic.primordial_power(c, 0.05) ≈ c.A_s
    feat(k) = 3e-9 * (k / 0.05)^(-0.03)
    cf = cosmology(m_ν=Float64[], Yp=0.24568, primordial=feat)
    @test Cosmic.primordial_power(cf, 0.02) ≈ feat(0.02)

    # Inflaton V = ½m²φ²: the exact Mukhanov–Sasaki evolution must land on the
    # slow-roll attractor n_s = 1 − 2/N, r = 8/N at the pivot (N = 55).
    m = 6e-6
    V(φ) = 0.5 * m^2 * φ^2
    dV(φ) = m^2 * φ
    s = inflaton_spectrum(V, dV; φ0=16.0, N_pivot=55.0, k_pivot=0.05,
        decades_below=0.6, decades_above=0.6, per_decade=8, sub_horizon=25.0)
    @test s.n_s ≈ 1 - 2 / 55 atol = 0.003
    @test s.r ≈ 8 / 55 atol = 0.02
    @test s.A_s > 0
    # the computed spectrum must flow through primordial_power
    ci = cosmology(m_ν=Float64[], Yp=0.24568, primordial=s)
    @test Cosmic.primordial_power(ci, 0.05) ≈ s.A_s rtol = 1e-6

    # the gravitational waves come from the same potential
    @test Cosmic._tensor_primordial(ci, nothing, nothing)(0.03) ≈ tensor_power(s, 0.03)
    @test Cosmic._tensor_primordial(ci, 0.1, nothing)(0.05) ≈ 0.1 * s.A_s rtol = 1e-6
    @test Cosmic._tensor_primordial(cf, 0.1, 0.0)(0.05) ≈ 0.1 * feat(0.05)
    @test_throws ArgumentError Cosmic._tensor_primordial(ci, nothing, 0.0)

    # EFT sound speed: Δ²_ζ = H²/(8π²εc_s) at leading order, so constant
    # c_s = 0.5 doubles A_s and halves r (up to O(ε) slow-roll corrections
    # that the exact solver legitimately includes)
    s5 = inflaton_spectrum(V, dV; φ0=16.0, N_pivot=55.0, k_pivot=0.05,
        decades_below=0.6, decades_above=0.6, per_decade=8,
        sub_horizon=25.0, cs=N -> 0.5)
    @test s5.A_s / s.A_s ≈ 2 rtol = 0.06
    @test s5.r / s.r ≈ 0.5 rtol = 0.06
    @test s5.n_s ≈ s.n_s atol = 0.002
    # superluminal c_s violates causality and must be refused
    @test_throws ErrorException inflaton_spectrum(V, dV; φ0=16.0, cs=N -> 1.17)
    @test_throws ArgumentError inflaton_spectrum(V, dV; φ0=16.0, dlncs=N -> 0.1)
    for v in (-1.5, 0.0, 0.5)       # not inflating, at rest, and uphill until it turns
        @test_throws ArgumentError inflation_background(V, dV; φ0=16.0, φ0_dot=v)
    end
end

@testset "PBH abundance (Young–Musco–Byrnes)" begin
    # monochromatic moments have closed forms: σ² = (16/81)A[W̃(1)T(1)]²
    # for P = Aδ(ln k/k*) at r_m = 1/k*, and μ²/σ² = k*²
    Pm(k) = exp(-log(k)^2 / (2 * 0.01^2)) / (sqrt(2π) * 0.01)
    σ2, μ2 = Cosmic.pbh_moments(Pm, 1.0)
    W1 = 3 * (sin(1) - cos(1))
    y = 1 / sqrt(3)
    T1 = 3 * (sin(y) - y * cos(y)) / y^3
    @test σ2 ≈ (16 / 81) * (W1 * T1)^2 rtol = 2e-3
    @test μ2 / σ2 ≈ 1 rtol = 2e-3
    # the critical linear amplitude (eq. 23) bounds: no PBHs from tiny power
    @test Cosmic.pbh_β(k -> 1e-9, 1.0) == 0.0
    # exponential sensitivity to the amplitude — the defining feature
    P1(k) = 0.02 * exp(-log(k)^2 / (2 * 0.3^2)) / (sqrt(2π) * 0.3)
    β1 = Cosmic.pbh_β(P1, 1.0)
    β2 = Cosmic.pbh_β(k -> 1.2 * P1(k), 1.0)
    @test β1 > 0
    @test β2 / β1 > 5
    # a power 𝒫_ζ = A everywhere, against the formula of Bardeen et al. for the density of maxima
    σ², μ² = pbh_moments(k -> 0.02, 1.0)
    peaks(l) = (ν = l / sqrt(σ²); 4π / 3 * (μ² / 3σ²)^1.5 / (2π)^2 * (ν^3 - 3ν) * exp(-ν^2 / 2) / sqrt(σ²))
    lmin = 4 / 3 * (1 - sqrt(1 - 0.55 * 3 / 2))
    @test pbh_β(k -> 0.02, 1.0) ≈ quadgk(l -> 4 * max(l - 3l^2 / 8 - 0.55, 0)^0.36 * peaks(l), lmin, 4 / 3; rtol=1e-8)[1] rtol = 1e-4
    @test pbh_β(k -> 0.0, 1.0) == 0
    # a narrow peak is found when its edges are given
    narrow(k) = abs(log(k / 2)) < 0.001 ? 0.01 : 0.0
    edges = 2 .* exp.((-0.001, 0.001))
    x = 2.0
    @test pbh_moments(narrow, 1.0; breaks=edges)[1] ≈
          16 / 81 * 0.01 * 0.002 * x^4 * Cosmic._pbh_W(x)^2 * Cosmic._pbh_T(x)^2 rtol = 1e-4
    @test pbh_compaction_variances(narrow, 1.0; breaks=edges)[1] ≈ pbh_moments(narrow, 1.0; breaks=edges)[1] rtol = 1e-6
    # without non-Gaussianity the compaction is a Gaussian variable, however narrow the spectrum
    for Δ in (0.3, 0.1, 0.03, 0.01)
        line(k) = 0.05 / (sqrt(2π) * Δ) * exp(-log(k)^2 / (2Δ^2))
        s = sqrt(pbh_compaction_variances(line, 1.0; breaks=exp.((-5Δ, 5Δ)))[1])
        gauss_(l) = 4 * max(l - 3l^2 / 8 - 0.55, 0)^0.36 * exp(-l^2 / 2s^2) / (sqrt(2π) * s)
        @test pbh_β_ng(line, 1.0; breaks=exp.((-5Δ, 5Δ))) ≈ quadgk(gauss_, lmin, lmin + 0.1, 4 / 3; rtol=1e-8)[1] rtol = 1e-4
    end
    # δc beyond the type-I maximum must refuse
    @test_throws ArgumentError Cosmic.pbh_β(P1, 1.0; δc=0.7)
end

@testset "scalar-induced GW (Kohri–Terada)" begin
    # exact-integral anchors from the defining paper (1804.08577):
    # scale-invariant (eq 31) and the power-law Q(n_s) table
    @test Cosmic.Ω_gw_rd(k -> 1.0, 1.0) ≈ 0.8222 rtol = 1e-3
    @test Cosmic.Ω_gw_rd(k -> k^(0.9655 - 1), 1.0) ≈ 0.8149 rtol = 1e-3
    @test Cosmic.Ω_gw_rd(k -> k^(1.2 - 1), 1.0) ≈ 0.8988 rtol = 1e-3
    # monochromatic closed form (eq 29): resonance below k̃=2, zero above
    @test Cosmic.sigw_monochromatic(2.1) == 0.0
    @test Cosmic.sigw_monochromatic(1.0) ≈ 0.4822 rtol = 1e-3
    # ΔN_eff of a flat Ω_GW h² = 1e-6 band over one decade: analytically
    # (8/7)(11/4)^{4/3} · (1e-6/h²)·ln10 / Ω_γ ≈ 0.41 — the same arithmetic
    # that makes h²Ω_GW ≲ 1e-6 the rule-of-thumb BBN bound
    c = cosmology(m_ν=Float64[], Yp=0.24568)
    s = Cosmic.SIGWSpectrum([1e5, 1e6], [1.5e-10, 1.5e-9], [1e-6, 1e-6])
    ΔN = sigw_ΔNeff(s, c)
    @test ΔN ≈ (8 / 7) * (11 / 4)^(4 / 3) * (1e-6 / c.h^2) * log(10) / Cosmic.Ω_γ(c) rtol = 1e-6
end

@testset "induced gravitational waves in the plasma" begin
    c = cosmology(Yp=0.24)
    ks = 3e6
    P(q) = 0.01 / (sqrt(2π) * 0.5) * exp(-log(q / ks)^2 / 0.5)
    # pure radiation: tabulated kernel against the analytic one of Kohri & Terada
    R = Cosmic.RadiationHistory(sqrt(Cosmic._Ω_radiation_at(c, 2e-3)) * Cosmic._H0_Mpc(c))
    a = sigw_spectrum(P, c; kmin=1e6, kmax=9e6, nk=3, plasma=R)
    b = sigw_spectrum(P, c; kmin=1e6, kmax=9e6, nk=3, g_factor=k -> 1.0)
    late = Cosmic._Ω_radiation_at(c, 2e-3) / (Cosmic.Ω_γ(c) * g_star_ρ(1e-6) / 2)
    @test a.Ωh² ./ b.Ωh² ≈ fill(late, 3) rtol = 1e-3
    # the QCD transition enhances scales just inside its horizon (cf. Abe, Tada & Ueda,
    # arXiv:2010.06193): flat spectrum relative to constant w = 1/3
    H = PlasmaHistory(c)
    for T in (1e4, 150.0, 10.0, 0.5)
        x = Cosmic.find_zero(l -> H.lna(l) - log(Cosmic._a_of_T(c, T)), H.lnη, Cosmic.Bisection())
        slope = (H.lna(x + 1e-3) - H.lna(x - 1e-3)) / 2e-3
        @test slope ≈ Cosmic._plasma(H, exp(x)).ℋ * exp(x) rtol = 1e-5
    end
    # a background strong enough to matter feeds the expansion, BBN and N_eff
    s = Cosmic.SIGWSpectrum([1e5, 1e6], [1e-6, 1e-6], [1e-6, 1e-6])
    ΔN = sigw_ΔNeff(s, c)
    loud = cosmology(ΔN_eff=s)
    @test Cosmic._N_eff_of(loud) - Cosmic._N_eff_of(cosmology()) ≈ ΔN rtol = 1e-3
    @test loud.Yp ≈ cosmology(ΔN_eff=ΔN).Yp rtol = 1e-6
    @test loud.Yp > cosmology().Yp
    @test cosmology(τ_n=888.4).Yp > cosmology().Yp
    # threshold parameters may depend on temperature
    Pb(k) = 0.01 * exp(-log(k / 3e6)^2 / 0.2)
    f(δc) = pbh_abundance(Pb, c; kmin=1e5, kmax=1e8, nk=20, δc).f_pbh
    @test f(0.5) == f(T -> 0.5)
    @test f(T -> 0.5 * (1 - 0.1 * exp(-log(T / 150)^2))) > f(0.5)
end

@testset "sum of two modes of a narrow spectrum" begin
    flat(k) = 1.0 <= k <= 1.1 ? 1.0 : 0.0
    @test Cosmic._sigw_conv(flat, 1.5; ksupp=(1.0, 1.1)) ≈ 9 / 484 rtol = 1e-6
    narrow(k) = exp(-log(k)^2 / 2 / 0.05^2)
    ks = Cosmic._sigw_support(narrow, 0.1, 10.0)
    table = Cosmic._sigw_conv_table(narrow; ksupp=ks)
    for x in (1e-3, 0.01, 0.016, 0.3, 1.0, 1.6, 1.98)          # beyond the support of the spectrum too
        @test table(x) ≈ Cosmic._sigw_conv(narrow, x; ksupp=ks) rtol = 1e-3
    end
end
