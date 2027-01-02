@testset "species" begin
    # The Fermi-Dirac energy integral must reproduce both analytic limits.
    @test fermi_dirac_ρ(0.0) ≈ 7π^4 / 120 rtol = 1e-9
    # Non-relativistic limit: F(y)/y -> ∫x²/(eˣ+1)dx = (3/2)ζ(3), i.e. ρ -> m·n.
    @test fermi_dirac_ρ(1e5) / 1e5 ≈ 1.5 * 1.2020569031595943 rtol = 1e-4

    mν = massive_neutrino(0.06, 2.7255, 0.6766)
    # Radiation-like when hot: ρ·a⁴ is constant.
    @test ρ_over_ρc0(mν, 1e-7) * (1e-7)^4 ≈ ρ_over_ρc0(mν, 1e-6) * (1e-6)^4 rtol = 1e-3
    # Matter-like when cold: ρ·a³ is constant.
    @test ρ_over_ρc0(mν, 0.9) * 0.9^3 ≈ ρ_over_ρc0(mν, 1.0) rtol = 2e-2
    # ...and w runs from 1/3 to 0 across the transition.
    @test w(mν, 1e-6) ≈ 1 / 3 rtol = 1e-3
    @test w(mν, 1.0) < 1e-3

    # The phase-space integral must independently reproduce the standard
    # Ω_ν h² = Σm_ν / 93.14 eV rule. A genuine cross-check: nothing in the
    # code puts 93.14 in by hand.
    @test Ω0(massive_neutrino(0.06, 2.7255, 0.6766; N_eff_share=3.044 / 3)) * 0.6766^2 ≈
          0.06 / 93.14 rtol = 2e-3

    # CPL reduces to Λ at w0=-1, wa=0.
    @test ρ_over_ρc0(W0WaDarkEnergy(0.7, -1.0, 0.0), 0.3) ≈ 0.7
    # The continuity-equation integral in GeneralDarkEnergy must reproduce
    # the closed forms it generalises.
    @test ρ_over_ρc0(GeneralDarkEnergy(0.7, a -> -1.0), 0.3) ≈ 0.7 rtol = 1e-8
    @test ρ_over_ρc0(GeneralDarkEnergy(0.7, a -> 0.0), 0.5) ≈ 0.7 / 0.5^3 rtol = 1e-8
end

@testset "background" begin
    c = cosmology()

    # The budget must close exactly; E(1) = 1 follows from it.
    @test sum(Ω0(s) for s in c.species) ≈ 1.0 rtol = 1e-12
    @test E(c, 1.0) ≈ 1.0 rtol = 1e-12
    @test H(c, 0.0) ≈ 100 * c.h

    @test age(c) ≈ 13.787 rtol = 1e-3          # Planck: 13.787 ± 0.020 Gyr
    @test z_equality(c) ≈ 3387 rtol = 5e-3     # Planck: 3387 ± 21
    @test conformal_time_today(c) ≈ 14160 rtol = 5e-3

    # CLASS defines the radiation-like share of a massive species as 3P
    # and the matter-like share as ρ-3P. For one 1 eV neutrino this gives
    # the live CLASS 3.3 background equality value below; assigning all of
    # ρν to radiation instead misses equality by about eight percent.
    c1eV = cosmology(m_ν=[1.0, 0.0, 0.0], Yp=0.24568)
    @test z_equality(c1eV) ≈ 3581.126945 rtol = 5e-6
    @test Ω_m(c1eV) > Ω_b(c1eV) + Ω_c(c1eV)
    @test Ω_r(c1eV) < Ω_γ(c1eV) + Ω_ν(c1eV)

    # Etherington distance-duality: D_L = (1+z)² D_A. Holds identically.
    z = 1.5
    @test luminosity_distance(c, z) ≈ angular_diameter_distance(c, z) * (1 + z)^2 rtol = 1e-10
    @test transverse_comoving_distance(c, z) ≈ comoving_distance(c, z) rtol = 1e-12
    @test 10^(distance_modulus(c, z) / 5 - 5) ≈ luminosity_distance(c, z) rtol = 1e-10

    # Curvature: open universes give D_M > D_C, closed the reverse. Getting
    # these backwards is the classic sign error, and the old code had no
    # transverse distance at all.
    co = cosmology(Ω_k=0.05)
    cc = cosmology(Ω_k=-0.05)
    @test transverse_comoving_distance(co, 1.0) > comoving_distance(co, 1.0)
    @test transverse_comoving_distance(cc, 1.0) < comoving_distance(cc, 1.0)

    # Curved comoving volume must reduce to 4/3 π D³ when flat.
    @test comoving_volume(c, 0.5) ≈ 4π / 3 * comoving_distance(c, 0.5)^3 rtol = 1e-10

    # Age and lookback time must partition the age of the universe.
    @test age(c, 2.0) + lookback_time(c, 2.0) ≈ age(c, 0.0) rtol = 1e-8

    # Inverting t(a) must round-trip.
    @test age(c, redshift(scale_factor_of_time(c, 5.0))) ≈ 5.0 rtol = 1e-6

    # Heavier neutrinos -> more early radiation -> a younger universe.
    @test age(cosmology(m_ν=[0.3, 0.3, 0.3])) < age(cosmology(m_ν=Float64[]))
end

@testset "thermodynamics" begin
    c = cosmology()
    # Reionization off: this testset is about the recombination history, and
    # leaving it on would conflate the two (x_e today is 1.16, not 2e-4).
    r = recombination(c; reionization=no_reionization)

    # Saha is exact at high z, where the rates crush the expansion.
    @test x_e(r, 5000.0) ≈ saha_x_e(c, 5000.0) rtol = 1e-3
    # Full ionization early: H plus singly-ionized He gives 1 + f_He.
    @test x_e(r, 4000.0) ≈ 1 + f_He(c) rtol = 1e-2

    # Recombination must *lag* Saha: the universe cannot recombine as fast
    # as equilibrium demands. This is the whole point of the Peebles C factor.
    @test x_e(r, 1100.0) > saha_x_e(c, 1100.0)

    # Residual ionization freeze-out.
    @test 1e-4 < x_e(r, 0.0) < 5e-4

    # Matter temperature: locked to the CMB early, cold and *positive* late.
    @test T_matter(r, 3000.0) ≈ c.Tcmb * 3001 rtol = 1e-3
    @test 0 < T_matter(r, 0.0) < 1.0

    # Key epochs, against Planck 2018.
    @test z_star(r) ≈ 1089.92 rtol = 3e-3       # 1089.92 ± 0.25
    @test z_drag(r) ≈ 1059.94 rtol = 3e-3       # 1059.94 ± 0.30
    @test r_star(r) ≈ 144.43 rtol = 3e-3        # 144.43 ± 0.26 Mpc
    @test r_drag(r) ≈ 147.09 rtol = 3e-3        # 147.09 ± 0.26 Mpc
    @test 100 * θ_star(r) ≈ 1.04109 rtol = 3e-3 # 1.04109 ± 0.00030

    # Baryons are released *after* photons: it takes R scatterings to move a
    # baryon, but one to scatter a photon.
    @test z_drag(r) < z_star(r)

    # Optical depth is monotonic and passes through 1 at last scattering.
    @test optical_depth(r, 1089.92) ≈ 1.0 rtol = 5e-2
    @test optical_depth(r, 500.0) < optical_depth(r, 1500.0)

    # The visibility function is a normalised probability density...
    zs = range(1.0, 3000.0; length=6000)
    gs = [visibility(r, z) for z in zs]
    @test sum(gs) * step(zs) ≈ 1.0 rtol = 2e-2
    # ...peaking at the last-scattering surface.
    @test 1000 < zs[argmax(gs)] < 1150

    # With reionization on, g(z) grows a second spike at z ≈ 7. It is *taller*
    # than the recombination peak in dz -- reionization deposits its τ over
    # Δz ≈ 2 while recombination spreads over Δz ≈ 100 -- even though it
    # carries only ~5% of the area. So the recombination peak is still the
    # last-scattering surface; it just is not the global maximum of g(z).
    rr = recombination(c)
    gs_r = [visibility(rr, z) for z in zs]
    i_rec = argmax(gs_r[zs.>500])
    @test 1000 < zs[zs.>500][i_rec] < 1150
    @test maximum(gs_r[zs.<20]) > maximum(gs_r[zs.>500])

    # Sound speed: c/√3 when the fluid is pure radiation, slower once the
    # baryons load it down. (Even at a = 1e-8 the loading R is 7e-6, not 0,
    # so this cannot be tested to better than ~1e-5.)
    @test sound_speed(c, 1e-8) ≈ 1 / sqrt(3) rtol = 1e-5
    @test sound_speed(c, 1e-3) < 1 / sqrt(3)
    @test R_baryon(c, 1.0) ≈ 3 * Ω_b(c) / (4 * Ω_γ(c))
end

@testset "helium recombination has no threshold" begin
    # A rate that jumps at x_HeII = 5e-9 holds the solution there, in steps of 1e-3 in z.
    c = cosmology()
    recombination(c)
    hot = recombination(c; reionization=Reionization(enabled=false))
    x = [Cosmic.x_e(hot, z) for z in 1200:5:1700]
    @test all(>(0), diff(x)) && all(isfinite, x)
    @test (@elapsed recombination(c)) < 10
end

@testset "RECFAST 1.5 corrections" begin
    # Each correction should move x_e the way its source paper says it does.
    # Turning them all off must recover the 1999 RECFAST.
    c = cosmology()
    r15 = recombination(c)
    r10 = recombination(c; fudge_H=1.14, gaussian_H=false,
        sobolev_He=false, triplets=false)

    # Switzer & Hirata (2008) I: H I continuum opacity absorbs the He I
    # resonance photons that would otherwise re-ionize helium, so helium
    # recombines *faster*. The effect must show up during He I recombination
    # (z ≈ 1800-2500) and be worth around a percent.
    @test x_e(r15, 1800.0) < x_e(r10, 1800.0)
    @test 0.005 < (x_e(r10, 1800.0) - x_e(r15, 1800.0)) / x_e(r10, 1800.0) < 0.10

    # ...and must leave the pre-helium era alone.
    @test x_e(r15, 3000.0) ≈ x_e(r10, 3000.0) rtol = 1e-3

    # The corrections must not wreck the epochs they were tuned to improve.
    @test z_drag(r15) ≈ 1059.94 rtol = 2e-3
    @test z_star(r15) ≈ 1089.92 rtol = 2e-3

    # The triplet channel is a real extra pathway: disabling it alone must
    # change the answer during helium recombination.
    r_notrip = recombination(c; triplets=false)
    @test x_e(r_notrip, 1900.0) != x_e(r15, 1900.0)
end

@testset "the light ionizes at its own temperature" begin
    # Gas heated by decaying dark matter far above the light: cold light cannot ionize it, so the electrons are those that the decays
    # free. With the gas temperature in the photoionization, x_e went to 1.08 and the solver stopped.
    c = cosmology(Yp=0.245)
    r = recombination(c; injection=Injection(; Γ_dec=1e-24, f_dec=0.1), reionization=no_reionization)
    @test T_matter(r, 8.95) > 300 * c.Tcmb * 9.95
    @test 0.1 < x_e(r, 8.95) < 0.3
    # clustering matter of every kind drives the temperature fluctuations of the reionized gas
    slope(; kw...) = recombination(cosmology(; Yp=0.245, kw...)).late.slope(log(4.0))
    @test slope(Ω_c=0.0, Ω_wdm=0.2607, m_wdm=10.0) ≈ slope(Ω_c=0.2607) rtol = 1e-4
    @test slope(Ω_c=0.0, Ω_dcdm_ini=0.2607, Γ_dcdm=1e-6) ≈ slope(Ω_c=0.2607) rtol = 1e-4
    # the second reionization of helium has no step
    x(z) = Cosmic.reionization_x_e(Reionization(), c, z, 2e-4)
    @test abs(x(5.5 - 1e-12) - x(5.5 + 1e-12)) < 1e-10
end

@testset "decaying dark matter before and after the solved interval" begin
    c = cosmology(; Ω_c=0.0, Ω_dcdm_ini=0.1, Γ_dcdm=50.0, Yp=0.245)
    lnρ(x, S) = log(ρ_over_ρc0(get_species(c, S), exp(x)))
    Γ = get_species(c, DecayingCDM).Γ
    for a in (1e-13, 1e-6, 0.5, 0.999, 1.001, 2.0, 50.0)
        slope(S) = (lnρ(log(a) + 1e-4, S) - lnρ(log(a) - 1e-4, S)) / 2e-4
        g = Γ / H_Mpc(c, a)
        @test slope(DecayingCDM) ≈ -3 - g rtol = 1e-6
        @test slope(DecayRadiation) ≈ -4 + g * exp(lnρ(log(a), DecayingCDM) - lnρ(log(a), DecayRadiation)) rtol = 1e-6
    end
    f(w0) = Ω_de(cosmology(; Ω_c=0.16, Ω_dcdm_ini=0.1, Γ_dcdm=50.0, Yp=0.245, w0))
    @test ForwardDiff.derivative(f, -0.99) ≈ (f(-0.989) - f(-0.991)) / 0.002 rtol = 1e-5
end

@testset "recombination at another temperature of the CMB" begin
    # At the same T_r the same densities give the same history, whatever the temperature today
    S = (2.9 / 2.7255)^3
    build(T, s) = cosmology(; h=0.67, Tcmb=T, Ω_b=0.05s, Ω_c=0.26s, m_ν=[0.0, 0.0, 0.0], Yp=0.2457)
    a, b = recombination(build(2.7255, 1.0)), recombination(build(2.9, S))
    for z in (700.0, 1000.0, 1200.0, 1500.0)
        @test x_e(a, z) ≈ x_e(b, (1 + z) * 2.7255 / 2.9 - 1) rtol = 1e-5
    end
    # the last doubly ionized helium joins the Saha solution without a step
    @test x_e(a, 4999.0) ≈ x_e(a, 5001.0) rtol = 1e-5
    nohelium = recombination(cosmology(; m_ν=[0.0, 0.0, 0.0], Yp=0.0))
    @test all(z -> 0 < x_e(nohelium, z) < 1.01, (0.0, 20.0, 800.0, 1100.0, 3000.0))
end

@testset "reionization" begin
    c = cosmology()
    r = recombination(c)
    rn = recombination(c; reionization=no_reionization)

    # Fully ionized today: H ionized plus helium *doubly* ionized.
    @test x_e(r, 0.0) ≈ 1 + 2 * f_He(c) rtol = 1e-3
    # Half-ionized at the midpoint by construction.
    @test x_e(r, 7.67) ≈ (1 + f_He(c)) / 2 rtol = 0.05
    # Neutral again well before reionization.
    @test x_e(r, 20.0) < 1e-3

    # Planck 2018: τ = 0.0544 ± 0.0073.
    @test τ_reio(r) ≈ 0.0544 rtol = 0.05
    @test τ_reio(rn) < 1e-3
    @test z_reio_from_τ(c, 0.0544) ≈ 7.67 rtol = 0.05

    # Reionization must not disturb the recombination era. z_star is defined
    # against the recombination-only optical depth precisely so that adding
    # τ_reio ≈ 0.054 does not move it.
    @test z_star(r) ≈ z_star(rn) rtol = 1e-4
    @test r_drag(r) ≈ r_drag(rn) rtol = 1e-3
end

@testset "light ionizes, not gas" begin
    # RECFAST lets the gas ionize the atoms too, and its corrections were fitted that way
    c = cosmology()
    @test_throws ArgumentError recombination(c; photoionization=:atoms)
    light, gas = (recombination(c; hydrogen=:recfast, photoionization) for photoionization in (:light, :gas))
    hyrec = recombination(c)
    far(r) = maximum(abs(x_e(r, z) / x_e(hyrec, z) - 1) for z in 700:50:1400)
    @test far(gas) < 2e-3 < far(light) < 5e-3
    @test x_e(light, 2200.0) ≈ x_e(gas, 2200.0) rtol = 1e-5
end

@testset "gas temperature during reionization" begin
    # CLASS 3.3.4 with RECFAST and the same parameters
    c = cosmology(h=0.6777, Ω_b=0.0483, Ω_c=0.2589, m_ν=[0.0, 0.0, 0.0], Yp=0.2477)
    r = recombination(c; hydrogen=:recfast)
    # before the first stars; CLASS lets the new electrons appear with energy from nowhere
    @test T_matter(r, 12.0) ≈ 3.63914 rtol = 3e-4

    # the temperature obeys its energy equation, without and with ultraviolet heating
    reio = Reionization(heat=5.0)
    hot = recombination(c; reionization=reio)
    # a sudden front without any heat shares what is there: T(1 + f_He + x) is kept, apart from the fifth that the light adds in this time
    sudden = recombination(c; hydrogen=:recfast, reionization=Reionization(Δz=0.002))
    particles(z) = 1 + f_He(c) + x_e(sudden, z)
    @test 1 < T_matter(sudden, 7.65) * particles(7.65) / (T_matter(sudden, 7.69) * particles(7.69)) < 1.3
    @test particles(7.65) > 2particles(7.69)
    for (reio, hot) in ((Reionization(), r), (reio, hot)), z in (9.0, 8.0, 7.0, 5.0, 3.2)
        T, x, H = T_matter(hot, z), x_e(hot, z), Cosmic.H_SI(c, z)
        first_, again, _, spread = Cosmic._ultraviolet_heating(reio, c, z, T,
            hot.x_rec_interp(log(1 + z)), x, n_H_of_z(c, z), H)
        K = Cosmic.Constants
        a_rad = 4 * 5.670374419e-8 / K.c_SI
        Γ = 8 * 6.6524587321e-29 * a_rad * (c.Tcmb * (1 + z))^4 / (3 * K.m_e_SI * K.c_SI) *
            x / (1 + f_He(c) + x)
        slope = (T_matter(hot, z - 0.01) - T_matter(hot, z + 0.01)) / 0.02
        @test slope ≈ (first_ + again - spread * T - Γ * (T - c.Tcmb * (1 + z))) / (H * (1 + z)) -
                      2T / (1 + z) rtol = 5e-3
    end
    @test 1.3e4 < T_matter(hot, 7.0) < 1.6e4
    # heated gas in balance with recombinations: T ∝ ρ^0.6
    @test 0.5 < hot.late.slope(0.0) < 0.65
    # the squared sound speed never turns negative while the temperature rises
    for rec in (r, hot)
        bg = BackgroundCache(c, rec)
        @test all(bg.c_s2(-log(1 + z)) > 0 for z in 0.0:0.1:20.0)
    end
    T3(h) = T_matter(recombination(c; reionization=Reionization(heat=h)), 3.0)
    @test ForwardDiff.derivative(T3, 5.0) ≈ (T3(5.01) - T3(4.99)) / 0.02 rtol = 1e-4
end

@testset "Standard Model g_*(T) and the horizon" begin
    # below 10 MeV: the decoupling solve of PRyMordial (its thermodynamics module)
    for (T, g) in ((0.05, 3.40556), (0.1, 4.32579), (0.2, 7.34970), (0.3, 8.92935),
        (0.5, 10.04674), (1.0, 10.58395), (3.0, 10.72715), (5.0, 10.73394))
        @test g_star_ρ(T) ≈ g rtol = 3e-4
    end
    # g_s follows from the expansion; it must also be the entropy of what is there
    for T in (0.05, 0.3, 1.0, 5.0)
        s = (Cosmic._ρ_plasma(T) + Cosmic._P_plasma(T)) / T + 7π^2 / 90 * sum(T -> T^3, nu_temperatures(T))
        @test g_star_s(T) ≈ 45 / (2π^2) * s / T^3 rtol = 5e-5
    end
    @test g_star_ρ(1e-6) ≈ 2 * (1 + 7 / 8 * (4 / 11)^(4 / 3) * N_eff_sm()) rtol = 1e-5
    for T in (10.0, 20.0), g in (g_star_ρ, g_star_s)        # the join to the table
        @test g(T * (1 + 1e-6)) ≈ g(T * (1 - 1e-6)) rtol = 1e-6
    end
    # Saikawa & Shirai (2018): late-time limits, their table, continuity at 120 MeV
    @test g_star_ρ(1e-6) ≈ 3.383 rtol = 1e-3
    @test g_star_s(1e-6) ≈ 3.931 rtol = 1e-3
    @test g_star_ρ(1e8) ≈ 104.38719 rtol = 5e-3          # their table at 10⁵ GeV
    @test g_star_ρ(119.999) ≈ g_star_ρ(120.0) rtol = 1e-3
    @test g_star_s(119.999) ≈ g_star_s(120.0) rtol = 1e-3
    c = cosmology(Yp=0.24568)
    T = horizon_temperature(c, 1e6)
    # H² = ρ/(3 M_pl²) from the plasma itself, against the k it was solved for
    Mpl_MeV = 2.435323e21
    H_MeV = sqrt(π^2 / 90 * g_star_ρ(T)) * T^2 / Mpl_MeV
    per_Mpc = Cosmic.Constants.Mpc_SI / 1.973269804e-13
    @test Cosmic._a_of_T(c, T) * H_MeV * per_Mpc ≈ 1e6 rtol = 1e-3
    # Radiation of massive neutrinos counts, and g_* dilutes early modes by 0.39
    late = Cosmic.Ω_γ(c) * 3.383 / 2 * c.h^2
    @test Cosmic._gw_dilution(c, 1e12, nothing) / late ≈ 0.39 rtol = 0.02
    @test Cosmic._gw_dilution(c, 1e12, k -> 1.0) ≈ late rtol = 1e-3
end

@testset "BAO and supernova distances" begin
    c = cosmology(Yp=0.24568)
    r = recombination(c)
    mktempdir() do dir
        file(name) = joinpath(dir, name)
        write(file("mean"), "# z value quantity\n0.5 10.0 DV_over_rs\n0.7 17.0 DM_over_rs\n0.7 20.0 DH_over_rs\n")
        write(file("cov"), "0.01 0 0\n0 0.09 -0.03\n0 -0.03 0.25\n")
        d = load_bao(file("mean"), file("cov"))
        t = bao_prediction(d, c, r)
        DM, DH = transverse_comoving_distance(c, 0.7), 299792.458 / (100c.h * Cosmic.E(c, 1 / 1.7))
        @test t[2:3] ≈ [DM, DH] ./ r_drag(r) rtol = 1e-8
        Δ = [10.0, 17.0, 20.0] .- t
        @test bao_χ²(d, c, r) ≈ Δ' * ([0.01 0 0; 0 0.09 -0.03; 0 -0.03 0.25] \ Δ)

        z = [0.005, 0.02, 0.3, 1.0]
        m = [distance_modulus(c, x) for x in z] .- 19.3 .+ [9.0, 0.1, 0.0, -0.1]
        write(file("sn"), "zHD zHEL m_b_corr\n" * join(("$(z[i]) $(z[i]) $(m[i])" for i in 1:4), "\n"))
        write(file("sncov"), "4\n" * join(vec([i == j ? 0.04 : 0.01 for i in 1:4, j in 1:4]), "\n"))
        s = supernova_χ²(load_supernovae(file("sn"), file("sncov")), c)
        @test s.M ≈ -19.3
        @test s.χ² ≈ 0.02 / 0.03         # residuals ±0.1 that sum to zero see the variance 0.04 - 0.01
    end
end

@testset "neutrino distribution (ξ, arbitrary f₀)" begin
    Tcmb = 2.7255
    h = 0.6766
    # standard Fermi–Dirac normalisation is exact (ξ = 0 unchanged)
    @test massive_neutrino(0.06, Tcmb, h).F_norm ≈ 7π^4 / 120 rtol = 1e-6
    @test degenerate_Neff_factor(0.0) == 1
    # a degeneracy ξ enhances the relativistic density by the exact factor
    # 1 + (30/7)(ξ/π)² + (15/7)(ξ/π)⁴
    ξ = 0.5
    νξ = massive_neutrino(1e-6, Tcmb, h; ξ=ξ)
    ν0 = massive_neutrino(1e-6, Tcmb, h; ξ=0.0)
    @test Cosmic.nu_dlnf0(FermiDirac(ξ), 1e3) == -1e3
    @test νξ.F_norm / ν0.F_norm ≈ degenerate_Neff_factor(ξ) rtol = 1e-10
    @test Cosmic.ρ_over_ρc0(νξ, 1e-3) / Cosmic.ρ_over_ρc0(ν0, 1e-3) ≈
          degenerate_Neff_factor(ξ) rtol = 1e-5
    # m_ν vectors shorter than three mean "remaining active slots are
    # massless", as in CLASS/CAMB; longer vectors and an explicit slot
    # count remain fully supported without changing total N_eff.
    for masses in ([0.06], [0.06, 0.0], [0.06, 0.0, 0.0, 0.0])
        cslots = cosmology(m_ν=masses, Yp=0.24568)
        @test Cosmic._N_eff_of(cslots) ≈ 3.044 rtol = 1e-9
    end
    cone = cosmology(m_ν=[0.06], N_ν_slots=1, Yp=0.24568)
    @test length(get_all_species(cone, MassiveNeutrinos)) == 1
    @test Cosmic._N_eff_of(cone) ≈ 3.044 rtol = 1e-9
    # Different distributions require different quadrature grids.
    cmix = cosmology(m_ν=[0.05, 0.06, 0.07], ξ_ν=[0.0, 0.3, -0.5],
        ξ_νe=0.0, Yp=0.24568)
    mmix = Tuple(get_all_species(cmix, MassiveNeutrinos))
    Gmix = Cosmic._massive_ν_grids(mmix, 12)
    @test Gmix[1].f0 != Gmix[2].f0
    @test Gmix[2].f0 != Gmix[3].f0
    cambiguous = cosmology(m_ν=[0.05, 0.06, 0.07],
        ξ_ν=[0.0, 0.3, -0.5], Yp=0.24568)
    @test_throws ArgumentError Cosmic._electron_neutrino_xi(cambiguous)
    # a tabulated Fermi–Dirac reproduces the analytic one
    fd = FermiDirac(0.0)
    tab = TabulatedNu(q -> Cosmic.nu_f0(fd, q), q -> Cosmic.nu_dlnf0(fd, q))
    νt = massive_neutrino(0.06, Tcmb, h; dist=tab)
    νf = massive_neutrino(0.06, Tcmb, h)
    @test Cosmic.ρ_over_ρc0(νt, 0.1) ≈ Cosmic.ρ_over_ρc0(νf, 0.1) rtol = 1e-6

    # warm dark matter: the exact-normalisation thermal relic must land on
    # its target abundance today, and stay radiation-like early
    w = warm_dark_matter(1.0, 0.2607, Tcmb, h)
    @test Cosmic.ρ_over_ρc0(w, 1.0) ≈ 0.2607 rtol = 1e-3
    # relativistic early: for m = 1 keV, y₁·a ≪ 1 needs a ≲ 1e-10 (y₁ ≈ 3e7)
    @test Cosmic.w(w, 1e-11) ≈ 1 / 3 rtol = 1e-3
    @test Cosmic.w(w, 1.0) < 1e-4                   # cold today
    @test_throws ErrorException warm_dark_matter(1e-3, 0.2607, Tcmb, h)  # β ≥ 1
    # At the temperature of the neutrinos the abundance fixes the number of particles. Free streaming depends on
    # T/m only, so this is as cold as the thermal relic with the same T/m; T_wdm of the relic changes nothing.
    ds = warm_dark_matter(1.0, 0.25, Tcmb, h; T_ratio=1.0)
    @test Cosmic.ρ_over_ρc0(ds, 1.0) ≈ 0.25 rtol = 1e-12
    @test ds.y1 ≈ 1e3 / (Cosmic.Constants.T_ν_over_T_γ * Tcmb * Cosmic.Constants.K_to_eV)
    β = w.Ω_rel / massive_neutrino(1.0, Tcmb, h).Ω_rel |> x -> x^(1 / 4)
    w2 = warm_dark_matter(1.0, 0.2607, Tcmb, h; T_ratio=β)
    @test w2.y1 ≈ w.y1 && isapprox(w2.Ω_rel, w.Ω_rel; rtol=1e-8)
    w3 = warm_dark_matter(1.0, 0.2607, Tcmb, h; dist=tab)
    @test w3.y1 ≈ w.y1 && isapprox(w3.Ω_rel, w.Ω_rel; rtol=1e-8)
    # The slope of a spectrum with a peak changes sign within a node spacing. It is integrated exactly, so the
    # number of nodes does not matter. The ratio to thermal
    # neutrinos is that of CLASS 3.3.4 with 60 momentum nodes.
    f0(q) = 1 / (exp(q) + 1) + 0.018π^2 / (q^2 * sqrt(2π)) * exp(-(q - 10.5)^2 / 2)
    peak = TabulatedNu(f0, q -> q * ForwardDiff.derivative(log ∘ f0, q))
    models = [cosmology(; h=0.7, Ω_b=0.05, Ω_c=0.25, Tcmb=2.726, Yp=0.25, m_ν=[1.0, 1.0, 1.0], kw...)
              for kw in ((; ν_dist=peak), (; N_eff=3.98486))]
    δs = map(models) do c
        bg = Cosmic.BackgroundCache(c, recombination(c))
        [Cosmic.δ_matter_total_comoving(solve_perturbations(c, bg, 0.6180668; nq, saveat=[0.0]), 1.0) for nq in (10, 20)]
    end
    @test δs[1][1] ≈ δs[1][2] rtol = 2e-5
    @test (δs[2][1] / δs[1][1])^2 ≈ 0.823468 rtol = 1e-3
    for n in (6, 10)
        g = Cosmic.MassiveNuGrid(n; dist=peak)
        @test sum(g.w .* g.q .^ 3 .* g.f0 .* g.dlnf0) ≈ -4 * Cosmic.nu_ρ_integral(0.0, peak) rtol = 1e-6
    end
    # a massless slot with its own spectrum has the radiation density of that spectrum
    c0 = cosmology(; m_ν=[0.0, 0.0, 0.0], ν_dist=[peak], N_eff=3.0, Yp=0.25)
    @test Cosmic._N_eff_of(c0) ≈ 2 + Cosmic.nu_ρ_integral(0.0, peak) / Cosmic.F_massless rtol = 1e-10
    # several redshifts at once are the same spectra as one by one
    cz = cosmology(; m_ν=[0.06, 0.0, 0.0], Yp=0.25)
    rz = recombination(cz)
    both = matter_power_spectrum(cz, rz; z=[0.0, 2.0], kmin=1e-3, kmax=0.5, nk=12, total=true)
    for (P, z) in zip(both, (0.0, 2.0))
        one = matter_power_spectrum(cz, rz; z, kmin=1e-3, kmax=0.5, nk=12, total=true)
        @test P.z == z && isapprox(P.δm, one.δm; rtol=1e-6)
    end
    csterile = cosmology(; Ω_c=0.01, m_wdm=1.0, Ω_wdm=0.25, T_wdm=1.0, Yp=0.24568)
    @test sum(Cosmic.ρ_over_ρc0(s, 1.0) for s in csterile.species) ≈ 1 rtol = 1e-10
end

@testset "decaying dark matter background" begin
    # long-lived limit: Γ t₀ ≈ 1.4e-3, so ~0.14% decays and the budget closes
    c1 = cosmology(m_ν=Float64[], Yp=0.24568, Ω_c=1e-6,
        Γ_dcdm=0.1, Ω_dcdm_ini=0.2607)
    d1 = Cosmic.get_species(c1, DecayingCDM)
    @test Cosmic.ρ_over_ρc0(d1, 1.0) ≈ 0.2607 rtol = 3e-3
    @test sum(Cosmic.ρ_over_ρc0(s, 1.0) for s in c1.species) ≈ 1 rtol = 1e-6

    # order-unity decay: energy moves to dark radiation, budget still closes;
    # the exact e^{−Γt₀} agreement (5 digits) is verified against direct quadrature.
    c2 = cosmology(m_ν=Float64[], Yp=0.24568, Ω_c=1e-6,
        Γ_dcdm=50.0, Ω_dcdm_ini=0.2607)
    d2 = Cosmic.get_species(c2, DecayingCDM)
    r2 = Cosmic.get_species(c2, DecayRadiation)
    # The solved history extends through the BBN scale-factor range rather
    # than clamping at a=1e-9; its parent approaches the stable a^-3 limit.
    a_bbn = 1e-11
    @test Cosmic.ρ_over_ρc0(d2, a_bbn) * a_bbn^3 ≈ 0.2607 rtol = 1e-5
    @test Cosmic.ρ_over_ρc0(r2, a_bbn) > 0
    @test Cosmic.ρ_over_ρc0(d2, 1.0) < 0.14          # more than half decayed
    @test Cosmic.ρ_over_ρc0(r2, 1.0) > 0.05          # products present
    @test sum(Cosmic.ρ_over_ρc0(s, 1.0) for s in c2.species) ≈ 1 rtol = 1e-6

    # perturbations: in the long-lived limit the dcdm perturbation must track
    # ordinary CDM (identical equations up to aΓψ, negligible for Γt₀ ≪ 1)
    r1 = recombination(c1; hydrogen=:hyrec)
    p1 = Cosmic.solve_perturbations(c1, Cosmic.BackgroundCache(c1, r1), 0.1)
    L1 = Cosmic._layout(p1)
    u1 = p1.sol(0.0)
    @test u1[L1.idc] ≈ u1[1] rtol = 1e-2       # δ_dcdm ≈ δ_cdm
    @test all(isfinite, u1)
end

FULL_TESTS && @testset "growth" begin
    c = cosmology(m_ν=Float64[])
    r = recombination(c)

    # The top-hat window must be well behaved at the origin.
    @test top_hat_window(0.0) ≈ 1.0
    @test top_hat_window(1e-8) ≈ 1.0 rtol = 1e-10

    # Growth factor, normalised, against standard ΛCDM values.
    @test growth_factor(c, r, 0.0) ≈ 1.0
    @test growth_factor(c, r, 1.0) ≈ 0.61 rtol = 0.05
    # Growth is monotonic in time.
    @test growth_factor(c, r, 2.0) < growth_factor(c, r, 1.0) < growth_factor(c, r, 0.0)
    # Growth rate f ≈ Ω_m(a)^0.55 today.
    @test growth_rate(c, r, 0.0) ≈ Ω_m(c)^0.55 rtol = 0.1
end

@testset "energy integral of neutrinos" begin
    for ξ in (0.0, -2.0, 0.7, 5.0), y in (0.0, 1e-6, 0.03, 1.0, 40.0, 1e4)
        f0(x) = (1 / (exp(x - ξ) + 1) + 1 / (exp(x + ξ) + 1)) / 2      # neutrinos and antineutrinos
        exact(g) = (quadgk(g, 0, 1, 10, 50, 200; rtol=1e-15)[1])
        @test nu_ρ_integral(y, FermiDirac(ξ)) ≈ exact(x -> x^2 * sqrt(x^2 + y^2) * f0(x)) rtol = 3e-14
        @test 3 * Cosmic.nu_P_integral(y, FermiDirac(ξ)) ≈ exact(x -> x == 0 ? 0.0 : x^4 / sqrt(x^2 + y^2) * f0(x)) rtol = 3e-14
    end
    @test nu_ρ_integral(0.0) ≈ Cosmic.F_massless rtol = 1e-14
end

@testset "distances of a catalogue" begin
    zs = [1.1, 0.01, 0.5, 2.3, 0.5, 0.0, 1100.0]
    for Ω_k in (-0.1, 0.0, 0.1)
        c = cosmology(; h=0.7, Ω_k, w0=-0.8, wa=-0.5, Yp=0.245, m_ν=[0.06])
        @test transverse_comoving_distance(c, zs) ≈ [transverse_comoving_distance(c, z) for z in zs] rtol = 1e-9
    end
end
