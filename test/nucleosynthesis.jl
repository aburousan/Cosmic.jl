@testset "nuclear rates of the user" begin
    # S-factors: a neutron reaction with S = σE and σ ∝ 1/v has a constant rate N_A σ v
    n_p = rate_from_S_factor("n_p__d_g", E -> 1e-7 * sqrt(E); T9=(0.01, 1.0))
    @test n_p(0.02) ≈ n_p(0.7) rtol = 1e-7
    # and for charged nuclei the saddle point of the Gamow peak is right at low temperature
    dd = rate_from_S_factor("d_d__He3_n", E -> 0.055)
    τ(T9) = 4.2487 * (2.013553^2 / (2 * 2.013553) / T9)^(1 / 3)
    saddle(T9) = 7.8318e9 * (2 / 2.013553 / T9^2)^(1 / 3) * 0.055 * exp(-τ(T9)) * (1 + 5 / 12τ(T9))
    @test dd(2e-3) ≈ saddle(2e-3) rtol = 2e-3
    @test dd(0.01) ≈ saddle(0.01) rtol = 2e-3
    @test_throws ArgumentError rate_from_S_factor("d_d__nothing", E -> 1.0)
    @test_throws ArgumentError rate_from_S_factor("d_d__He3_n", E -> 0.0)
    standard = bbn(network=:small)
    net = Cosmic._network(:small)
    own = net[Cosmic._reaction_index("d_d__He3_n", net)].rate
    same = bbn(network=:small, reactions=Dict("d_d__He3_n" => own))
    @test same.DH ≈ standard.DH rtol = 1e-6
    # more deuterium burning leaves less deuterium
    fast = bbn(network=:small, reactions=Dict("d_d__He3_n" => T -> 1.1own(T)))
    @test -0.07 < fast.DH / standard.DH - 1 < -0.03
    @test_throws ArgumentError bbn(network=:small, reactions=Dict("x" => own))
end

@testset "new particles at neutrino decoupling" begin
    few = (; n=20, points=8, order=2)
    standard = neutrino_decoupling(; few...)
    light = neutrino_decoupling(; few..., relics=(ThermalRelic(5.0, 2),))
    heavy = neutrino_decoupling(; few..., T_start=20.0, relics=(ThermalRelic(200.0, 2),))
    @test qke_neff(light) < qke_neff(standard) - 0.1
    @test qke_neff(heavy) ≈ qke_neff(standard) atol = 1e-3
    # entropy of a gas: s → (2π²/45) g at high temperature, 7/8 for fermions
    for (boson, f) in ((true, 1.0), (false, 7 / 8))
        @test sum(Cosmic._relic_gas(ThermalRelic(1e-4, 3; boson), 10.0)) ≈ 2π^2 / 45 * 3 * f rtol = 1e-5
    end
    # a late decay: the energy it gives to the photons, counted by hand
    decay = neutrino_decoupling(; few..., T_end=0.003, relics=(DecayingRelic(2e-3, 300.0),))
    @test qke_neff(standard) - 0.3 < qke_neff(decay) < qke_neff(standard)
    @test bbn(network=:small, qke_history=decay).DH != bbn(network=:small, qke_history=standard).DH
    for bad in (() -> ThermalRelic(-1.0, 2), () -> ThermalRelic(1.0, 0), () -> DecayingRelic(1e-3, 0.0),
        () -> neutrino_decoupling(; few..., relics=(ThermalRelic(0.1, 1),)), () -> neutrino_decoupling(; few..., relics=(3,)))
        @test_throws ArgumentError bad()
    end
end

@testset "BBN expansion response" begin
    r = bbn_density_response(T=exp.(range(log(1e-3), log(10.0); length=9)))
    # the hats sum to one: together they rescale the whole density
    s(q) = bbn(ρ_extra=T -> q / 50 * Cosmic._ρ_standard(T), T9_weak=120.0)
    uniform = (s(1.05).DH - s(0.95).DH) / (log10(1.05) - log10(0.95))
    @test sum(r.J[1, :]) ≈ uniform rtol = 0.05
    @test bbn_χ²(bbn(ω_b=0.0224, ω_m=0.142)) > 0
end

@testset "neutrino flavour-density matrices" begin
    mktempdir() do dir
        x = [0.1, 0.2, 0.4]
        y = [0.08, 0.4, 1.5, 5.0, 20.0]
        z = [1.0, 1.03, 1.18]
        w = [1.0, 1.001, 1.004]
        writedlm(joinpath(dir, "z.dat"), hcat(x, z, w))
        writedlm(joinpath(dir, "y_grid.dat"), y)

        θ = 0.37
        U = [cos(θ) sin(θ); -sin(θ) cos(θ)]
        mats = Array{ComplexF64}(undef, length(x), length(y), 2, 2)
        masses = zeros(length(x), length(y), 2)
        for ix in eachindex(x), iy in eachindex(y)
            occupations = [
                1 / (exp(y[iy] / (1 + 0.01ix)) + 1),
                1 / (exp(y[iy] / (1 + 0.005ix)) + 1),
            ]
            masses[ix, iy, :] .= occupations
            mats[ix, iy, :, :] .= U * Diagonal(occupations) * U'
        end
        for i in 1:2
            writedlm(joinpath(dir, "nuDens_diag$i.dat"),
                hcat(x, real.(mats[:, :, i, i])))
            writedlm(joinpath(dir, "nuDens_mass$i.dat"),
                hcat(x, masses[:, :, i]))
        end
        writedlm(joinpath(dir, "nuDens_nd_12_re.dat"),
            hcat(x, real.(mats[:, :, 1, 2])))
        writedlm(joinpath(dir, "nuDens_nd_12_im.dat"),
            hcat(x, imag.(mats[:, :, 1, 2])))

        h = load_flavor_density_history(dir)
        @test flavor_count(h) == 2
        @test h.rho ≈ mats rtol = 1e-14
        report = validate_flavor_density_history(h)
        @test report.hermitian_residual < 1e-14
        @test report.min_eigenvalue >= -1e-14
        @test report.max_eigenvalue <= 1
        @test flavor_density_matrix(h, x[2], y[3]) ≈ mats[2, 3, :, :]
        @test qke_photon_temperature(h, x[2]) ≈ Cosmic._ME_MEV * z[2] / x[2]
        @test qke_neff(h; method=:integral) > 0

        d = qke_distribution(h, 1; basis=:mass, coordinate=:comoving)
        @test Cosmic.nu_f0(d, y[3]) ≈ masses[end, 3, 1]
        @test isfinite(Cosmic.nu_dlnf0(d, y[3]))
        dmid = qke_distribution(h, 1; basis=:mass,
            time=(x[1] + x[2]) / 2, coordinate=:comoving)
        @test Cosmic.nu_f0(dmid, y[3]) ≈
            (masses[1, 3, 1] + masses[2, 3, 1]) / 2
        Tγ2 = Cosmic._ME_MEV * z[2] / x[2]
        @test qke_scale_variable(h, Tγ2) ≈ x[2]
        # state 1 and 2 are thermal with 1.02 and 1.01 at x[2]; five nodes integrate that to 1e-3
        T4 = cos(θ)^2 * 1.02^4 + sin(θ)^2 * 1.01^4
        @test qke_neutrino_temperature(h, Tγ2) ≈ Cosmic._ME_MEV * T4^(1 / 4) / x[2] rtol = 2e-3
        @test qke_occupation(h, 1, y[3] * Cosmic._ME_MEV / x[2], Tγ2) ≈
            real(mats[2, 3, 1, 1])
        dcosmic = qke_distribution(h, 1; basis=:mass)
        scale = z[end] / (11 / 4)^(1 / 3)
        @test Cosmic.nu_f0(dcosmic, y[3] / scale) ≈ masses[end, 3, 1]
        @test_throws DomainError flavor_density_matrix(h, 0.01, y[2])

        mktempdir() do equilibrium
            writedlm(joinpath(equilibrium, "z.dat"), hcat(x, ones(3), ones(3)))
            writedlm(joinpath(equilibrium, "y_grid.dat"), y)
            fd = 1 ./ (exp.(y) .+ 1)
            writedlm(joinpath(equilibrium, "nuDens_diag1.dat"),
                hcat(x, repeat(fd', length(x), 1)))
            heq = load_flavor_density_history(equilibrium)
            Tγeq = Cosmic._ME_MEV / x[2]
            rate_qke = weak_rate(Tγeq, heq, 878.4;
                direction=1, thermal=false)
            rate_fd = weak_rate(Tγeq, Tγeq, 878.4;
                direction=1, thermal=false)
            @test rate_qke ≈ rate_fd rtol=2e-13
            @test weak_rate(Tγeq, heq, 878.4; ξ_ν=0.01, thermal=false) ≈
                weak_rate(Tγeq, Tγeq, 878.4; ξ_ν=0.01, thermal=false) rtol = 2e-6
        end

        mktempdir() do incomplete
            writedlm(joinpath(incomplete, "z.dat"), hcat(x, z, w))
            writedlm(joinpath(incomplete, "y_grid.dat"), y)
            for i in 1:2
                writedlm(joinpath(incomplete, "nuDens_diag$i.dat"),
                    hcat(x, real.(mats[:, :, i, i])))
            end
            @test_throws ArgumentError load_flavor_density_history(
                incomplete; require_coherence=true, validate=false)
        end
    end

    standard = standard_qke_history()
    @test flavor_count(standard) == 3
    validate_flavor_density_history(standard)
    # Froustey, Pitrou & Volpe (2008.01074) 3.0440, Bennett et al. (2012.02726) 3.04398
    @test qke_neff(standard) ≈ 3.0440 atol = 1e-4
    @test qke_neff(standard; method=:integral) ≈ qke_neff(standard) rtol = 1e-9
    # without the stored weights the spectrum between the nodes is interpolated instead
    no_weights = FlavorDensityHistory(standard.x, standard.y, standard.z,
        standard.w, standard.rho, standard.mass_occupation, standard.neff,
        nothing, standard.source)
    @test qke_neff(no_weights; method=:integral) ≈ qke_neff(standard) rtol = 1e-5
    mass_Neff = sum(1:3) do state
        nu_ρ_integral(0.0, qke_distribution(standard, state; basis=:mass)) /
            Cosmic.F_massless
    end
    @test mass_Neff ≈ qke_neff(standard) atol = 6e-5

    @testset "neutrino decoupling" begin
        # the kernels against the D functions of Dolgov, Hansen & Semikoz (1997), in the form of
        # Bennett et al. (2020), eqs. A.4 and A.5: ν(1) + e(2) → ν(3) + e(4)
        g_(λ, a) = λ * a < 1e-2 ? -(λ * a)^3 / 3 : λ * a * cos(λ * a) - sin(λ * a)
        nodes, weights = Cosmic._gauss_rule(12)
        D(f) = 16 / π * sum(w / 4 * f(a + (n + 1) / 4) for a in 0:0.5:3000, (n, w) in zip(nodes, weights))
        D1(a, b, c, d) = D(l -> sin(l * a) * sin(l * b) * sin(l * c) * sin(l * d) / l^2)
        D2(a, b, c, d) = -D(l -> g_(l, a) * g_(l, b) * sin(l * c) * sin(l * d) / l^4)
        D3(a, b, c, d) = D(l -> g_(l, a) * g_(l, b) * g_(l, c) * g_(l, d) / l^6)
        x, y1, y2, y3 = 1.3, 1.0, 2.0, 1.4
        ε2 = sqrt(y2^2 + x^2)
        ε4 = y1 + ε2 - y3
        y4 = sqrt(ε4^2 - x^2)
        Π1 = y1 * y3 * D1(y1, y2, y3, y4) + D2(y1, y3, y2, y4)
        Π2a = 2 * (y1 * ε2 * y3 * ε4 * D1(y1, y2, y3, y4) + D3(y1, y2, y3, y4) -
                   y1 * ε2 * D2(y3, y4, y1, y2) - y3 * ε4 * D2(y1, y2, y3, y4))
        s, t = (y1 + ε2)^2 - x^2, (y1 - y3)^2
        @test 4 * Cosmic._exchange(s, s, y1, y2, y3, y4)[1] ≈ Π2a rtol = 1e-6
        @test -2 * Cosmic._exchange(t, t, y1, y3, y2, y4)[2] ≈ Π1 rtol = 1e-6

        # equilibrium does not change, and collisions among neutrinos conserve their energy
        grid, rule = Cosmic._DecouplingGrid(30), Cosmic._gauss_rule(16)
        flat = [one(Cosmic._Mat3{Float64}) for _ in grid.y]
        bent = [Cosmic._Mat3{Float64}([1+0.02exp(-y / 9) 0.004 0.001; 0.004 1+0.005sin(y) -0.002; 0.001 -0.002 1-0.0006y])
                for y in grid.y]
        G = Cosmic.SDiagonal(0.7, -0.3, -0.3), Cosmic.SDiagonal(0.2, 0.2, 0.2)
        ΔE = total = 0.0
        for i in eachindex(grid.y)
            self, scattering, annihilation = (Cosmic._Collision[] for _ in 1:3)
            Cosmic._self_points!(self, grid, i, rule, grid.y[end])
            Cosmic._scattering_points!(scattering, grid, i, 0.5, rule, 30.0)
            Cosmic._annihilation_points!(annihilation, grid, i, 0.5, rule, 30.0)
            f = grid.f0[i]
            @test maximum(abs, Cosmic._self_collisions(self, flat, flat, flat[i] * f)) < 1e-12
            @test maximum(abs, Cosmic._electron_collisions(Cosmic._electron_weights!(zeros(4, length(flat) + 1, 2), scattering, annihilation, 1.0), flat, flat, flat[i] * f, G...)) < 1e-12
            C = tr(Cosmic._self_collisions(self, bent, bent, bent[i] * f)) * grid.w3[i] / (grid.y[i]^2 * f)
            ΔE += C
            total += abs(C)
        end
        @test abs(ΔE) < 2e-5 * total

        # the solver at low resolution against table 1 of Froustey et al., with their parameters
        froustey = (; sin²θ12=0.307, sin²θ23=0.545, sin²θ13=0.0218, Δm²21=7.53e-5, Δm²31=2.53e-3,
            couplings=(0.7312, -0.2688, 0.2312))
        for (oscillations, N, z, zν) in ((false, 3.04340, 1.39800, (1.00234, 1.00098, 1.00098)),
            (true, 3.04397, 1.39797, (1.00175, 1.00132, 1.00130)))
            FULL_TESTS || oscillations || continue
            h = neutrino_decoupling(; froustey..., oscillations, n=30, points=10, reltol=1e-6, abstol=1e-8)
            @test qke_neff(h) ≈ N atol = 2e-4
            @test h.z[end] ≈ z atol = 2e-5
            T = Cosmic._ME_MEV * h.z[end] / h.x[end]
            for α in 1:3
                @test qke_neutrino_temperature(h, T; flavor=α) * h.z[end] / T ≈ zν[α] atol = 2e-5
            end
        end
    end
end

@testset "BBN" begin
    # The spectral distortion of ν_e raises Y_p by 1.0e-4 without oscillations (Froustey & Pitrou
    # 2020, table II), less with them.
    history = standard_qke_history()
    thermal = 1 ./ (exp.(history.y' ./ (qke_neutrino_temperature.(Ref(history), qke_photon_temperature.(Ref(history), history.x)) .*
                                        history.x ./ Cosmic._ME_MEV)) .+ 1)
    ρ = copy(history.rho)
    ρ[:, :, 1, 1] .= thermal
    undistorted = FlavorDensityHistory(history.x, history.y, history.z, history.w, ρ, nothing,
        history.neff, history.momentum_weights, "thermal ν_e")
    @test 0.5e-4 < bbn(ω_b=0.02242).Y_p - bbn(ω_b=0.02242, qke_history=undistorted).Y_p < 1.1e-4
    # a small asymmetry changes little
    @test bbn(ω_b=0.02242, ξ_ν=1e-6).Y_p ≈ bbn(ω_b=0.02242).Y_p atol = 3e-6

    # The neutrino temperature is not put in by hand: it comes from entropy
    # conservation in the γ-e± plasma, and must reproduce (4/11)^(1/3) once the
    # positrons are gone.
    @test Cosmic.T_nu_over_T_gamma(10.0) ≈ 1.0 atol = 1e-4
    @test Cosmic.T_nu_over_T_gamma(1e-3) ≈ (4 / 11)^(1 / 3) rtol = 1e-6

    # The weak rates are normalised by the neutron lifetime, so as T → 0 the n→p
    # rate must collapse onto free decay.
    @test weak_rate(0.005, 0.005, 878.4; direction=1) ≈ 1 / 878.4 rtol = 1e-3
    # and p→n must shut off entirely (no positrons, no neutrinos to capture)
    @test weak_rate(0.005, 0.005, 878.4; direction=-1) < 1e-30

    # With equal photon and neutrino temperatures, a chemical potential changes
    # the detailed-balance ratio by exp(-ξ). Taking the ratio to ξ=0 isolates
    # this exact factor from the separately truncated O(1/m_N) recoil series.
    Tdb = 5.0
    ξdb = 0.4
    Γnp = weak_rate(Tdb, Tdb, 878.4; direction=1, thermal=false, ξ_ν=ξdb)
    Γpn = weak_rate(Tdb, Tdb, 878.4; direction=-1, thermal=false, ξ_ν=ξdb)
    Γnp0 = weak_rate(Tdb, Tdb, 878.4; direction=1, thermal=false)
    Γpn0 = weak_rate(Tdb, Tdb, 878.4; direction=-1, thermal=false)
    @test (Γpn / Γnp) / (Γpn0 / Γnp0) ≈ exp(-ξdb) rtol = 2e-4
    # Direct low-order smoke gate for ξ propagation through every Brown-Sawyer
    # thermal term. Production tables use n=256; n=16 is enough to catch a
    # dropped keyword or accidental reuse of the ξ=0 integrand cheaply.
    th0 = thermal_weak_correction(1.0, 0.9; direction=1, n=16)
    thξ = thermal_weak_correction(1.0, 0.9; direction=1, n=16, ξ_ν=ξdb)
    @test isfinite(thξ)
    @test thξ != th0
    if FULL_TESTS
        # Current PRIMAT's deterministic dblquad unit-test point: Tγ=10^10 K,
        # fixed Tν/Tγ=0.7138. These are raw Brown-Sawyer integrals before the
        # common neutron-lifetime normalization, so they test the quadrature
        # and every thermal sub-term directly.
        Tth = 1e10 * 8.617333262e-11
        Lth_np = Cosmic._thermal_weak_converged(
            Tth, 0.7138Tth; direction=1, n=256)
        Lth_pn = Cosmic._thermal_weak_converged(
            Tth, 0.7138Tth; direction=-1, n=256)
        @test Lth_np ≈ -1.6784941 rtol = 0.01
        @test Lth_pn ≈ 0.48664922 rtol = 0.01

        # The shipped table is uniform in ln(T). Its cubic interpolation must
        # preserve the strongly curved real/virtual cancellation near 1 MeV.
        Ttab = 0.9482413484124507
        Tνtab = first(nu_temperatures(Ttab))
        direct_np = Cosmic._thermal_weak_converged(
            Ttab, Tνtab; direction=1, n=256)
        direct_pn = Cosmic._thermal_weak_converged(
            Ttab, Tνtab; direction=-1, n=256)
        @test Cosmic._thermal_lookup(Ttab, 1) ≈ direct_np rtol = 0.01
        @test Cosmic._thermal_lookup(Ttab, -1) ≈ direct_pn rtol = 0.01
    end

    # Born phase-space factor: the literature value is 1.6360.
    @test Cosmic._LAMBDA0 ≈ 1.6360 rtol = 1e-4

    # The forward rates are measured cross-sections and cannot be derived -- but
    # the *thermal averaging* that turned σ(E) into the tabulated N_A<σv> can be
    # redone from scratch. Recompute the three deuterium-burning rates by direct
    # Gamow integration of the published S-factor polynomials (Pisanti et al 2021,
    # Appendix A -- the exact fits behind PArthENoPE 3.0, LUNA data included) and
    # demand the tables reproduce them. This is the strongest check a measured
    # rate admits: the physics layer (barrier penetration + Maxwell average) is
    # verified, the data layer is pinned to its published source.
    @testset "weak rates: exact limits" begin
        # a cold gas leaves the free decay, slowed down by the motion of the neutron, 1 - (3/2) T/m_n
        for T in (1e-4, 1e-3, 5e-3)
            @test 878.4 * weak_rate(T, 0.714T, 878.4) - 1 ≈ -1.5T / 939.565 rtol = 0.1
        end
        # equilibrium at one temperature: n_n/n_p = (m_n/m_p)^{3/2} exp(-Q/T - ξ)
        for T in (0.1, 0.3, 1.0), ξ in (0.0, 0.1)
            Γ(direction) = weak_rate(T, T, 878.4; direction, thermal=false, ξ_ν=ξ)
            @test Γ(-1) / Γ(1) ≈ (939.56542 / 938.27209)^1.5 * exp(-1.29333236 / T - ξ) rtol = 6e-5
        end
    end

    @testset "forward rates vs S-factors" begin
        function NA_sigmav(S_MeVb, Z1Z2, μ_u, T9)
            kT = 0.086173332621 * T9
            bG = 0.9895339 * Z1Z2 * sqrt(μ_u)          # 2πη = bG/√E, E in MeV
            I = quadgk(E -> S_MeVb(E) * exp(-bG / sqrt(E) - E / kT), 0.0, 40kT;
                rtol=1e-8)[1]
            6.02214076e23 * 1e-24 * 2.99792458e10 *
                sqrt(8 / (π * μ_u * 931.49410242)) * kT^(-1.5) * I
        end
        S_dpγ(E) = (0.2121 + 5.975E + 5.463E^2 - 1.665E^3) * 1e-6
        S_ddn(E) = 0.05225 + 0.3655E - 0.1799E^2 + 0.05832E^3 - 0.007393E^4
        S_ddp(E) = 0.05520 + 0.2151E - 0.02555E^2
        μ_dp = 2.01355321 * 1.00727647 / (2.01355321 + 1.00727647)
        μ_dd = 2.01355321 / 2
        r_dpγ = Cosmic._load_rate("d_p__He3_g")
        r_ddn = Cosmic._load_rate("d_d__He3_n")
        r_ddp = Cosmic._load_rate("d_d__t_p")
        for T9 in (0.3, 0.5, 0.8, 1.0)
            @test NA_sigmav(S_dpγ, 1.0, μ_dp, T9) ≈ r_dpγ(T9) rtol = 0.02
            @test NA_sigmav(S_ddn, 1.0, μ_dd, T9) ≈ r_ddn(T9) rtol = 0.02
            @test NA_sigmav(S_ddp, 1.0, μ_dd, T9) ≈ r_ddp(T9) rtol = 0.02
        end
    end

    # Every stored reverse-rate coefficient set must agree with the one derived
    # from masses and spins. α to 0.5% (the stored values carry 5 digits and
    # slightly different mass tables), β exactly, γ to 0.15 (≈ 13 keV in Q).
    for r in Cosmic._network(:full)
        α, β, γ = Cosmic.detailed_balance(r.reactants, r.products)
        @test isapprox(α, r.α; rtol=5e-3)
        @test β == r.β
        @test isapprox(γ, r.γ; atol=0.15)
    end
    # Li7 + d → Li8 + p absorbs energy, and its table holds 1e-70 where the rate is too small
    # to write down. Times exp(γ/T9) that would be a reverse rate of 1e38 at T9 = 0.009.
    reverse(r, T9) = r.rate(T9) * r.α * T9^r.β * exp(r.γ / T9)
    for r in Cosmic._network(:full), T9 in (0.005, 0.009, 0.02, 0.1)
        @test 0 <= reverse(r, T9) <= 1e10
    end
    absorbing = only(r for r in Cosmic._network(:full) if r.γ > 0)
    @test absorbing.rate(0.009) == 0
    @test absorbing.rate(1.0) ≈ 7.59e5 rtol = 0.01
    # Charge and baryon number balance in every reaction (γ carries neither).
    for r in Cosmic._network(:full)
        @test sum(Cosmic.NUC_A[i] for i in r.reactants) ==
              sum(Cosmic.NUC_A[i] for i in r.products)
        @test sum(Cosmic.NUC_Z[i] for i in r.reactants) ==
              sum(Cosmic.NUC_Z[i] for i in r.products)
    end

    # The fast lane reads the stored exact standard solution. The full-physics tests below
    # reruns the live networks, so the stored result cannot mask solver drift.
    c = cosmology(Yp=:bbn)
    b = primordial_bbn(c)
    # Baryon number is conserved by the equations, so this measures the solver.
    @test sum(Cosmic.NUC_A .* b.Y) ≈ 1.0 rtol = 1e-10
    @test sum(Cosmic.NUC_A .* bbn(ω_b=0.02242, N_eff=3.044).Y) ≈ 1.0 rtol = 1e-10
    # References must match the rate compilation they test. The default chain is
    # PRIMAT throughout, so the references are PRIMAT's: CLASS's sBBN_2025_primat.dat
    # for Y_p (0.245683 at ω_b = 0.02242, τ_n = 878.4) and PRyMordial run on these
    # exact inputs with the same compilation (D/H = 2.4365e-5, He3/H = 1.0384e-5, Li7/H = 5.493e-10).
    @test b.Y_p ≈ 0.245683 rtol = 1.5e-3
    @test b.DH ≈ 2.4365e-5 rtol = 2e-3
    @test b.Li7H ≈ 5.493e-10 rtol = 5e-3
    # its tritium has decayed by now
    @test b.He3H ≈ 1.0384e-5 rtol = 1e-3
    # Same inputs as the stored key. Rounding ω_b to 0.02242 and dropping matter
    # moves D/H by 2e-4, forty times the tolerance.
    b_live = bbn(c)
    @test b_live.Y_p ≈ b.Y_p rtol = 5e-6
    @test b_live.DH ≈ b.DH rtol = 5e-6
    @test b_live.Li7H ≈ b.Li7H rtol = 5e-6

    # The PArthENoPE 3.0 core fits are the post-LUNA D/H reference (Pisanti et al
    # 2021, eq. 16: 2.51e-5 at ω_b = 0.02242, rescaled to τ_n = 878.4). The ~2.6%
    # D/H and ~13% Li7 differences between the two compilations are genuine spread
    # in the fitted cross-sections, and both configurations must land on their own
    # compilation's reference.
    if FULL_TESTS
        bp = bbn(ω_b=0.02242, N_eff=3.044, rates=:parthenope)
        @test bp.DH ≈ 2.509e-5 rtol = 0.01
        # Y_p rises with N_eff (faster expansion, earlier freeze-out, more neutrons)
        @test bbn(ω_b=0.02242, N_eff=4.044).Y_p > b.Y_p
    end

    # cosmology(Yp = :bbn) must close the loop: helium consistent with its own ω_b
    @test 0.24 < c.Yp < 0.25
end

@testset "neutrino decoupling with a lepton asymmetry" begin
    # a coarse grid and a late start, for speed
    small = (; n=8, points=4, T_start=12.0, T_average=5.0, reltol=1e-5, abstol=1e-8)
    g = Cosmic._DecouplingGrid(8)
    w2 = Cosmic._moment_weights(g, 2) ./ g.f0
    # 6∫(ϱ - ϱ̄)y²dy/2π², which is ξ for a small asymmetry and aT = 1
    excess(h, j) = [6sum(w2[i] * real(h.rho[j, i, f, f] - h.antineutrinos[j, i, f, f]) for i in 1:8) / 2π^2 for f in 1:3]
    none = asymmetric_neutrino_decoupling(0.0; small...)
    usual = neutrino_decoupling(n=8, points=4, T_start=12.0)
    @test qke_neff(none) ≈ qke_neff(usual) rtol = 2e-5
    @test maximum(maximum(abs, excess(none, j)) for j in eachindex(none.x)) < 1e-12
    # without oscillations each flavour keeps its number, and N_eff grows by 30/7 (ξ/π)² for each
    alone = asymmetric_neutrino_decoupling((0.05, -0.02, 0.03); small..., oscillations=false)
    @test excess(alone, 1) ≈ excess(alone, length(alone.x)) rtol = 1e-4
    plain = neutrino_decoupling(n=8, points=4, T_start=12.0, oscillations=false)
    @test qke_neff(alone) - qke_neff(plain) ≈ 30 / 7 * sum(abs2, neutrino_degeneracy(alone, 0.05)) / π^2 rtol = 0.05
    # threads must not share anything: unequal flavours give the same numbers again
    @test asymmetric_neutrino_decoupling((0.05, -0.02, 0.03); small..., oscillations=false).rho == alone.rho
    # oscillations move it between the flavours and keep the sum; figure 10 of arXiv:2110.11889 ends near (0.16, 0.19, 0.19)/100
    mixed = asymmetric_neutrino_decoupling((0.0, 0.005, 0.0005); small...)
    first_, last_ = excess(mixed, 1), excess(mixed, length(mixed.x))
    @test sum(first_) ≈ sum(last_) rtol = 1e-3
    @test 100last_ ≈ [0.16, 0.19, 0.19] rtol = 0.05
    # an excess of electron neutrinos makes less helium, as a thermal spectrum with the same ξ does
    ξ = neutrino_degeneracy(alone, 1.0)[1]
    b = bbn(ω_b=0.02242, qke_history=alone)
    @test b.Y_p ≈ bbn(ω_b=0.02242, ξ_ν=ξ, N_eff=qke_neff(alone)).Y_p rtol = 5e-4
    @test b.Y_p < bbn(ω_b=0.02242).Y_p - 0.01
    @test_throws ArgumentError bbn(ω_b=0.02242, qke_history=alone, ξ_ν=0.01)
    # the same spectra in a cosmology: density, helium, and which mass belongs to which state
    c = cosmology(neutrinos=alone, m_ν=[0.0, 0.0, 0.0])
    @test Cosmic._N_eff_of(c) ≈ qke_neff(alone) rtol = 3e-4
    @test c.Yp ≈ bbn(ω_b=Ω_b(c) * c.h^2, qke_history=alone).Y_p rtol = 1e-4
    plain, solved = cosmology(), cosmology(neutrinos=standard_qke_history())
    @test all(a -> isapprox(E(solved, a), E(plain, a); rtol=1e-5), (1e-8, 1e-5, 1e-2, 0.5))
    @test solved.Yp ≈ plain.Yp rtol = 2e-5
    state(k) = qke_distribution(alone, k).f0(3.0)
    @test [s.f0(3.0) for s in Cosmic._mass_state_spectra(alone, [0.06, 0.0, 0.0])] == state.([3, 1, 2])
    @test [s.f0(3.0) for s in Cosmic._mass_state_spectra(alone, [0.0, 0.05, 0.0508])] == state.([3, 1, 2])       # inverted
    for bad in ((; ξ_ν=0.1), (; N_eff=3.5), (; m_ν=[0.1, 0.1, 0.1, 0.1]))
        @test_throws ArgumentError cosmology(; neutrinos=alone, bad...)
    end
    @test_throws ArgumentError asymmetric_neutrino_decoupling((0.1, 0.2))
    @test_throws ArgumentError asymmetric_neutrino_decoupling(3.0)
end
