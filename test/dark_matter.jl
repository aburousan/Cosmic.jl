@testset "halos and kinetic decoupling" begin
    c = cosmology(Yp=0.24568)
    for model in (:press_schechter, :sheth_tormen)      # all mass sits in halos
        @test Cosmic.quadgk(x -> Cosmic._multiplicity(exp(x), model), -60, 4)[1] ≈ 1 rtol = 1e-6
    end
    # read off Fig. 3.8 of Facchinetti (2021): k_fs today for m = 10 GeV [1/pc]
    @test free_streaming_k(c; m=1e4, T_kd=1e2) / 1e6 ≈ 1.0 rtol = 0.1
    @test free_streaming_k(c; m=1e4, T_kd=1.0) / 1e6 ≈ 0.11 rtol = 0.1
    # k_fs ∝ (m T_kd)^{1/2} up to the logarithm, exactly ∝ m^{1/2}
    @test free_streaming_k(c; m=4e4, T_kd=1.0) ≈ 2 * free_streaming_k(c; m=1e4, T_kd=1.0)
    P = matter_power_spectrum(c, recombination(c); kmax=5.0)
    M8 = 4π / 3 * Cosmic._ρ_halo(c) * (8 / c.h)^3
    @test σ_M(c, P, M8) ≈ σ8(P) rtol = 1e-5
    slope = (log(σ_M(c, P, M8 * 1.001)) - log(σ_M(c, P, M8 / 1.001))) / (2log(1.001))
    @test -Cosmic._σ_and_slope(P, 8 / c.h)[2] / 3 ≈ slope rtol = 1e-4
    @test halo_mass_function(c, P, 1e14) > halo_mass_function(c, P, 1e15) > 0
    @test_throws ArgumentError halo_mass_function(c, P, 1e3)      # P(k) does not reach

    # Tinker et al. (2010): the amplitude in table 4 follows from ∫ b f dν = 1
    for (Δ, α) in ((200, 0.368), (300, 0.363), (400, 0.385), (600, 0.389))
        β, γ, φ = Cosmic._TINKER[1:3, findfirst(==(Δ), Cosmic._TINKER_Δ)]
        @test Cosmic._tinker(0.0, Δ)(1.0) / ((1 + β^(-2φ)) * exp(-γ / 2)) ≈ α rtol = 6e-3
    end
    # and at z = 1 the fit agrees with the one of Tinker et al. (2008), eqs. 3-8
    α = 10^-(0.75 / log10(200 / 75))^1.2
    for ν in (0.6, 1.0, 2.0, 3.0)
        σ = 1.686 / ν
        old = 0.186 * 2^-0.14 * ((σ / (2.57 * 2^-α))^-(1.47 * 2^-0.06) + 1) * exp(-1.19 / σ^2)
        @test Cosmic._tinker(1.0, 200)(ν) ≈ old rtol = 0.06
    end
    @test_throws ArgumentError halo_mass_function(c, P, 1e14; model=:tinker, Δ=100)
    # ∫ b f dν = 1 also where f falls off slowest towards small ν
    let y = log10(3200), e = exp(-(4 / y)^4)
        b(ν) = 1 - (1 + 0.24y * e) * ν^(0.44y - 0.88) / (ν^(0.44y - 0.88) + 1.686^(0.44y - 0.88)) + 0.183ν^1.5 + (0.019 + 0.107y + 0.19e) * ν^2.4
        f = Cosmic._tinker(3.0, 3200)
        @test quadgk(x -> b(exp(x)) * f(exp(x)), -700, -60, -10, 0, 3)[1] ≈ 1 rtol = 1e-4
    end
    # a narrow bump in the spectrum makes σ rise with the radius in places: a number of halos stays positive
    lk = collect(range(log(1e-5), log(20.0); length=801))
    δ = [sqrt((1e-10 + 100exp(-(log(exp(x) / 5.3) / 0.06)^2)) / primordial_power(c, exp(x))) for x in lk]
    @test halo_mass_function(c, MatterPowerSpectrum(c, 0.0, lk, δ, Cosmic.TransferTable(lk, δ)), 4π / 3 * Cosmic._ρ_halo(c)) > 0

    # hot gas
    few = (; nz=4, nM=12, Mmin=1e13)
    function late(A)
        cp = cosmology(; Yp=0.24568, A_s=A)
        late_y_distortion(cp, recombination(cp; reionization=Reionization(heat=5.0)); few...)
    end
    y = late(c.A_s)
    @test 6e-7 < y.halos < 1.5e-6
    # diffuse gas: τ kT/(m_e c²) at about 10⁴ K
    @test 5e-8 < y.gas < 1.2e-7
    @test y.y == y.halos + y.gas
    slope = ForwardDiff.derivative(A -> late(A).halos, c.A_s)
    @test slope ≈ (late(1.01c.A_s).halos - late(0.99c.A_s).halos) / (0.02c.A_s) rtol = 1e-3
    @test 2 < slope * c.A_s / y.halos < 3.5            # between σ₈⁴ and σ₈⁷ for these masses
end

@testset "thermal relic density" begin
    # Saikawa & Shirai, arXiv:2005.03544, data file of Fig. 2 (Majorana, Ω h² = 0.12)
    c = cosmology(Yp=0.24, Ω_c=0.12 / 0.6766^2)
    for (m, σv) in ((10.03, 3.90776e-26), (1009.0, 4.34273e-26), (98560.0, 2.11008e-26))
        @test thermal_cross_section(c; m) ≈ σv rtol = 3e-3
    end
    @test relic_density(c; m=1e5, σv=2.1e-26) ≈ relic_density(c; m=1e5, σv=T -> 2.1e-26)
    # annihilation too weak to follow the equilibrium even at first, and one that grows at late times until today:
    # the same equations solved by another program, from T = 10 m to a = 1
    d = cosmology()
    @test relic_density(d; m=1e5, σv=1e-34) ≈ 4.3745e6 rtol = 1e-3
    @test relic_density(d; m=100.0, σv=T -> 2.5e-26 * max(1, 0.01 / max(T, 1e-10))) ≈ 0.199618 rtol = 2e-3
    # p_ann = σv/m for a self-conjugate particle: 3e-26 cm³/s, 10 GeV
    @test Injection(1e4, 3e-26).p_ann ≈ 3e-32 / 1.78266e-26 rtol = 1e-5
end

@testset "kinetic decoupling" begin
    # reference: an independent velocity hierarchy (Hermite moments of the same
    # Fokker-Planck equation), δ per unit ζ at T = 0.2 MeV for T_kd = 20 MeV
    c = cosmology(Yp=0.24)
    d = KineticDecoupling(c; m=1e5, T_kd=20.0)
    kd = Cosmic._aH_radiation(c, 20.0)
    a_end = Cosmic._a_of_T(c, 0.2)
    for (x, δ) in ((3.0, -20.07407), (8.0, 27.24513))
        t = Cosmic._decoupling_history(d, x * kd; nstep=60, a_end)
        @test Cosmic._density_today(t, x * kd, true) ≈ δ rtol = 4e-4
    end
    @test decoupling_transfer(d, 1e5) ≈ 1 atol = 0.02
    @test abs(decoupling_transfer(d, 1e7)) < 1e-6
    @test Cosmic._decoupling_temperature(d) ≈ 20 rtol = 1e-8
    @test_throws ArgumentError decoupling_transfer(d, 10.0)
    @test_throws ArgumentError KineticDecoupling(c; m=1e5)
end

@testset "dark matter-baryon scattering" begin
    # CLASS 3.4.5 (idm_b, high precision): m = 1 GeV, σ = 1e-25 cm², n = 0
    c = cosmology(h=0.6766, m_ν=Float64[], Yp=0.246)
    r0 = recombination(c)
    r = recombination(c; scattering=DarkMatterScattering(m=1.0, σ0=1e-25))
    # coupled to the plasma early on (the coupling grows as (1+z)^{3/2} over H), colder later
    @test T_dark_matter(r, 3e7) ≈ c.Tcmb * (1 + 3e7) rtol = 0.01
    @test T_dark_matter(r, 100.0) < T_matter(r, 100.0)
    # locked to the light, each dark-matter particle takes as much heat from it as a gas particle
    strong = recombination(c; scattering=DarkMatterScattering(m=1.0, σ0=1e-21))
    n_χ = Ω_c(c) * Cosmic.Constants.ρ_crit_SI(c.h) * Cosmic.Constants.c_SI^2 / 1.602176634e-10 * (1 + 1e5)^3
    gas = n_H_of_z(c, 1e5) * (1 + f_He(c) + x_e(r0, 1e5))
    @test Cosmic.adiabatic_cooling_rate(c, strong, 1e5) / Cosmic.adiabatic_cooling_rate(c, r0, 1e5) ≈ 1 + n_χ / gas rtol = 2e-3
    δ(rec, k) = Cosmic.δ_matter_comoving(solve_perturbations(c,
            Cosmic.BackgroundCache(c, rec), k; saveat=[-0.01, 0.0]), 1.0)
    for (k, ratio) in ((0.2, 0.910478), (0.5, 0.671751), (1.0, 0.298379))
        @test (δ(r, k) / δ(r0, k))^2 ≈ ratio rtol = 3e-3
    end
    @test_throws ArgumentError DarkMatterScattering(m=1.0, σ0=1e-25, n=-5)
    # No scattering at all, and the derivative there. The dark-matter temperature follows σ0
    # linearly only below about 1e-32 cm², where the difference is lost in the modes.
    response(σ) = δ(recombination(c; scattering=DarkMatterScattering(m=1.0, σ0=σ)), 0.5)
    @test response(0.0) ≈ δ(r0, 0.5) rtol = 1e-6
    @test ForwardDiff.derivative(response, 0.0) ≈
          (4response(1e-30) - 3response(0.0) - response(2e-30)) / 2e-30 rtol = 1e-2
    T_early(σ) = Cosmic._early_dm_temperature(DarkMatterScattering(m=1.0, σ0=σ), c, 1e4)[2][end]
    @test ForwardDiff.derivative(T_early, 0.0) ≈ T_early(1e-36) / 1e-36 rtol = 2e-4
    # helium: ratio of the two terms of arXiv:1808.00001, eq. A12, for m_He = 4 m_H
    for n in (-2, 0, 2), m in (0.5, 10.0)
        Tb, Tχ, mH, Y = 3e8, 1e8, Cosmic._m_p_GeV, c.Yp    # bulk velocity negligible
        rate(σ_He) = Cosmic.drag_rate(DarkMatterScattering(; m, σ0=1e-26, n, σ_He), c, 1e4, Tb, Tχ)
        x = Tχ * mH / (Tb * m)
        F = 3 * (1 + mH / m) / (1 + 4mH / m) * ((1 + 4x) / 4 / (1 + x))^((n + 1) / 2)
        @test rate(3e-26) / rate(0.0) ≈ 1 + Y / (1 - Y) * F rtol = 1e-2
    end
end

@testset "axions" begin
    c = cosmology()
    # mass from QCD: 5.69 µeV for f_a = 10¹² GeV, and the lattice values of the susceptibility
    @test axion_mass(1e12) ≈ 5.69e-6 rtol = 1e-3
    @test axion_decay_constant(axion_mass(3e11)) ≈ 3e11
    @test topological_susceptibility(1.0)^(1 / 4) ≈ 75.44 rtol = 1e-5
    @test topological_susceptibility(1000.0) ≈ exp10(-8.17) * 197.3269804^4 rtol = 1e-6
    @test topological_susceptibility(119.99) ≈ topological_susceptibility(120.01) rtol = 1e-3
    @test topological_susceptibility(6000.0) / topological_susceptibility(3000.0) ≈ 2.0^-8.16 rtol = 1e-6
    # all of the dark matter: 28 ± 2 µeV at the mean angle 2.155 (Borsanyi et al. 2016)
    @test axion_density(c; m_a=28e-6, θ=2.155) ≈ Ω_c(c) * c.h^2 rtol = 0.07

    # a constant mass in pure radiation: θ = Γ(5/4) (2/mt)^(1/4) J_1/4(mt)
    m, T, f = 3e-20, 1e-3, 1e17
    H = Cosmic._H_MeV(c, T)
    mt = m * 1e-6 / 2H
    amplitude² = (Cosmic.gamma(5 / 4) * 1e-3)^2 * sqrt(2 / mt) * 2 / (π * mt)
    s_ratio = Cosmic._entropy_today(c) / (2π^2 / 45 * g_star_s(T) * T^3)
    small = axion_density(c; m_a=m, θ=1e-3, f_a=f, mass=:constant)
    @test small ≈ (m * 1e-6 * f * 1e3)^2 / 2 * amplitude² * s_ratio / Cosmic._ρ_crit_h2 rtol = 2e-3
    # a wide swing, against the equation of the pendulum integrated for 300 periods: θ'' + 3θ'/2t + sin θ = 0
    function swing(θ0)
        f!(u, _, t) = [u[2], -1.5u[2] / t - sin(u[1])]
        u = Cosmic.solve(Cosmic.ODEProblem(f!, [θ0, -0.4e-3 * sin(θ0)], (1e-3, 2000.0)), Cosmic.Vern9(); reltol=1e-11, abstol=1e-14, maxiters=10^7).u[end]
        (u[2]^2 / 2 + 1 - cos(u[1]) + 1.5u[1] * u[2] / 4000) * 2000^1.5
    end
    @test axion_density(c; m_a=m, θ=2.8, f_a=f, mass=:constant) / small ≈ swing(2.8) / swing(1e-3) rtol = 2e-3

    # the angle fluctuates by H/2πf, and for a small angle the density goes as θ²
    f, A = axion_decay_constant(1e-6), axion_isocurvature(c; m_a=1e-6, θ=0.05, H_inf=1e8)
    @test A ≈ (axion_density(c; m_a=1e-6, θ=0.05) / (Ω_c(c) * c.h^2) * 1e8 / (π * f * 0.05))^2 rtol = 1e-3
    for bad in ((; m_a=-1e-6, θ=1.0), (; m_a=1e-6, θ=4.0), (; m_a=1e-6, θ=Float64(π)), (; m_a=1e-20, θ=1.0, mass=:constant),
        (; m_a=1e-6, θ=1.0, mass=:qdc), (; m_a=1e-32, θ=1.0, f_a=1e17, mass=:constant))
        @test_throws ArgumentError axion_density(c; bad...)
    end
    @test_throws ArgumentError axion_isocurvature(c; m_a=1e-6, θ=1.0, H_inf=1e14)
    @test_throws ArgumentError axion_isocurvature(c; m_a=1e-6, θ=3.0, H_inf=1e8)          # more than all the dark matter
    @test_throws ArgumentError axion_isocurvature(c; m_a=1e-6, θ=1e-6, H_inf=1e10)        # fluctuations wider than the angle
    @test_throws ArgumentError axion_density(c; m_a=1e-20, θ=1.0, f_a=1e17, mass=T -> 2.0)
    # a tiny angle only scales the solution, and the derivatives are those of the differences
    @test axion_density(c; m_a=1e-6, θ=1e-14) ≈ 1e-22 * axion_density(c; m_a=1e-6, θ=1e-3) rtol = 1e-6
    g(m) = axion_density(c; m_a=m, θ=1.0)
    @test ForwardDiff.derivative(g, 1e-6) ≈ (g(1.001e-6) - g(0.999e-6)) / 2e-9 rtol = 1e-4
    top(θ) = axion_density(c; m_a=1e-5, θ)
    @test ForwardDiff.derivative(top, π - 1e-3) ≈ (top(π - 1e-3 + 1e-6) - top(π - 1e-3 - 1e-6)) / 2e-6 rtol = 1e-3
end

@testset "sterile neutrinos made by oscillations" begin
    C = Cosmic
    # collisions of massless particles with Boltzmann statistics can be done by hand: Γ = (8/3π) G_F² p ρ-weighted cross sections
    rule, y = C._gauss_rule(16), 3.0
    unit = 8 / (3π) * 6 / (2π^2) * y
    @test C._sterile_cut(y, 0.0, 0.0, 0.0, :self, rule; classical=true) ≈ (2 + 4 / 3) * unit rtol = 1e-6
    L, R = -0.273, 0.233
    @test C._sterile_cut(y, 0.0, 0.0, 0.0, :scatter, rule, L, R; classical=true) ≈ 8 / 3 * (L^2 + R^2) * unit rtol = 1e-6
    @test C._sterile_cut(y, 0.0, 0.0, 0.0, :pair, rule, L, R; classical=true) ≈ 2 / 3 * (L^2 + R^2) * unit rtol = 1e-6
    # with a massless target the two products of a charged-current reaction can change places, also near the threshold
    for (b, c) in ((0.0, 2.0), (0.5, 3.0))
        @test C._sterile_cut(y, 0.0, b, c, :U, rule; classical=true) ≈ C._sterile_cut(y, 0.0, c, b, :U, rule; classical=true) rtol = 1e-10
    end
    # an excess of ν_μ at 10 MeV, where muons are gone, stays in the neutrinos: ξ = 6 n/T³
    @test C._sterile_bath(10.0, 2, :entropy).xi ≈ 6 rtol = 3e-3

    c = cosmology(Yp=0.2457)
    Y = 9e-5
    o = sterile_neutrinos(c; m=7.115, sin2_2θ=8e-12, flavor=:μ, asymmetry=Y)
    # the asymmetry goes into the sterile neutrinos and nowhere else
    @test o.asymmetry + sum(o.weights .* (o.f .- o.fbar)) ≈ Y rtol = 1e-8
    @test all(0 .<= o.f .<= 0.5) && sum(o.weights .* o.f) > 1000sum(o.weights .* o.fbar)
    fine = sterile_neutrinos(c; m=7.115, sin2_2θ=8e-12, flavor=:μ, asymmetry=Y, nq=1024, nt=8000)
    @test o.Ωh2 ≈ fine.Ωh2 rtol = 1e-3
    # where the charge and the resonance move each other strongly, plain iteration does not settle
    for Y in (2e-5, 1e-4)
        strong = sterile_neutrinos(c; m=7.1, sin2_2θ=1e-10, asymmetry=Y)
        @test strong.asymmetry + sum(strong.weights .* (strong.f .- strong.fbar)) ≈ Y rtol = 1e-8
        @test strong.Ωh2 ≈ sterile_neutrinos(c; m=7.1, sin2_2θ=1e-10, asymmetry=Y, nq=1024, nt=8000).Ωh2 rtol = 5e-3
    end
    # without an asymmetry the yield is proportional to the mixing, and both signs are alike
    a, b = (sterile_neutrinos(c; m=7.0, sin2_2θ=s) for s in (1e-10, 2e-10))
    @test b.Ωh2 ≈ 2a.Ωh2 rtol = 1e-3
    @test a.f ≈ a.fbar
    @test ForwardDiff.derivative(s -> sterile_neutrinos(c; m=7.0, sin2_2θ=s * 1e-10).Ωh2, 1.0) ≈ a.Ωh2 rtol = 1e-3
    # the spectrum goes on into the perturbations
    u = cosmology(; o.cosmology_args..., Ω_c=Ω_c(c) - o.cosmology_args.Ω_wdm)
    @test Ω_m(u) ≈ Ω_m(c) rtol = 1e-3
    @test sterile_neutrinos(c; m=7.0, sin2_2θ=0.0).Ωh2 == 0
    @test_throws ArgumentError sterile_neutrinos(c; m=-7.0, sin2_2θ=1e-10)
    @test_throws ArgumentError sterile_neutrinos(c; m=7.0, sin2_2θ=1e-10, flavor=:x)
    @test_throws ArgumentError sterile_neutrinos(c; m=7100.0, sin2_2θ=1e-10)        # eV given for keV
end

@testset "light axions" begin
    base = (; m_ν=Float64[], Yp=0.2457)
    mode(c, k; kws...) = solve_perturbations(c, BackgroundCache(c, recombination(c)), k; kws...)
    # m²φ²/2 as dark energy: the field equation against the quintessence solver, which evolves a fluid with sound speed 1
    φ0 = 2.5
    q = cosmology(; base..., V_scf=φ -> φ^2, dV_scf=φ -> 2φ, φ0_scf=φ0)
    de = get_species(q, QuintessenceDE)
    H0_eV = Cosmic.H_SI(q, 0.0) * 6.582119569e-16
    x = cosmology(; base..., Ω_axion=de.Ω, m_axion=H0_eV * sqrt(6 * exp(de.lnρ(log(1e-9)))) / φ0)
    @test abs(Ω_de(x)) < 1e-9
    for a in (0.2, 0.5, 0.8)
        @test E(x, a) ≈ E(q, a) rtol = 1e-6
    end
    px, pq = mode(x, 3e-4), mode(q, 3e-4)
    @test Ψ(px, 1.0) ≈ Ψ(pq, 1.0) rtol = 1e-4
    @test δ_matter_comoving(px, 1.0) ≈ δ_matter_comoving(pq, 1.0) rtol = 1e-5

    # dark matter: like cold matter on large scales, smooth on small ones
    cold = cosmology(; base..., Ω_c=0.2607)
    for (m, k) in ((1e-26, 1e-3), (1e-24, 1e-3))
        c = cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=m)
        @test Ω_m(c) ≈ Ω_m(cold)
        p = mode(c, k)
        @test δ_matter_comoving(p, 1.0) ≈ δ_matter_comoving(mode(cold, k), 1.0) rtol = 3e-5
        @test abs(Cosmic.energy_constraint_residual(p, 1e-3)) < 3e-5
    end
    c = cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=1e-26)
    p = mode(c, 1.0)
    u = p.sol(0.0)
    @test abs(u[end-1]) < 0.2abs(u[1])
    # the mean density does not jump at the moment of the average
    s = get_species(c, LightAxion)
    f, v = Cosmic._field(s, prevfloat(exp(s.x_fluid)))
    @test s.B * (f^2 + v^2 + 3 / 100 * f * v) * exp(3 * s.x_fluid) ≈ 0.05 rtol = 1e-4
    @test_throws ArgumentError cosmology(Ω_axion=0.05)
    @test_throws ArgumentError cosmology(Ω_axion=0.05, m_axion=1e-3)
    @test_throws ArgumentError cosmology(Ω_axion=0.05, m_axion=-1e-25)
    # with decaying matter: each history solves its own equation in the common expansion, also when dark energy is a field
    d = cosmology(; base..., Ω_c=0.1607, Ω_axion=0.05, m_axion=1e-27, Ω_dcdm_ini=0.05, Γ_dcdm=100.0)
    @test sum(Cosmic.ρ_over_ρc0(s, 1.0) for s in d.species) ≈ 1 rtol = 1e-12
    parent, product, field = get_species.(Ref(d), (DecayingCDM, DecayRadiation, LightAxion))
    slope(f, a) = (f(a * exp(1e-4)) - f(a * exp(-1e-4))) / 2e-4
    for a in (1e-5, 1e-3, 0.5)
        ρd, ρr = Cosmic.ρ_over_ρc0.((parent, product), a)
        @test slope(x -> Cosmic.ρ_over_ρc0(parent, x), a) ≈ -(3 + parent.Γ / H_Mpc(d, a)) * ρd rtol = 1e-7
        @test slope(x -> Cosmic.ρ_over_ρc0(product, x), a) ≈ -4ρr + parent.Γ / H_Mpc(d, a) * ρd atol = 1e-5 * ρr
    end
    mH = 1e-27 * 1.602176634e-19 / (Cosmic.Constants.ħ_SI * Cosmic.Constants.c_SI) * Cosmic.Constants.Mpc_SI / H_Mpc(d, 1e-3)
    @test slope(x -> Cosmic._field(field, x)[1], 1e-3) ≈ mH * Cosmic._field(field, 1e-3)[2] atol = 1e-4
    flat = cosmology(; base..., Ω_c=0.1607, Ω_axion=0.05, m_axion=1e-27, Ω_dcdm_ini=0.05, Γ_dcdm=100.0, V_scf=φ -> 1.0, dV_scf=φ -> 0.0)
    @test all(a -> isapprox(E(flat, a), E(d, a); rtol=1e-10), (1e-5, 1e-3, 0.1, 1.0))
    @test abs(Cosmic.energy_constraint_residual(mode(d, 0.05), 0.1)) < 3e-5
    slow, stable = (cosmology(; base..., Ω_axion=0.05, m_axion=1e-26, kw...) for kw in ((; Ω_c=0.1607, Ω_dcdm_ini=0.05, Γ_dcdm=1e-6), (; Ω_c=0.2107)))
    @test δ_matter_comoving(mode(slow, 0.05), 1.0) ≈ δ_matter_comoving(mode(stable, 0.05), 1.0) rtol = 1e-5
    # with dark energy that crosses w = -1, a heavy axion is cold matter
    cross(; kw...) = cosmology(; base..., w0=-0.8, wa=-0.6, kw...)
    @test δ_matter_comoving(mode(cross(Ω_c=0.2107, Ω_axion=0.05, m_axion=1e-23), 1e-3), 1.0) ≈
          δ_matter_comoving(mode(cross(Ω_c=0.2607), 1e-3), 1.0) rtol = 1e-5
    # the swings beyond the cutoff lie between the nodes of a thin grid
    c = cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=1e-24)
    r = recombination(c)
    P, fine = matter_power_spectrum(c, r; kmin=0.8, kmax=3.0), matter_power_spectrum(c, r; kmin=0.8, kmax=3.0, nk=120)
    @test all(k -> isapprox(power(P, k), power(fine, k); rtol=3e-4), 1.0:0.05:2.8)
    g = ForwardDiff.derivative(m -> δ_matter_comoving(mode(cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=m * 1e-26), 0.1), 1.0), 1.0)
    d(m) = δ_matter_comoving(mode(cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=m * 1e-26), 0.1; reltol=1e-10, abstol=1e-13), 1.0)
    @test g ≈ (d(1.01) - d(0.99)) / 0.02 rtol = 1e-2
end
