@testset "derivatives through further inputs" begin
    d(f, x; h=1e-4 * x) = (f(x + h) - f(x - h)) / 2h
    c = cosmology(; h=0.7, Yp=0.245, m_ν=Float64[])
    r = recombination(c)
    share(x) = Ω_de(c) / Cosmic.E(c, exp(x))^2
    braiding(A) = stable_basis_solve(c, HorndeskiEFT(D_kin=x -> A * share(x), α_B0=0.1A)).α_B(-1.0)
    @test ForwardDiff.derivative(braiding, 1.0) ≈ d(braiding, 1.0) rtol = 1e-5
    late(z) = matter_power_spectrum(c, r; z, kmin=0.01, kmax=0.2, nk=3, lmax_γ=8, lmax_ν=8).δm[end]
    @test ForwardDiff.derivative(late, 0.5) ≈ d(late, 0.5) rtol = 1e-4
    function asymmetric(ξ_ν)
        cξ = cosmology(; h=0.7, Yp=0.245, m_ν=[0.06], ξ_ν)
        solve_perturbations(cξ, Cosmic.BackgroundCache(cξ, recombination(cξ)), 0.05; lmax_γ=8, lmax_ν=8, lmax_m=6, nq=6).sol(0.0)[1]
    end
    @test ForwardDiff.derivative(asymmetric, 0.5) ≈ d(asymmetric, 0.5; h=0.01) rtol = 1e-3
    # mixed second derivative: matrix and right-hand side carry different tags, in either order
    L = Cosmic._layout(solve_perturbations(c, r, 0.05; lmax_γ=6, lmax_ν=6))
    alg = Cosmic.ChainSolver(L)
    function solved(a, b)
        A = zeros(typeof(a), L.n, L.n)
        foreach(i -> A[i, i] = a + 1, 1:L.n)
        b = fill(b, L.n)
        F = Cosmic.LinearSolve.init_cacheval(alg, A, b, copy(b), nothing, nothing, 10, 1e-8, 1e-8, false,
            Cosmic.LinearSolve.OperatorAssumptions())
        Cosmic._factor!(F, alg, A)
        u = similar(b, promote_type(eltype(A), eltype(b)))
        Cosmic._solve!(u, F, alg, A, b)
        u[1]
    end
    D = ForwardDiff.derivative
    @test D(a -> D(b -> solved(a, b), 1.0), 2.0) ≈ -1 / 9
    @test D(b -> D(a -> solved(a, b), 2.0), 1.0) ≈ -1 / 9
end

@testset "derivatives of the dark matter functions" begin
    c = cosmology(Yp=0.245)
    slope(f, x, h) = (f(x - 2h) - 8f(x - h) + 8f(x + h) - f(x + 2h)) / 12h
    matter(Ω_c) = cosmology(; Ω_c, Yp=0.245)
    for (f, x, h, rtol) in ((σv -> relic_density(c; m=1e4, σv), 3e-26, 9e-28, 1e-3), (m -> relic_density(c; m, σv=3e-26), 1e4, 300.0, 1e-3),
        (Ω -> thermal_cross_section(matter(Ω); m=1e4), 0.26, 0.008, 1e-3),
        (m -> decoupling_transfer(KineticDecoupling(c; m, T_kd=10.0), 1e5), 1e5, 1e2, 1e-5),
        (T -> decoupling_transfer(KineticDecoupling(c; m=1e5, T_kd=T), 1e5), 10.0, 1e-2, 1e-4),
        (Ω -> decoupling_transfer(KineticDecoupling(matter(Ω); m=1e5, T_kd=10.0), 1e5), 0.26, 1e-3, 1e-4))
        @test ForwardDiff.derivative(f, x) ≈ slope(f, x, h) rtol = rtol
    end
    # radial functions at the origin, Φ₁ = √(q²-K) r/3
    for K in (0.0, -1e-5, 1e-4)
        @test ForwardDiff.derivative(r -> Cosmic._hyperspherical_bessels(K, 0.2, 3, r)[1][2], 0.0) ≈ sqrt(0.04 - K) / 3
        @test all(isfinite, ForwardDiff.derivative(r -> Cosmic._hyperspherical_bessels(K, 0.2, 3, r)[3], 0.0))
    end
end

@testset "automatic derivatives" begin
    # ForwardDiff through each layer against central differences.
    p0 = [0.6777, 0.0483, 0.2589, 1.0, 0.965]
    build(p; kw...) = cosmology(; h=p[1], Ω_b=p[2], Ω_c=p[3], m_ν=[0.0, 0.0, 0.0], Yp=0.2477,
        A_s=2.1e-9 * p[4], n_s=p[5], kw...)
    shifted(p, i, d) = [j == i ? p[j] + d : p[j] for j in eachindex(p)]
    central(f, p, i, d) = (8 * (f(shifted(p, i, d)) - f(shifted(p, i, -d))) -
                           (f(shifted(p, i, 2d)) - f(shifted(p, i, -2d)))) / 12d
    function check(f, is, step, rtol)
        g = ForwardDiff.gradient(f, p0)
        for i in is
            @test g[i] ≈ central(f, p0, i, step * p0[i]) rtol = rtol
        end
    end

    check(p -> Cosmic.H_SI(build(p; m_ν=[0.06, 0.0, 0.0]), 2.0), 1:3, 1e-3, 1e-9)
    check(p -> z_equality(build(p)), 1:3, 1e-3, 1e-9)
    check(p -> transverse_comoving_distance(build(p), 1100.0), 1:3, 1e-3, 1e-9)
    # curvature enters the distance through the geometry too, also at Ω_k = 0
    D_M(Ωk) = transverse_comoving_distance(build(p0; Ω_k=Ωk), 1100.0)
    @test ForwardDiff.derivative(D_M, 0.0) ≈ (D_M(1e-4) - D_M(-1e-4)) / 2e-4 rtol = 1e-6
    # the damping of sound waves heats the photons in proportion to A_s
    μ_dist(A) = (c = build([p0[1:3]; A; p0[5]]); distortion_amplitudes(c, recombination(c); cooling=false).μ)
    @test ForwardDiff.derivative(μ_dist, 1.0) ≈ μ_dist(1.0) rtol = 1e-8
    # through flat space, where the radial functions become spherical Bessel functions
    volume(Ωk) = comoving_volume(build(p0; Ω_k=Ωk), 2.0)
    @test ForwardDiff.derivative(volume, 0.0) ≈ (volume(1e-3) - volume(-1e-3)) / 2e-3 rtol = 1e-5
    # d/dK of the monopole is r sin(qr)/6q
    Φ₀(K) = Cosmic._hyperspherical_bessels(K, 0.3, 8, 12.0)[1]
    @test ForwardDiff.derivative(Φ₀, 0.0)[1] ≈ 12.0 * sin(3.6) / 1.8 rtol = 1e-10
    @test ForwardDiff.derivative(Φ₀, 0.0) ≈ (Φ₀(1e-6) - Φ₀(-1e-6)) / 2e-6 rtol = 1e-6
    plain0 = build(p0)
    τz(τ) = z_reio_from_τ(plain0, τ)
    @test ForwardDiff.derivative(τz, 0.054) ≈ (τz(0.0541) - τz(0.0539)) / 2e-4 rtol = 1e-5

    check(p -> r_drag(recombination(build(p))), 1:3, 1e-3, 1e-7)
    check(p -> τ_reio(recombination(build(p); reionization=Reionization(z_reio=8p[4]))), 1:4, 1e-3, 1e-6)
    # a second derivative, of a root
    z_eq(h) = z_equality(build([h; p0[2:end]]))
    @test ForwardDiff.derivative(h -> ForwardDiff.derivative(z_eq, h), 0.68) ≈
          (z_eq(0.6868) - 2z_eq(0.68) + z_eq(0.6732)) / 0.0068^2 rtol = 1e-3

    contrast(p) = (c = build(p; m_ν=[0.06p[4], 0.0, 0.0]);
        δ_matter_total_comoving(solve_perturbations(c, recombination(c), 0.05), 1.0))
    check(contrast, 2:4, 1e-3, 1e-4)
    # A short wavelength takes 10⁵ steps, in which derivatives left out of the error control grow
    # without bound. A cross section of 10⁻²⁵ cm² has derivatives 10²⁵ times the solution.
    small_scale(h) = (c = build([h; p0[2:end]]);
        solve_perturbations(c, recombination(c), 10.0; saveat=[0.0]).sol(0.0)[1])
    @test ForwardDiff.derivative(small_scale, 0.6777) ≈
          (small_scale(0.6784) - small_scale(0.677)) / 0.0014 rtol = 1e-4
    plain = build(p0)
    drag(σ) = solve_perturbations(plain, recombination(plain;
            scattering=DarkMatterScattering(m=1.0, σ0=σ)), 0.05).sol(0.0)[1]
    @test ForwardDiff.derivative(drag, 1e-25) ≈ (drag(1.002e-25) - drag(0.998e-25)) / 4e-28 rtol = 1e-4
    P(p) = (c = build(p); power(matter_power_spectrum(c, recombination(c); nk=6, kmin=0.05, kmax=0.2), 0.05))
    check(P, 2:5, 1e-3, 1e-4)

    Y_p(ω) = bbn(; ω_b=ω, N_eff=3.044, reltol=1e-8).Y_p
    @test ForwardDiff.derivative(Y_p, 0.0222) ≈
          (8 * (Y_p(0.0223) - Y_p(0.0221)) - (Y_p(0.0224) - Y_p(0.022))) / 0.0012 rtol = 1e-5

    # Induced gravitational waves and primordial black holes. Ω_GW ∝ A² exactly.
    c = build(p0)
    peak(A, σ=0.5) = k -> A / (sqrt(2π) * σ) * exp(-log(k / 1e6)^2 / (2σ^2))
    Ωh²(A) = sigw_spectrum(peak(A), c; kmin=1e5, kmax=1e7, ks=[1e6]).Ωh²[1]
    @test ForwardDiff.derivative(Ωh², 0.01) ≈ 200 * Ωh²(0.01) rtol = 1e-10
    width(σ) = Cosmic.Ω_gw_rd(peak(0.01, σ), 1e6)
    @test ForwardDiff.derivative(width, 0.5) ≈ (width(0.501) - width(0.499)) / 0.002 rtol = 1e-4
    # the same sample, so A³ holds draw by draw
    Z(A) = sigw_Z_connected(peak(A), 1e6; f_NL=1.0, ksupp=(1e4, 1e8), N=100_000)[1]
    @test ForwardDiff.derivative(Z, 0.01) ≈ 300 * Z(0.01) rtol = 1e-8
    today(T) = sigw_spectrum(peak(0.01), cosmology(; Tcmb=T); kmin=1e5, kmax=1e7, ks=[1e6]).Ωh²[1]
    @test ForwardDiff.derivative(today, 2.7255) ≈ (today(2.7355) - today(2.7155)) / 0.02 rtol = 3e-4
    β(δc) = pbh_β(peak(0.02), 1e-6; δc)
    @test ForwardDiff.derivative(β, 0.55) ≈
          (8 * (β(0.5502) - β(0.5498)) - (β(0.5504) - β(0.5496))) / 0.0024 rtol = 1e-5
    f_pbh(h) = pbh_abundance(peak(0.01), build([h; p0[2:5]]); kmin=1e5, kmax=1e7, nk=8).f_pbh
    @test ForwardDiff.derivative(f_pbh, 0.67) ≈ (f_pbh(0.671) - f_pbh(0.669)) / 0.002 rtol = 1e-4

    # second order: one triangle today, massive neutrinos included
    for m in 0:2
        function triangle(p)
            cp = build(p; m_ν=[0.0, 0.0, 0.06])
            e = second_order_evolution(cp, recombination(cp), 0.03, 0.05, 0.06; m, lmax=8, lmax_ν=11, lmax_src=6, nq=6)
            m == 0 ? [e.Φ[end], e.b0[end], e.M[1, end]] : [m == 1 ? e.ω[end] : e.γ[end]]
        end
        J = ForwardDiff.jacobian(triangle, p0)
        for i in 1:3
            @test J[:, i] ≈ central(triangle, p0, i, 2e-3 * p0[i]) rtol = 1e-5
        end
        @test iszero(J[:, 4:5])             # per unit ℛ(k₁)ℛ(k₂)
    end

    if FULL_TESTS
        # C_ℓ at fixed wavenumbers
        bg = Cosmic.BackgroundCache(c, recombination(c))
        ks = Cosmic._projection_k_grid(bg.η(0.0), 0.03, nothing)
        solved = Cosmic._solve_k_grid(bg, bg.rec, 0.03)
        B = Cosmic.BesselTable([2, 30], 0.03 * 15500)
        function C_EE(p)
            cp = build(p)
            bgp = Cosmic.BackgroundCache(cp, recombination(cp))
            _, E = Cosmic._flat_transfers(cp, bgp, solved, ks, B; lmax_γ=20, lmax_ν=20, ic=:adiabatic, nη=1500)
            w = [primordial_power(cp, k) / k for k in ks] .* Cosmic._trapz_weights(ks)
            1e12 * Cosmic._k_integral(w, E, E)[1]
        end
        check(C_EE, 1:5, 1e-3, 1e-3)
        s = ForwardDiff.derivative(A -> cmb_spectra(build([p0[1:3]; A; p0[5]]),
                recombination(c); lmax=30, ℓs=[10]).TT[1], 1.0)
        @test s ≈ cmb_spectra(c, recombination(c); lmax=30, ℓs=[10]).TT[1] rtol = 1e-6

        # the bispectrum and f_NL; finite differences move the sampling of the coarse grid as well
        function second(p)
            cp = build(p)
            b = intrinsic_bispectrum(cp, recombination(cp); ℓmax=24, polarization=true, helicities=0:1, lmax=8,
                lmax_ν=11, lmax_src=6, dτ=6.0, kmax=0.01, dq=1.1e-4, dr=20.0)
            r, F = reduced_bispectrum(b, 10, 20, 24), fisher_fNL(b; lensing=true)
            [1e20r.intrinsic, 1e20r.delay, 1e20r.lensing, 1e20r.loc, F.f_NL, F.σ]
        end
        v, J = second(p0), ForwardDiff.jacobian(second, p0)
        @test J[1:4, 4] ≈ 2 .* v[1:4] rtol = 1e-8         # ∝ A_s²
        @test J[6, 4] ≈ -v[6] / 2 rtol = 1e-8
        @test abs(J[5, 4]) < 1e-8
        @test J[2:6, 2] ≈ central(second, p0, 2, 4e-3 * p0[2])[2:6] rtol = 1e-3
    end
end
