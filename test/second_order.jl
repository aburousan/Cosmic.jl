@testset "second-order angular foundation" begin
    t = Cosmic.SecondOrderTriangle(0.1, 0.2, 0.25)
    @test t.k1 * t.sin1 ≈ t.k2 * t.sin2 rtol = 2e-15
    @test Cosmic._k_spherical(t, 1, 0) + Cosmic._k_spherical(t, 2, 0) ≈ t.k
    @test Cosmic._k_spherical(t, 1, -1) + Cosmic._k_spherical(t, 2, -1) ≈ 0 atol = 1e-16
    @test Cosmic._k_spherical(t, 1, 1) + Cosmic._k_spherical(t, 2, 1) ≈ 0 atol = 1e-16
    @test_throws DomainError Cosmic.SecondOrderTriangle(1.0, 1.0, 2.1)

    # Scalar rotations and their negative-m reality relation.
    @test Cosmic._rotate_scalar(t, 1, 1, 0) ≈ t.cos1 rtol = 2e-15
    @test Cosmic._rotate_scalar(t, 1, 1, 1) ≈ -t.sin1 / sqrt(2) rtol = 2e-15
    @test Cosmic._rotate_scalar(t, 1, 1, -1) ≈ t.sin1 / sqrt(2) rtol = 2e-15
    @test Cosmic._rotate_scalar(t, 2, 1, 1) ≈ t.sin2 / sqrt(2) rtol = 2e-15

    # Coupling identities from the primary harmonic derivation.
    for l in 2:8, m in -l:l, m1 in (m-1):(m+1)
        @test Cosmic._Rplus(l, m1, m) ≈ -(l + 2) * Cosmic._Cplus(l, m1, m)
        @test Cosmic._Rminus(l, m1, m) ≈ (l - 1) * Cosmic._Cminus(l, m1, m)
        @test Cosmic._Kplus(l, m1, m) ≈ -(l + 2) * Cosmic._Dplus(l, m1, m)
        @test Cosmic._Kminus(l, m1, m) ≈ (l - 1) * Cosmic._Dminus(l, m1, m)
        @test Cosmic._Kzero(l, m1, m) ≈ -Cosmic._Dzero(l, m1, m)
    end
    @test Cosmic._Dzero(7, 0, 0) == 0

    # Known Wigner values, permutation symmetry and the monopole LOS identity.
    for j in 0:8
        @test Cosmic._wigner3j(j, j, 0, 0, 0, 0) ≈ (-1)^j / sqrt(2j + 1) rtol = 2e-14
    end
    @test Cosmic._wigner3j(2, 3, 4, 1, -2, 1) ≈
          (-1)^(2 + 3 + 4) * Cosmic._wigner3j(3, 2, 4, -2, 1, 1) rtol = 2e-14
    @test Cosmic._wigner3j(2, 2, 2, 2, 2, -4) == 0
    for Ls in 0:8
        @test Cosmic._J_T(Ls, 0, 0, 1.2) ≈
              (-1)^Ls * Cosmic.sphericalbesselj(Ls, 1.2) rtol = 3e-14
    end

    # Complete +/-m layout and collision invariants of the pure operator.
    L = Cosmic.SecondOrderLayout(4, 4, 4)
    @test length(L.I) == 25
    @test length(L.E) == 21 == length(L.B)
    @test length(L.N) == 25
    y = randn(L.n)
    dy = similar(y)
    Cosmic._second_order_radiation_linear!(dy, y, L, 0.0, 3.0)
    @test dy[L.I[(0, 0)]] == 0                 # Thomson conserves intensity monopole
    @test all(isfinite, dy)
    fill!(y, 0)
    y[L.E[(3, 1)]] = 1
    Cosmic._second_order_radiation_linear!(dy, y, L, 0.0, 3.0)
    @test dy[L.E[(3, 1)]] == -3

    # The exact STF geometry reconstructs the total k-aligned tensor.
    tg = Cosmic.SecondOrderTriangle(0.17, 0.11, 0.21)
    for m in (-2, -1, 1, 2)
        tsum = Cosmic._tensor_product(tg, 1, 1, m) +
               2Cosmic._tensor_product(tg, 1, 2, m) +
               Cosmic._tensor_product(tg, 2, 2, m)
        @test tsum ≈ 0 atol = 2e-17
    end
    @test Cosmic._tensor_product(tg, 1, 1, 0) +
          2Cosmic._tensor_product(tg, 1, 2, 0) +
          Cosmic._tensor_product(tg, 2, 2, 0) ≈ 2tg.k^2/3

    # The Einstein kernels must obey the exchange parity
    # Q_m(k2,k1)=(-1)^m Q_m(k1,k2).
    q1 = Cosmic.FirstOrderMetricSnapshot(0.13, 0.11, -0.007, -0.006, 0.001)
    q2 = Cosmic.FirstOrderMetricSnapshot(-0.08, -0.06, 0.004, 0.003, -0.0007)
    qs = Cosmic._einstein_quadratic_sources(tg, q1, q2, 0.09, -0.003;
        a=0.2, rho_dipole1=0.04, rho_dipole2=-0.03)
    ts = Cosmic.SecondOrderTriangle(tg.k2, tg.k1, tg.k)
    qx = Cosmic._einstein_quadratic_sources(ts, q2, q1, 0.09, -0.003;
        a=0.2, rho_dipole1=-0.03, rho_dipole2=0.04)
    @test qs.QTT ≈ qx.QTT
    @test qs.QST ≈ qx.QST
    @test qs.QTR ≈ qx.QTR
    for m in -2:2
        @test qs.QSS[m] ≈ (-1)^m * qx.QSS[m]
        @test qs.QSS_prime[m] ≈ (-1)^m * qx.QSS_prime[m]
    end

    # Full quadratic Liouville block: a vanishing metric gives exactly no
    # source, and swapping the two convolution legs gives (-1)^m.
    q0 = Cosmic.FirstOrderMetricSnapshot(0.0, 0.0, 0.0, 0.0, 0.0)
    rr = Cosmic.FirstOrderRadiationSnapshot(randn(7), randn(7), randn(7))
    zsrc = Cosmic._quadratic_radiation_liouville(tg, q0, q0, rr, rr, L)
    @test all(iszero, values(zsrc.I))
    @test all(iszero, values(zsrc.E))
    @test all(iszero, values(zsrc.B))
    @test all(iszero, values(zsrc.N))
    r1 = Cosmic.FirstOrderRadiationSnapshot(randn(7), randn(7), randn(7))
    r2 = Cosmic.FirstOrderRadiationSnapshot(randn(7), randn(7), randn(7))
    ls = Cosmic._quadratic_radiation_liouville(tg, q1, q2, r1, r2, L)
    lx = Cosmic._quadratic_radiation_liouville(ts, q2, q1, r2, r1, L)
    for species in (:I, :E, :B, :N), lm in keys(ls[species])
        @test ls[species][lm] ≈ (-1)^lm[2] * lx[species][lm] atol = 2e-15
    end


    b1 = Cosmic.FirstOrderBaryonSnapshot(0.2, 0.25, -0.03, -0.025)
    b2 = Cosmic.FirstOrderBaryonSnapshot(-0.1, -0.08, 0.02, 0.018)
    tc = Cosmic._quadratic_thomson(tg, q1, q2, r1, r2, b1, b2, L;
        rho_gamma_over_rho_b=0.7)
    tx = Cosmic._quadratic_thomson(ts, q2, q1, r2, r1, b2, b1, L;
        rho_gamma_over_rho_b=0.7)
    for species in (:I, :E, :B), lm in keys(tc[species])
        @test tc[species][lm] ≈ (-1)^lm[2] * tx[species][lm] atol = 2e-15
    end
    @test tc.baryon_monopole == -0.7tc.I[(0, 0)]
    @test all(tc.baryon_dipole[m] == -0.7tc.I[(1, m)] for m in -1:1)

    d1 = Cosmic.FirstOrderMatterSnapshot(0.2, -0.03)
    d2 = Cosmic.FirstOrderMatterSnapshot(-0.1, 0.02)
    ml = Cosmic._quadratic_matter_liouville(tg, q1, q2, d1, d2)
    mx = Cosmic._quadratic_matter_liouville(ts, q2, q1, d2, d1)
    @test ml.monopole ≈ mx.monopole
    @test ml.pressure ≈ mx.pressure
    @test all(ml.dipole[m] ≈ (-1)^m * mx.dipole[m] for m in -1:1)
    @test all(ml.quadrupole[m] ≈ (-1)^m * mx.quadrupole[m] for m in -2:2)
end

@testset "second-order evolution" begin
    # valid degenerate triangles are accepted
    @test Cosmic.SecondOrderTriangle(0.05, 0.04, 0.09).sin1 == 0
    @test Cosmic.SecondOrderTriangle(0.2, 0.199995, 1e-5).k == 1e-5

    # ratios of 3j symbols against integer arithmetic, where an upward recursion explodes
    function ratio(a, b, c, m)
        e = b * (b + 1) - a * (a + 1) - c * (c + 1)
        u, v, P = big(1), big(e ÷ 2), big(1)
        for i in 1:m
            d = big(a + i) * (a - i + 1) * (c + i) * (c - i + 1)
            P *= d
            i < m && ((u, v) = (v, (e + 2i^2) * v - d * u))
        end
        Float64(BigFloat(v) / sqrt(BigFloat(P)))
    end
    for (a, b, c) in ((8, 6, 4), (40, 80, 40), (80, 2000, 1920), (60, 60, 60), (100, 20, 100))
        ρ = zeros(min(a, c, 80) + 1)
        Cosmic._wigner3j_ratio!(ρ, a, b, c)
        @test all(m -> isapprox(ρ[m+1], ratio(a, b, c, m); rtol=1e-9, atol=1e-13), 1:length(ρ)-1)
    end

    flat = cosmology(; h=0.6777, Ω_b=0.0483, Ω_c=0.2589, N_eff=3.04, m_ν=[0.0, 0.0, 0.0],
        A_s=2.2e-9, n_s=0.96)
    rec = recombination(flat; reionization=no_reionization)
    C = Cosmic.Constants
    n, T = Cosmic.n_e(rec, 1000.0), flat.Tcmb * 1001
    @test 2 / 3 * Cosmic._kompaneets_Λ(n, T, 2000.0) / C.k_B_SI ≈
          8 * C.σ_T_SI * C.a_rad_SI * T^4 / (3 * C.m_e_SI * C.c_SI) * n * (T - 2000.0)

    # A mode much longer than the horizon is a change of coordinates, τ → τ + ε, x → (1+λ)x,
    # so the second-order solution is known from the first-order one.
    bg = Cosmic.BackgroundCache(flat, rec)
    t = Cosmic.SecondOrderTimes(bg; dτ=1.5, early=0.08, τ_free=650.0, growth=1.02)
    k, long, e = 0.02, 2e-5, 0.005
    fo = Cosmic.first_order_modes(bg, t; ks=[long, k * exp(-e), k, k * exp(e)], lmax=14,
        lmax_ν=17, lmax_src=9)
    X(i, q) = fo.f[i, q, 3, :]
    sl = Cosmic._first_order_slots(9)
    δγ, τ = X(sl.I, 1), t.τ[3, :]
    ε = -δγ ./ (4 .* t.ℋ[3, :])
    @test maximum(abs, δγ[10:end-60] ./ 4 .- X(Cosmic._FO_φ, 1)[10:end-60] .+ 1) < 1e-3    # ζ = -ℛ
    function rate(y, j)
        a, b = τ[j] - τ[j-1], τ[j+1] - τ[j]
        ((y[j+1] - y[j]) / b * a + (y[j] - y[j-1]) / a * b) / (a + b)
    end
    known(i, own, j) = ε[j] * rate(X(i, 3), j) + (X(i, 4)[j] - X(i, 2)[j]) / 2e + own * X(i, 3)[j]
    s = second_order_evolution(flat, rec, k, long, k)
    for T in (30.0, 200.0, 280.0, 350.0, 600.0)
        j = argmin(abs.(τ .- T))
        φ, ψ = X(Cosmic._FO_φ, 1)[j], X(Cosmic._FO_ψ, 1)[j]
        @test s.Φ[j] ≈ known(Cosmic._FO_φ, -2φ, j) rtol = 2e-3
        @test s.Ψ[j] ≈ known(Cosmic._FO_ψ, 2ψ, j) atol = 2e-3
        @test s.I[1, j] ≈ known(sl.I, δγ[j], j) atol = 2e-2
        @test s.I[3, j] ≈ known(sl.I + 2, δγ[j], j) atol = 2e-2
        @test s.E[3, j] ≈ known(sl.E + 2, δγ[j], j) atol = 2e-3
        @test s.N[1, j] ≈ known(sl.N, δγ[j], j) atol = 3e-2
        @test s.b0[j] ≈ known(Cosmic._FO_δb, 0.75δγ[j], j) atol = 1e-2
        @test s.c0[j] ≈ known(Cosmic._FO_δc, 0.75δγ[j], j) atol = 1e-2
    end
    # the momentum constraint is not used by the solver
    @test maximum(abs, second_order_evolution(flat, rec, 0.05, 0.04, 0.03).constraint) < 2e-5
    @test size(second_order_evolution(flat, rec, 0.05, 0.04, 0.03; m=1).I, 1) == 15

    # Electrons through recombination and reionization. Beyond the horizon regions differ by their
    # age alone, so δ_e/δ_b = 1 - (d ln x_e/d ln a)/3. Inside it, denser regions reionize
    # earlier by δ ln(1+z) = b(k)δ, so δ_e/δ_b = 1 + b d ln x_e/d ln a.
    ionized = recombination(flat)
    bg = Cosmic.BackgroundCache(flat, ionized)
    t = Cosmic.SecondOrderTimes(bg; growth=1.02)
    layout = Cosmic.HelicityLayout(0, 14, 14, 17)
    for k in (2e-5, 0.05)
        Y = Cosmic._so_first_mode(layout, k, bg, t)
        δe = Cosmic._so_electron_density(layout, Y, k, bg, t)
        for z in (1100, 100, 15, 9, 7.6, 7, 5, 3.5, 1, 0)
            j = argmin(abs.(1 ./ t.a[3, :] .- 1 .- z))
            x, q = t.xs[3, j], δe[3, j] / Y[layout.b0, 3, j]
            lnx(x) = log(x_e(ionized, exp(-x) - 1))
            slope = z > 0 ? (lnx(x + 1e-3) - lnx(x - 1e-3)) / 2e-3 : 0.0
            if k < 1e-4 && z > 0
                @test q ≈ 1 - slope / 3 atol = 2e-2 rtol = 5e-3
            elseif z <= 5
                bias = 0.593 / (1 + k / (0.185 * flat.h))^0.564
                @test q ≈ 1 + bias * slope atol = 2e-2
            end
        end
    end

    @test multipole_nodes(6) == 2:6
    ns = multipole_nodes(500)
    @test first(ns) == 2 && last(ns) == 500 && issorted(ns; lt=<=)
    for L in (6, 13, 47, 100, 333, 500, 1000, 2000)
        n = multipole_nodes(L)
        top = L <= 12 ? L : L + 4maximum(diff(n))
        @test Cosmic._nodes_reach(n, Cosmic._cubic_rule(float.(n), float.(2:L))..., L, top)
    end
    @test_throws ArgumentError intrinsic_bispectrum(flat, rec; ℓmax=1000,
        ℓs=[2, 3, 4, 5, 6, 8, 10, 100, 500, 900, 950, 1000])
    dynamic = cosmology(; h=0.6777, Ω_b=0.0483, Ω_c=0.2589, N_eff=3.04, m_ν=[0.0, 0.0, 0.0], w0=-0.9, wa=-0.5)
    @test_throws ArgumentError second_order_evolution(dynamic, recombination(dynamic), 0.1, 0.1, 0.1)
end

@testset "second order with isocurvature starts" begin
    # a long wave of S_X is a universe with ρ_X(1 + S) at the same photon temperature, with its own clock: ε = ∫(Φ+Ψ)dτ, ruler and redshift
    ω = (b=0.02242, c=0.1193)
    function universe(db, dc)
        h² = 0.6766^2 + ω.b * db + ω.c * dc
        cosmology(h=sqrt(h²), Ω_b=ω.b * (1 + db) / h², Ω_c=ω.c * (1 + dc) / h², m_ν=Float64[], N_eff=3.044, Yp=0.2457)
    end
    k, long, e, when = 0.02, 2e-5, 0.01, (30.0, 200.0, 280.0, 350.0, 600.0)
    function modes(c, ks, ic)
        bg = BackgroundCache(c, recombination(c; reionization=no_reionization))
        t = Cosmic.SecondOrderTimes(bg; growth=1.02)
        Cosmic.first_order_modes(bg, t; ks, ic, with_δe=false).f[:, :, 3, :], t.τ[3, :]
    end
    function at(y, τ, T)
        i = clamp(searchsortedfirst(τ, T), 3, length(τ) - 1)
        sum(y[a] * prod((T - τ[b]) / (τ[a] - τ[b]) for b in i-2:i+1 if b != a) for a in i-2:i+1)
    end
    c = universe(0, 0)
    r = recombination(c; reionization=no_reionization)
    sl = Cosmic._first_order_slots(9)
    plain, τ0 = modes(c, [k], :adiabatic)
    for (ic, db, dc) in ((:cdi, 0, e), (:bi, e, 0))
        s = second_order_evolution(c, r, k, long, k; ic=(:adiabatic, ic))
        waves, τ = modes(c, long .* [1, 1.0001, 1.0002, 1.0003], ic)
        φ, ψ, δγ = waves[Cosmic._FO_φ, 1, :], waves[Cosmic._FO_ψ, 1, :], waves[sl.I, 1, :]
        ahead = cumsum([0; (φ[2:end] .+ ψ[2:end] .+ φ[1:end-1] .+ ψ[1:end-1]) .* diff(τ) ./ 2])
        (more, τ₊), (less, τ₋) = modes(universe(db, dc), [k], :adiabatic), modes(universe(-db, -dc), [k], :adiabatic)
        for T in when
            j = argmin(abs.(s.τ .- T))
            x = s.τ[j]
            known(v, own) = (at(more[v, 1, :], τ₊, x) - at(less[v, 1, :], τ₋, x)) / 2e + own * at(plain[v, 1, :], τ0, x) +
                            ahead[j] * (at(plain[v, 1, :], τ0, x + 0.5) - at(plain[v, 1, :], τ0, x - 0.5))
            @test s.Φ[j] ≈ known(Cosmic._FO_φ, -2φ[j]) atol = 2e-4
            @test s.Ψ[j] ≈ known(Cosmic._FO_ψ, 2ψ[j]) atol = 2e-4
            @test s.I[1, j] ≈ known(sl.I, δγ[j]) atol = 3e-3
            @test s.I[3, j] ≈ known(sl.I + 2, δγ[j]) atol = 1e-2
            @test s.c0[j] ≈ known(Cosmic._FO_δc, (ic === :cdi) + 0.75δγ[j]) atol = 2e-3
            @test s.b0[j] ≈ known(Cosmic._FO_δb, (ic === :bi) + 0.75δγ[j]) atol = 2e-2
        end
    end
    for ic in (:cdi, (:cdi, :bi))
        # the start values are the leading order in ρ_m/ρ_r, which is forgotten as 1/a²
        s, earlier = (second_order_evolution(c, r, 0.05, 0.04, 0.03; ic, a_start) for a_start in (1e-8, 1e-9))
        @test maximum(abs, s.constraint[s.a.>1e-5]) < 3e-5
        @test s.Φ[end] ≈ earlier.Φ[end] rtol = 1e-6
    end
    @test_throws ArgumentError second_order_evolution(c, r, 0.05, 0.04, 0.03; ic=:niv)
end

@testset "second order with other dark energy" begin
    C = Cosmic
    universe(; kw...) = cosmology(; m_ν=Float64[], N_eff=3.044, kw...)
    for u in (universe(w0=-0.8), universe(w0=-1.2), universe(w0=-0.9, wa=0.15))
        rec = recombination(u; reionization=no_reionization)
        bg = BackgroundCache(u, rec)
        # the field at first order is the fluid of solve_perturbations with sound speed 1
        t = C.SecondOrderTimes(bg; growth=1.02)
        f = C.first_order_modes(bg, t; ks=[3e-4, 3e-3])
        for (i, k) in enumerate(f.k)
            p = solve_perturbations(u, bg, k; reltol=1e-9)
            metric = C._metric_evaluator(p)
            @test f.f[C._FO_φ, i, 3, end] ≈ metric(p.sol(0.0), 0.0)[1] rtol = 1e-5
        end
        # an Einstein equation that the solver does not use; each product of the field enters it
        for (k1, k2, k) in ((2e-4, 3e-4, 2.5e-4), (0.01, 0.012, 0.008))
            s = second_order_evolution(u, rec, k1, k2, k)
            @test maximum(abs, s.constraint[s.a.>0.05]) < (k < 1e-3 ? 1e-7 : 3e-5)
        end
    end
    # a field in a given potential stands still at first
    u = universe(V_scf=φ -> exp(-0.8φ), dV_scf=φ -> -0.8exp(-0.8φ))
    s = second_order_evolution(u, recombination(u; reionization=no_reionization), 2e-4, 3e-4, 2.5e-4)
    @test maximum(abs, s.constraint[s.a.>0.05]) < 1e-6
    # in a flat potential it never moves, which is a cosmological constant
    flat = universe(V_scf=φ -> 1.0, dV_scf=φ -> 0.0)
    Φ_today(u) = second_order_evolution(u, recombination(u; reionization=no_reionization), 5e-4, 6e-4, 4e-4).Φ[end]
    @test Φ_today(flat) ≈ Φ_today(universe()) rtol = 1e-6
    # dark energy that is not negligible at the start is refused
    @test_throws ArgumentError C.SecondOrderTimes(BackgroundCache(universe(w0=0.15), recombination(universe())))
    today(w) = (u = universe(w0=w); second_order_evolution(u, recombination(u; reionization=no_reionization), 5e-4, 6e-4, 4e-4).Φ[end])
    @test ForwardDiff.derivative(today, -0.8) ≈ (today(-0.79) - today(-0.81)) / 0.02 rtol = 2e-3
    @test today(-0.9999) ≈ today(-1.0) rtol = 1e-3
end

@testset "second order with massive neutrinos" begin
    history(m) = (c = cosmology(; h=0.6777, Ω_b=0.0483, Ω_c=0.2589, N_eff=3.04, m_ν=m, Yp=0.2477,
        A_s=2.2e-9, n_s=0.96); (c, recombination(c; reionization=no_reionization)))
    distance(a, b) = maximum(abs, a .- b) / maximum(abs, b)

    # a tiny mass must give back the massless solution, for every helicity
    massless, light = history([0.0, 0.0, 0.0]), history([1e-6, 1e-6, 1e-6])
    for (m, metric) in ((0, (:Φ, :Ψ)), (1, (:ω,)), (2, (:γ,)))
        a, b = (second_order_evolution(h..., 0.05, 0.04, 0.03; m) for h in (massless, light))
        for v in (metric..., :I, :E, :N)
            @test distance(getfield(b, v), getfield(a, v)) < 2e-6
        end
        m == 0 && @test distance(b.M[1, :], b.N[1, :]) < 1e-5
    end

    # The momentum constraint is not used by the solver. It is violated by the error of the momentum
    # integrals alone, so it has to fall with more nodes.
    heavy = history([0.3, 0.3, 0.3])
    @test maximum(abs, second_order_evolution(heavy..., 0.05, 0.04, 0.03).constraint) < 5e-4
    @test maximum(abs, second_order_evolution(heavy..., 0.05, 0.04, 0.03; nq=40).constraint) < 3e-5

    # A mode much longer than the horizon is a change of coordinates, as in the massless case.
    bg = Cosmic.BackgroundCache(heavy...)
    t = Cosmic.SecondOrderTimes(bg; growth=1.02)
    k, long, e = 0.02, 2e-5, 0.005
    fo = Cosmic.first_order_modes(bg, t; ks=[long, k * exp(-e), k, k * exp(e)])
    n, sl = length(t.ν.nodes), Cosmic._first_order_slots(9, length(t.ν.nodes))
    X(i, q) = fo.f[i, q, 3, :]
    moment(l, q) = [sum(t.ν.ρ[i, 3, j] * t.ν.v[i, 3, j]^l * fo.f[sl.M+20(i-1)+l, q, 3, j] for i in 1:n) /
                    Cosmic._background_density(t.ν, 3, j) for j in eachindex(t.h)]
    τ = t.τ[3, :]
    ε = -X(sl.I, 1) ./ (4 .* t.ℋ[3, :])
    slope(y, j) = ((y[j+1] - y[j]) * (τ[j] - τ[j-1]) / (τ[j+1] - τ[j]) +
                   (y[j] - y[j-1]) * (τ[j+1] - τ[j]) / (τ[j] - τ[j-1])) / (τ[j+1] - τ[j-1])
    known(Y, own, j) = ε[j] * slope(Y(3), j) + (Y(4)[j] - Y(2)[j]) / 2e + own * Y(3)[j]
    s = second_order_evolution(heavy..., k, long, k; growth=1.02)
    ρ = [Cosmic._background_density(t.ν, 3, j) for j in eachindex(t.h)] ./ t.a[3, :] .^ 2
    for T in (30.0, 280.0, 350.0, 600.0, 2000.0)
        j = argmin(abs.(τ .- T))
        φ, ψ = X(Cosmic._FO_φ, 1)[j], X(Cosmic._FO_ψ, 1)[j]
        @test s.Φ[j] ≈ known(q -> X(Cosmic._FO_φ, q), -2φ, j) rtol = 3e-3
        @test s.Ψ[j] ≈ known(q -> X(Cosmic._FO_ψ, q), 2ψ, j) rtol = 3e-3
        # the density contrast is relative to a background that the shift in time changes too
        for l in 0:2
            @test s.M[l+1, j] ≈ known(q -> moment(l, q), ε[j] * slope(log.(ρ), j), j) rtol = 5e-3 atol = 1e-2
        end
    end
end

@testset "helicities of a product of two fields" begin
    # Two first-order fields that are multiplied at one distance R give the reduced bispectrum G₁G₂/4. Sent through the
    # second-order projection it has every helicity, and their sum has to return it. A wrong sign of the odd ones fails.
    C, R, f = Cosmic, 3000.0, q -> exp(-(q / 0.006)^2)
    ks, kg = C._so_k_grid(1e-5, 0.02; dk=5e-4, dlnk=0.075), C._so_k_grid(1e-7, 0.0405; dk=2.5e-4, dlnk=0.05)
    qs, wq = C._projection_q(1e-5, 0.02; dq=1.2e-4, q0=5e-4)
    rs = collect(range(5.0, 7000.0; length=700))
    ℓs, top = [2, 3, 4, 10, 20], 24
    seen = [f(q) * C.sphericalbesselj(l, q * R) for q in qs, l in 2:top]
    A(l, k) = (1.0, 0.7, -0.5)[l+1] * (k / 0.005)^l * f(k)
    B(l, k) = (0.6, -0.9, 0.8)[l+1] * (k / 0.005)^l * f(k)
    table = C._projection_table(2:top, 2, qs, [R])
    onto(F) = [2 / π * sum(wq[i] * qs[i]^2 * seen[i, l] * sum(F(L, qs[i]) * table[i, L+1, 1, l] for L in 0:2)
                           for i in eachindex(qs)) for l in 1:top-1]
    G₁, G₂ = onto(A), onto(B)
    total = zeros(length(ℓs), top - 1, length(ℓs))
    misfit() = maximum(abs(total[i, b-1, j] - G₁[ℓs[i]-1] * G₂[b-1] / 4) for i in eachindex(ℓs), b in 2:top, j in eachindex(ℓs)
                       if iseven(ℓs[i] + b + ℓs[j]) && abs(ℓs[i] - b) <= ℓs[j] <= ℓs[i] + b) /
               (maximum(abs, G₁) * maximum(abs, G₂) / 4)
    errors = map(0:4) do m
        total .+= C._project_kernel(ks, ℓs, qs, wq, C._hat_functions(ks, qs), seen, [R], rs, fill(rs[2] - rs[1], 700);
            lmax_los=4, D=0.0, base=12, m) do k3, k1s, k2s
            s = C.TriangleSet(k3, m, k1s, k2s, kg, 5; lmax_los=4)
            S = zeros(length(k1s), 5, 1)
            for (n, (L, l1, l2)) in enumerate(s.product_terms), t in eachindex(k1s)
                S[t, L+1, 1] += s.products[t, n] * A(l1, k1s[t]) * B(l2, k2s[t])
            end
            S
        end
        misfit()
    end
    @test errors[5] < 1e-4
    @test all(>(1e-3), errors[1:4])
end

FULL_TESTS && @testset "intrinsic bispectrum" begin
    h = 0.6777
    c = cosmology(; h, Ω_b=0.022161 / h^2, Ω_c=0.11889 / h^2, N_eff=3.04, Yp=0.2477055,
        m_ν=[0.0, 0.0, 0.0], A_s=2.2138e-9, n_s=0.9611)
    rec = recombination(c; reionization=no_reionization)
    b = intrinsic_bispectrum(c, rec; ℓmax=40, dk=4e-3, dk_first=2.5e-3, dr=24.0)
    full = cmb_spectra(c, rec; ℓs=[2, 20, 40])
    for (i, l) in enumerate((2, 20, 40))
        @test b.Cℓ[l-1] * (c.Tcmb * 1e6)^2 ≈ full.TT[i] rtol = 5e-3
    end
    # nothing imposes the symmetry of the two first-order legs
    n = b.ℓs
    pairs = [(i, j, d) for i in eachindex(n), j in eachindex(n), d in eachindex(n)
             if i < j && iseven(n[i] + n[j] + n[d]) && abs(n[i] - n[j]) <= n[d] <= n[i] + n[j]]
    one = [b.legs[1, 1, 1][i, n[j]-1, d] / b.Cℓ[n[i]-1] / b.Cℓ[n[j]-1] for (i, j, d) in pairs]
    two = [b.legs[1, 1, 1][j, n[i]-1, d] / b.Cℓ[n[i]-1] / b.Cℓ[n[j]-1] for (i, j, d) in pairs]
    @test sum(abs2, one .- two) < 1e-3 * sum(abs2, one)
    # Sachs-Wolfe plateau: b = -6 f_NL (C₁C₂ + C₂C₃ + C₃C₁), lowered by the ISW effect
    x = reduced_bispectrum(b, 4, 6, 6)
    @test -6 < x.loc / (2b.Cℓ[3] * b.Cℓ[5] + b.Cℓ[5]^2) < -4
    # the local shape against CAMB 1.6.5, in μK³
    for (ls, camb) in (((6, 10, 10), -3.3425e-2), ((6, 20, 20), -8.838e-3), ((6, 20, 24), -7.5803e-3))
        @test reduced_bispectrum(b, ls...).loc * (c.Tcmb * 1e6)^3 ≈ camb rtol = 5e-3
    end
    # lensing by the potentials along the way: C^Tφ C_ℓ
    Tφ = cmb_spectra(c, rec; ℓs=[5], lensing=true).Tφ[1] / (c.Tcmb * 1e6)
    @test b.lensing[1, 1, 1][4, 39] ≈ Tφ * b.Cℓ[39] rtol = 1e-2
    F = fisher_fNL(b)
    @test abs(F.correlation) < 1
    @test F.F[2, 2] > 0
    @test_throws DomainError reduced_bispectrum(b, 2, 2, 3)
    # a sky without lenses, then one with them
    s = lensed_cmb_spectra(c, rec; lmax=40, dl_buffer=200)
    C = b.Cℓ[1:39] .* (c.Tcmb * 1e6)^2
    bare = (; lensed=LensedCMBSpectra(s.lensed.ℓ, C, C, zero(C), zero(C)), unlensed=s.unlensed)
    G = fisher_fNL(b, c, bare; lensing_variance=false)
    @test G.F[1:2, 1:2] ≈ F.F rtol = 1e-10
    @test G.cumulative ≈ F.cumulative rtol = 1e-10
    V = fisher_fNL(b, c, bare)
    @test all(i -> 0 < V.F[i, i] < G.F[i, i], 1:3)
end

@testset "lensing variance" begin
    # the closed form against the inverse of the whole covariance of random bispectra with one ℓ₁
    rng = Cosmic.Random.MersenneTwister(3)
    for nf in 1:2, l in (2, 17)
        n, M = l - 1, 9
        u, v, a, cross, φφ = randn(rng, nf, M), randn(rng, nf, M), randn(rng, M), randn(rng, nf), 0.7
        gauss, overlap, response, cs = zeros(3, n, n), zeros(nf, 2, n, n), zeros(n, n), zeros(nf, n)
        gauss[:, n, n] .= (sum(abs2, u), sum(u .* v), sum(abs2, v))
        overlap[:, 1, n, n], overlap[:, 2, n, n] = u * a, v * a
        response[n, n], cs[:, n] = sum(abs2, a), cross
        _, F = Cosmic._lensed_fisher(gauss, overlap, response, cs, fill(φφ, n))
        V = [cross[i] * cross[j] + φφ * (i == j) for i in 1:nf, j in 1:nf] ./ (2l + 1)
        noise = kron(a * a', V)
        cov = noise + [Float64(i == j) for i in axes(noise, 1), j in axes(noise, 2)]
        B = hcat(vec(u), vec(v), vec(cross * a'))
        @test F ≈ B' * (cov \ B) rtol = 1e-12
    end
end

@testset "correlation of the E modes with the lenses" begin
    # CAMB 1.6.5 with accuracy boosts 3, raw C_ℓ: φφ, Tφ and Eφ in μK. The last one comes from reionization.
    c = cosmology(; h=0.7, Ω_b=0.0226 / 0.49, Ω_c=0.112 / 0.49, A_s=2.1e-9, n_s=0.96, m_ν=[0.0, 0.0, 0.0], Yp=0.24, N_eff=3.046)
    r = recombination(c; reionization=Reionization(z_reio=10.699), hydrogen=:recfast, photoionization=:gas)
    s = cmb_spectra(c, r; lmax=100, ℓs=[2, 5, 12, 100], lensing=true)
    @test s.φφ ≈ [8.5591081e-9, 5.3440361e-10, 2.8611177e-11, 5.8811933e-15] rtol = 1e-3
    @test s.Tφ[[1, 2, 4]] ≈ [1.47823630e-3, 1.23813359e-4, 2.31179475e-9] rtol = 1e-3
    @test s.Eφ[1:3] ≈ [-7.0468331e-6, -6.6571151e-7, 1.5148180e-8] rtol = 2e-3
end

@testset "late time steps of the second-order solver" begin
    # one short wavelength of the temperature: the steps must follow the Doppler term after reionization
    c = cosmology(; h=0.678, Ω_b=0.0483, Ω_c=0.259, m_ν=[0.0, 0.0, 0.0], Yp=0.2477)
    r = recombination(c; reionization=Reionization(z_reio=11.464))
    bg = Cosmic.BackgroundCache(c, r)
    k = 0.2
    function transfer(step_max)
        t = Cosmic.SecondOrderTimes(bg; dτ=3.0, growth=1.02, step_max, nq=14)
        fo = Cosmic.first_order_modes(bg, t; ks=[0.19, k, 0.21, 0.22], lmax=14, lmax_ν=17, lmax_src=9, with_δe=true)
        Cosmic._first_order_transfer(fo, t, Cosmic.LineOfSightTimes(bg, t), 2700, [k], bg.η(0.0))[1, :]
    end
    fine, used, coarse = transfer(4.0), transfer(Cosmic._late_step(2k)), transfer(60.0)
    size(x) = sqrt(sum(abs2, x))
    @test size(used .- fine) < 2e-2 * size(fine)
    @test size(coarse .- fine) > 5 * size(used .- fine)
end

@testset "mixtures of adiabatic and isocurvature waves" begin
    c = cosmology(m_ν=Float64[], N_eff=3.044, Yp=0.2457)
    r = recombination(c; reionization=no_reionization)
    light(ic) = second_order_evolution(c, r, 0.03, 0.02, 0.025; ic).I[1:3, end-200:end]
    α = 0.3
    # a product of two first-order waves: each part of the mixture meets each part of the other
    parts = light(:adiabatic) .+ α .* (light((:adiabatic, :cdi)) .+ light((:cdi, :adiabatic))) .+ α^2 .* light(:cdi)
    mixed = light((adiabatic=1, cdi=α))
    @test maximum(abs, mixed .- parts) < 1e-9 * maximum(abs, mixed)
    @test_throws ArgumentError second_order_evolution(c, r, 0.03, 0.02, 0.025; ic=(adiabatic=1, tensor=1))
    # Cℓ of the mixture is that of the first-order code
    m = intrinsic_bispectrum(c, r; ℓmax=30, ic=(adiabatic=1, cdi=α))
    one = cmb_spectra(c, r, PrimordialMatrix([:adiabatic, :cdi]; amp=c.A_s .* [1 α; α α^2], tilt=fill(c.n_s, 2, 2)); lmax=30)
    i = findfirst(==(20), one.ℓ)
    @test m.Cℓ[19] * (c.Tcmb * 1e6)^2 ≈ one.TT[i] rtol = 5e-3
end

@testset "what second order refuses" begin
    c = cosmology(m_ν=Float64[], N_eff=3.044, Yp=0.2457)
    r = recombination(c; reionization=no_reionization)
    # the start does not matter where it is allowed; earlier, rounding errors would take over, and the constraint does not show it
    today(ks...; kw...) = second_order_evolution(c, r, ks...; kw...).Φ[end]
    @test today(0.03, 0.02, 0.025; a_start=3e-9) ≈ today(0.03, 0.02, 0.025) rtol = 1e-6
    @test today(1e-5, 1e-5, 1.5e-5; a_start=1e-7) ≈ today(1e-5, 1e-5, 1.5e-5) rtol = 1e-4
    @test_throws ArgumentError today(0.03, 0.02, 0.025; a_start=1e-11)
    @test_throws ArgumentError today(1e-4, 1e-4, 1.5e-4; a_start=5e-9)
    @test_throws ArgumentError Cosmic.SecondOrderTimes(BackgroundCache(c, r); a_start=1e-11)
    w = cosmology(m_ν=Float64[], N_eff=3.044, Yp=0.2457, Ω_c=0.0, Ω_wdm=0.2607, m_wdm=3.0)
    @test_throws ArgumentError second_order_evolution(w, recombination(w; reionization=no_reionization), 0.3, 0.2, 0.25; a_start=1e-11)
end
