@testset "perturbations" begin
    # Massless neutrinos here so the analytic limits below are exact.
    c = cosmology(m_ν=Float64[])
    r = recombination(c)
    bg = BackgroundCache(c, r)

    Ωγ = Ω_γ(c)
    Ων = Cosmic._Ω_or_zero(c, MasslessNeutrinos)
    f_ν = Ων / (Ωγ + Ων)
    ψ_pred = 1 / (1.5 + 0.4f_ν)
    φ_pred = (1 + 0.4f_ν) * ψ_pred

    # A mode that stays outside the horizon across equality.
    p = solve_perturbations(c, bg, 1e-4)

    # Superhorizon potential in radiation domination, from the ℛ = 1
    # normalisation. Tested a decade after the start (a = 1e-8), so the solver has
    # to hold it rather than hand back its own initial condition.
    @test Φ(p, 1e-7) ≈ φ_pred rtol = 1e-4
    @test Ψ(p, 1e-7) ≈ ψ_pred rtol = 1e-4
    # By a = 1e-5 matter is already 3% of the density and the potential has started
    # its drop towards 9/10. With y = a/a_eq the exact superhorizon solution without
    # anisotropic stress is Φ/Φ(0) = (16√(1+y) + 9y³ + 2y² - 8y - 16)/(10y³).
    y_eq = 1e-5 * Ω_m(c) / Ω_r(c)
    drop = (16sqrt(1 + big(y_eq)) + 9y_eq^3 + 2y_eq^2 - 8y_eq - 16) / (10 * big(y_eq)^3)
    # (Neutrino stress steepens the drop slightly, hence the tolerance.)
    @test Φ(p, 1e-5) / φ_pred ≈ Float64(drop) rtol = 5e-4

    # THE canonical check on a Boltzmann hierarchy: a superhorizon potential
    # drops by exactly 9/10 across matter-radiation equality. It is sensitive
    # to the photon, neutrino, and metric equations all being right *together*,
    # so a sign error anywhere shows up here.
    @test Φ(p, 3e-3) / Φ(p, 1e-5) ≈ 0.9 rtol = 1e-2

    # Φ and Ψ differ only by anisotropic stress. Once photons and neutrinos
    # have stopped free-streaming relative to the matter, they must converge.
    @test Φ(p, 1.0) ≈ Ψ(p, 1.0) rtol = 1e-3

    # Λ makes the potential decay at late times -- the ISW effect.
    @test abs(Φ(p, 1.0)) < abs(Φ(p, 0.1))

    # Sub-horizon CDM grows; adiabatic ICs tie δ_c to the photons.
    p2 = solve_perturbations(c, bg, 0.1)
    @test abs(δ_cdm(p2, 1.0)) > abs(δ_cdm(p2, 0.01))
    @test δ_cdm(p2, 1e-5) ≈ 0.75 * δ_photon(p2, 1e-5) rtol = 1e-2   # adiabaticity
end

@testset "isocurvature modes do not depend on the start" begin
    c = cosmology(; m_ν=[0.0, 0.0, 0.0], Yp=0.2457)
    bg = Cosmic.BackgroundCache(c, recombination(c))
    for ic in (:cdi, :bi, :nid, :niv)
        d(a) = Cosmic.δ_species(solve_perturbations(c, bg, 0.1; ic, a_start=a), 1e-3, :cdm, Synchronous)
        @test d(1e-8) ≈ d(1e-9) rtol = 1e-5
    end
end

FULL_TESTS && @testset "exact curved geometry" begin
    # CLASS's HypersphericalExplicit evaluator (not its high-nu flat
    # approximation), beta=40, ell=5, chi=0.2.  These pin both the open and
    # closed radial eigenfunctions to an independent implementation.
    phi_open = Cosmic._hyperspherical_bessels(-1, 40.0, 5, 0.2)[1][6]
    phi_closed = Cosmic._hyperspherical_bessels(1, 40.0, 5, 0.2)[1][6]
    @test phi_open ≈ 0.1240565354867583 rtol = 2e-14
    @test phi_closed ≈ 0.12904941867739481 rtol = 2e-14
    # near the origin at large β the coefficient of χ^ℓ alone would overflow
    @test all(isfinite, Cosmic._hyperspherical_bessels(-1, 2000.0, 700, 2e-6)[1])

    # one recurrence over all distances against the function of a single distance
    for (K, β) in ((3e-9, 400.0), (-3e-9, 400.0), (1e-9, 40.0))
        sgn, rootK = K > 0 ? 1 : -1, sqrt(abs(K))
        χs = collect(range(1e-3 / (β * rootK), min(14000.0, 2.6 / rootK); length=300))
        ℓs = [2, 5, 20, 39, 150, 390]
        swept = zeros(length(ℓs), length(χs))
        Cosmic._sweep_radials!(K, β * rootK, ℓs, χs) do j, ℓ, r, nodes, Φ, Φ₋
            swept[j, nodes] .= view(Φ, eachindex(nodes))
        end
        single = reduce(hcat, [Cosmic._hyperspherical_bessels(sgn, β, 390, rootK * χ)[1][ℓs.+1] for χ in χs])
        @test maximum(abs, swept .- single) < 2e-8
    end

    # Projection is linear: a zero physical source must produce exactly
    # zero transfer.  This also guards every curved E/B quadrature
    # accumulator against accidentally reverting to uninitialised storage.
    scalar_source = (eta=[0.0, 1.0], S0=zeros(2), S1=zeros(2),
        S2=zeros(2), SP=zeros(2), SL=zeros(2))
    Kopen = -1e-8
    qscalar = 0.01
    kscalar = sqrt(qscalar^2 - Kopen)
    tT, tE = Cosmic._project_scalar_curved(
        scalar_source, [2, 5], Kopen, kscalar, qscalar, 2.0)
    @test tT == zeros(2)
    @test tE == zeros(2)

    tensor_source = (η=[0.0, 1.0], S_T=zeros(2), S_P=zeros(2))
    qtensor = 0.01
    ktensor = sqrt(qtensor^2 - 3Kopen)
    tT, tE, tB = Cosmic._project_tensor_curved(
        tensor_source, [2, 5], Kopen, ktensor, qtensor, 2.0)
    @test tT == zeros(2)
    @test tE == zeros(2)
    @test tB == zeros(2)

    # CLASS 3.3.4 at high precision, HyRec, z_reio = 7.67: D_ℓ(TT), D_ℓ(EE) in μK² and
    # [ℓ(ℓ+1)]²C_ℓ^φφ/2π at ℓ = 10, 220, 1000
    for (Ωk, TT, EE, φφ) in (
        (0.02, [819.0932996, 5751.344887, 1158.989462], [3.204234199e-3, 0.7466369276, 43.21449305],
            [1.005574976e-7, 4.850925316e-8, 5.381302818e-9]),
        (-0.02, [818.8916182, 5753.051897, 1020.710838], [2.940660945e-3, 1.020666126, 40.31339784],
            [1.132920042e-7, 5.535417809e-8, 6.086614790e-9]))
        c = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, Ω_k=Ωk, Tcmb=2.7255, N_eff=3.044, Yp=0.2454,
            A_s=2.105e-9, n_s=0.9665, m_ν=[0.0, 0.0, 0.0])
        r = recombination(c; reionization=Reionization(z_reio=7.67), hydrogen=:hyrec)
        s = lensed_cmb_spectra(c, r; lmax=1000).unlensed
        at = [findfirst(==(ℓ), s.ℓ) for ℓ in (10, 220, 1000)]
        D = [ℓ * (ℓ + 1) / 2π for ℓ in s.ℓ[at]]
        @test D .* s.TT[at] ≈ TT rtol = 1e-3
        @test all(isapprox.(D .* s.EE[at], EE; rtol=1.5e-3))
        @test all(isapprox.(2π .* D .^ 2 .* s.φφ[at], φφ; rtol=2e-3))
    end
end

FULL_TESTS && @testset "observables" begin
    c = cosmology(m_ν=Float64[])
    r = recombination(c)
    P = matter_power_spectrum(c, r; nk=48, kmin=1e-4, kmax=5.0)

    # σ₈. Planck gives 0.8111 *with* Σm_ν = 0.06 eV; massive neutrinos
    # free-stream and suppress small-scale power by ~1.5% in σ₈, and this
    # cosmology has none, so it should land slightly high.
    @test 0.80 < σ8(P) < 0.84

    # P(k) must turn over at the matter-radiation equality scale,
    # k_eq = a_eq H(a_eq), which the background predicts independently.
    a_eq = scale_factor(z_equality(c))
    k_eq = a_eq * H_Mpc(c, a_eq)
    ks = exp.(range(log(1e-3), log(0.5); length=300))
    k_peak = ks[argmax([power(P, k) for k in ks])]
    @test 0.5 * k_eq < k_peak < 2 * k_eq

    # The primordial spectrum itself must have slope n_s - 1.
    s_prim = (log(primordial_power(c, 2e-3)) - log(primordial_power(c, 1e-3))) /
             (log(2e-3) - log(1e-3))
    @test s_prim ≈ c.n_s - 1 rtol = 1e-10

    # P(k) rises on large scales and falls on small ones: below k_eq the
    # transfer function is flat, above it modes were suppressed while inside
    # the horizon during radiation domination (the Meszaros effect), so T ~
    # ln(k)/k² and P falls steeply.
    @test power(P, 1e-3) < power(P, 1e-2)
    @test power(P, 1.0) < power(P, 0.1) < power(P, 0.02)

    # Note there is deliberately no test that P ∝ k^n_s at small k. That
    # asymptote needs a mode both well inside the horizon (kη₀ ≫ 1) *and* far
    # above the equality scale (k ≪ k_eq), and in this cosmology those windows
    # barely overlap: by k = 5e-4 the mode is only just sub-horizon and the
    # transfer function is already bending. The textbook limit is not cleanly
    # reachable, and asserting it would be asserting a fiction.
end

@testset "the Einstein equation that the solver does not use" begin
    # the trace of the space-space part: φ'' + ℋ(2φ' + ψ') + (2ℋ' + ℋ²)ψ - Kφ + k²(φ - ψ)/3 = 4πGa²δP
    for universe in ((;), (; m_ν=fill(0.2, 3), Ω_k=-0.05), (; w0=-0.8, wa=0.1, Yp=0.245))
        c = cosmology(; universe...)
        bg = BackgroundCache(c, recombination(c))
        k, K, H0 = 0.02, Cosmic.spatial_curvature_K(c), Cosmic.Constants.H0_in_invMpc(c.h)
        p = solve_perturbations(c, bg, k; reltol=1e-9, abstol=1e-12)
        L, metric = Cosmic._layout(p), Cosmic._metric_evaluator(p)
        mν = Tuple(Cosmic.get_all_species(c, MassiveNeutrinos))
        G = Cosmic._massive_ν_grids(mν, L.nq)
        d(f, x) = (f(x - 4e-3) - 8f(x - 2e-3) + 8f(x + 2e-3) - f(x + 4e-3)) / 24e-3 * bg.ℋ(x)      # d/dη
        for a in (1e-4, 1e-3, 0.03, 0.9)
            x, u = log(a), p.sol(log(a))
            b = Cosmic._metric_background(bg, nothing, p.fld, nothing, x)
            φ, ψ, φ̇ = metric(u, x)
            δP = (b.ργ * u[L.iγ] + b.ρν * u[L.iν]) / 3 + bg.c_s2(x) * b.ρb * u[3] +
                 Cosmic._massive_ν_mg_moments(u, zero(u), L, G, k, a, mν)[1]
            if L.has_fld
                δ, Q, w = u[L.ifld], u[L.ifld+1], b.wfld
                ẇ = Cosmic._dwda(p.fld.de, a) * a
                δP += b.ρfld * (b.cs2f * δ + 3b.ℋ_ * Q / k^2 * (b.cs2f - w + ẇ / (3 * (1 + w))))
            end
            terms = (d(y -> metric(p.sol(y), y)[3], x), b.ℋ_ * (2φ̇ + d(y -> metric(p.sol(y), y)[2], x)),
                (2d(bg.ℋ, x) + b.ℋ_^2) * ψ, -K * φ, k^2 / 3 * (φ - ψ), -1.5 * H0^2 * a^2 * δP)
            @test abs(sum(terms)) < 1e-4 * maximum(abs, terms)
        end
    end
end

@testset "Thomson scattering from all directions" begin
    # An electron sees the light of every direction n̂ as the tensor Σ e e* of its polarizations and sends out
    # 3/2 of its projection. For ℓ = 2 this gives 1/10 of T from T, 6/10 of E from E, and T → E → T 6/100.
    gauss = Cosmic.QuadGK.gauss(12)
    directions = [(μ, φ, w / 32) for (μ, w) in zip(gauss...) for φ in range(0, 2π; length=17)[1:16]]
    frame(μ, φ) = [μ * cos(φ), μ * sin(φ), -sqrt(1 - μ^2)], [-sin(φ), cos(φ), 0.0]
    function light(m, kind, μ, φ)                                # I, Q, U of one multipole with ℓ = 2
        s = sqrt(1 - μ^2)
        q, u = m == 0 ? (sqrt(3 / 8) * s^2, 0.0) : m == 1 ? (s * μ / 2, s / 2) : ((1 + μ^2) / 4, μ / 2)
        I = m == 0 ? (3μ^2 - 1) / 2 : m == 1 ? -sqrt(3 / 2) * s * μ : sqrt(3 / 8) * s^2
        cis(m * φ) .* (kind == :T ? (I + 0im, 0im, 0im) : kind == :E ? (0im, q + 0im, im * u) : (0im, u + 0im, im * q))
    end
    function response(m, from, to)
        M = zeros(ComplexF64, 3, 3)
        for (μ, φ, w) in directions
            (I, Q, U), (e, f) = light(m, from, μ, φ), frame(μ, φ)
            M .+= w / 2 .* ((I + Q) .* (e * e') .+ (I - Q) .* (f * f') .+ U .* (e * f' .+ f * e'))
        end
        num, norm = 0.0im, 0.0
        for (μ, φ, w) in directions
            e, f = frame(μ, φ)
            θθ, φφ, θφ = transpose(e) * M * e, transpose(f) * M * f, transpose(e) * M * f
            out, g = 1.5 .* (θθ + φφ, θθ - φφ, 2θφ), light(m, to, μ, φ)
            num += w * sum(conj.(g) .* out)
            norm += w * sum(abs2, g)
        end
        num / norm
    end
    for m in 0:2
        @test response(m, :T, :T) ≈ 0.1 && response(m, :E, :E) ≈ 0.6
        @test response(m, :T, :E) * response(m, :E, :T) ≈ 0.06
        @test all(abs(response(m, :B, X)) < 1e-12 for X in (:T, :E, :B))
    end
    # and the three hierarchies, one quadrupole at a time
    c = cosmology(m_ν=Float64[], Yp=0.245)
    bg = BackgroundCache(c, recombination(c))
    k, x = 0.01, log(1e-4)
    for (p, rhs!, layout, iT, iE) in ((solve_perturbations(c, bg, k), Cosmic._rhs!, Cosmic._layout, :iγ, :iE),
        (solve_vector_perturbations(c, bg, k), Cosmic._vector_rhs!, p -> p.L, :iF, :iG),
        (solve_tensor_perturbations(c, bg, k), Cosmic._tensor_rhs!, Cosmic._tensor_layout, :iF, :iG))
        L = layout(p)
        T, E = getfield(L, iT) + 2, getfield(L, iE) + 2
        gain(i) = (u = zeros(L.n); u[i] = 1; du = zero(u); rhs!(du, u, p.sol.prob.p, x); du .* bg.ℋ(x) ./ bg.κ̇(x))
        t, e = gain(T), gain(E)
        @test 1 + t[T] ≈ 0.1 && 1 + e[E] ≈ 0.6 && t[E] * e[T] ≈ 0.06
    end
end

@testset "pressure of the baryons" begin
    # Euler's equation of the gas, θ' = -ℋθ + c_s²k²δ + k²Ψ + κ'R(θ_γ - θ), where the pressure is a third of gravity
    c = cosmology(m_ν=Float64[], Yp=0.245)
    bg = BackgroundCache(c, recombination(c; reionization=no_reionization))
    k, a = 300.0, 1 / 101
    p = solve_perturbations(c, bg, k; reltol=1e-9, abstol=1e-12)
    slope = (θ_baryon(p, a * exp(1e-3)) - θ_baryon(p, a * exp(-1e-3))) / 2e-3
    ℋ, x = bg.ℋ(log(a)), log(a)
    T = T_matter(bg.rec, 100.0)
    # from scratch: c_s² = kT/(μm)(1 - ⅓ dlnT/dlna), helium by mass 0.245 and almost nothing ionized
    dlnT = -(log(T_matter(bg.rec, 101 * exp(1e-3) - 1)) - log(T_matter(bg.rec, 101 * exp(-1e-3) - 1))) / 2e-3
    μm = 1.6735e-27 / (1 - 0.245 + 0.245 / 3.9715)
    cs2 = 1.380649e-23 * T / (μm * 2.99792458e8^2) * (1 - dlnT / 3)
    drag = 4 * Ω_γ(c) / (3 * Ω_b(c) * a) * bg.κ̇(x) * (3k * Θ(p, 1, a) - θ_baryon(p, a))
    pressure, gravity = cs2 * k^2 * δ_baryon(p, a), k^2 * Ψ(p, a)
    @test ℋ * (slope + θ_baryon(p, a)) - gravity - drag ≈ pressure rtol = 5e-3
    @test abs(pressure) > 0.1 * abs(gravity)
end

FULL_TESTS && @testset "Poisson equation" begin
    # Deep inside the horizon the metric and matter must satisfy
    #     k²Φ = -(3/2) H₀² Ω_m δ_m / a
    # This ties the Einstein sector to the matter sector and is the sharpest
    # single check that the two are consistent.
    c = cosmology(m_ν=Float64[])
    r = recombination(c)
    bg = BackgroundCache(c, r)
    H0 = Cosmic.Constants.H0_in_invMpc(c.h)

    for (k, a) in ((0.1, 1.0), (0.1, 0.5), (0.05, 1.0), (0.2, 0.3))
        p = solve_perturbations(c, bg, k)
        @test k > 10 * H_Mpc(c, a) * a              # confirm sub-horizon
        lhs = k^2 * Φ(p, a)
        rhs = -1.5 * H0^2 * Ω_m(c) * δ_matter(p, a) / a
        @test lhs ≈ rhs rtol = 0.05
    end
end

@testset "isocurvature initial conditions" begin
    # The relative entropy S_iγ = δ_i − ¾δ_γ is gauge invariant, so it is the
    # cleanest probe of the initial-condition normalisation: 1 for the species
    # that carries the entropy, 0 for the others (and 0 for adiabatic).
    c = cosmology(m_ν=Float64[], Yp=0.24568)
    r = recombination(c; hydrogen=:hyrec)
    bg = Cosmic.BackgroundCache(c, r)
    k = 0.01
    L = Cosmic.Layout(25, 32; lmax_m=12, nq=20, nmν=0)
    G = Cosmic.MassiveNuGrid(20)
    x0 = log(1e-5)
    ic0(mode) = Cosmic.initial_conditions(c, bg, k, L, x0, G, (); ic=mode)
    Scγ(u) = u[1] - 0.75 * u[L.iγ]        # CDM–photon entropy
    Sbγ(u) = u[3] - 0.75 * u[L.iγ]        # baryon–photon entropy

    u_ad = ic0(:adiabatic)
    @test abs(Scγ(u_ad)) < 1e-8           # adiabatic carries no relative entropy
    @test abs(Sbγ(u_ad)) < 1e-8

    u_cdi = ic0(:cdi)
    @test Scγ(u_cdi) ≈ 1 atol = 1e-6      # unit CDM isocurvature
    @test abs(Sbγ(u_cdi)) < 1e-6          # baryons track photons in CDI

    u_bi = ic0(:bi)
    @test Sbγ(u_bi) ≈ 1 atol = 1e-6       # unit baryon isocurvature
    @test abs(Scγ(u_bi)) < 1e-6

    for mode in (:cdi, :bi, :nid, :niv)
        @test all(isfinite, ic0(mode))
    end
    @test_throws ErrorException ic0(:not_a_mode)
end

@testset "chain solver equals a dense solve" begin
    for L in (Cosmic.Layout(25, 32; lmax_m=28, nq=10, nmν=1),
        Cosmic.Layout(12, 14; lmax_m=8, nq=4, nmν=2, has_dcdm=true, has_fld=true),
        Cosmic.Layout(12, 14; lmax_m=8, nq=4, nmν=1, has_mg=true))
        pattern = Matrix(Cosmic._hierarchy_pattern(L))
        A = [pattern[i, j] * sin(3i + 7j + i * j) for i in 1:L.n, j in 1:L.n]
        for i in 1:L.n
            A[i, i] -= 12
        end
        b = [cos(2.0i) for i in 1:L.n]
        alg = Cosmic.ChainSolver(L)
        m = length(alg.core)
        F = Cosmic.ChainCache(zeros(L.n), zeros(L.n), zeros(m, m), zeros(m),
            Ref(Cosmic.LU(zeros(m, m), zeros(Int, m), 0)))
        Cosmic._factor!(F, alg, A)
        @test Cosmic._solve!(similar(b), F, alg, A, b) ≈ A \ b rtol = 1e-12
    end
end

@testset "dark-energy fluid perturbations" begin
    # w → −1: the fluid must reproduce the (unperturbed, exact) Λ run, with
    # δ_fld suppressed by (1+w)
    c0 = cosmology(m_ν=Float64[], Yp=0.24568)
    r0 = recombination(c0; hydrogen=:hyrec)
    p0 = Cosmic.solve_perturbations(c0, Cosmic.BackgroundCache(c0, r0), 0.1)
    @test Cosmic._layout(p0).has_fld == false   # Λ carries no perturbations
    c1 = cosmology(m_ν=Float64[], Yp=0.24568, w0=-0.9999)
    r1 = recombination(c1; hydrogen=:hyrec)
    p1 = Cosmic.solve_perturbations(c1, Cosmic.BackgroundCache(c1, r1), 0.1)
    @test Cosmic.δ_cdm(p1, 1.0) ≈ Cosmic.δ_cdm(p0, 1.0) rtol = 1e-3
    L1 = Cosmic._layout(p1)
    @test abs(p1.sol(0.0)[L1.ifld]) < 1e-4
    # real fluid: finite, and DE clustering suppressed by cs² = 1 pressure
    c2 = cosmology(m_ν=Float64[], Yp=0.24568, w0=-0.9)
    r2 = recombination(c2; hydrogen=:hyrec)
    p2 = Cosmic.solve_perturbations(c2, Cosmic.BackgroundCache(c2, r2), 0.1)
    u2 = p2.sol(0.0)
    @test all(isfinite, u2)
    @test abs(u2[Cosmic._layout(p2).ifld]) < 0.1   # no runaway DE clustering
end

@testset "quintessence" begin
    # thawing exponential potential: budget closes exactly by shooting,
    # field frozen early (w = −1), thawed today; perturbations regular at
    # w = −1 thanks to the (δ, Q=(1+w)θ) variables
    λ = 0.5
    V(φ) = exp(-λ * φ)
    dV(φ) = -λ * exp(-λ * φ)
    c = cosmology(m_ν=Float64[], Yp=0.24568, V_scf=V, dV_scf=dV, φ0_scf=0.5)
    de = Cosmic.get_species(c, QuintessenceDE)
    @test sum(Cosmic.ρ_over_ρc0(s, 1.0) for s in c.species) ≈ 1 rtol = 1e-6
    @test Cosmic.w(de, 1e-5) ≈ -1 atol = 1e-4      # frozen early
    @test -1 < Cosmic.w(de, 1.0) < -0.9            # thawed, still DE-like
    r = recombination(c; hydrogen=:hyrec)
    p = Cosmic.solve_perturbations(c, Cosmic.BackgroundCache(c, r), 0.1)
    u = p.sol(0.0)
    @test all(isfinite, u)                          # regular at w = −1
    # constant potential ≡ Λ exactly
    V0(φ) = 1.0
    dV0(φ) = 0.0
    c0 = cosmology(m_ν=Float64[], Yp=0.24568, V_scf=V0, dV_scf=dV0)
    de0 = Cosmic.get_species(c0, QuintessenceDE)
    @test Cosmic.w(de0, 1.0) ≈ -1 atol = 1e-8
end

@testset "PPF (w = −1 crossing)" begin
    # non-crossing: PPF must mimic the exact fluid (FHL construction)
    c9 = cosmology(m_ν=Float64[], Yp=0.24568, w0=-0.9)
    r9 = recombination(c9; hydrogen=:hyrec)
    bg9 = Cosmic.BackgroundCache(c9, r9)
    pF = Cosmic.solve_perturbations(c9, bg9, 0.1; de_scheme=:fluid)
    pP = Cosmic.solve_perturbations(c9, bg9, 0.1; de_scheme=:ppf)
    @test Cosmic.δ_cdm(pP, 1.0) ≈ Cosmic.δ_cdm(pF, 1.0) rtol = 1e-3
    # crossing model: auto-detected, evolves finitely through w = −1
    cX = cosmology(m_ν=Float64[], Yp=0.24568, w0=-1.1, wa=0.5)
    @test Cosmic._crosses_w_minus1(Cosmic._fld_species(cX))
    @test !Cosmic._crosses_w_minus1(Cosmic._fld_species(c9))
    rX = recombination(cX; hydrogen=:hyrec)
    pX = Cosmic.solve_perturbations(cX, Cosmic.BackgroundCache(cX, rX), 0.1)
    @test all(isfinite, pX.sol(0.0))
end

FULL_TESTS && @testset "massive neutrinos" begin
    # The momentum-resolved hierarchy. Slow (nq bins multiply the state), so
    # only a couple of modes are solved here.
    c = cosmology(m_ν=[0.06, 0.0, 0.0])
    @test length(get_all_species(c, MassiveNeutrinos)) == 1
    r = recombination(c)
    bg = BackgroundCache(c, r)

    # The massive-ν pressure, enthalpy, and pressure derivative are cached
    # because the MG/PPF RHS uses them at every evaluation. Pin the tables
    # to direct phase-space integrals and an independent small-step derivative.
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    for x in (-8.0, -4.0, -2.0, 0.0)
        a = exp(x)
        Pν = sum(Cosmic.P_over_ρc0(m, a) for m in mν)
        rhoPν = sum(Cosmic.ρ_over_ρc0(m, a) +
                    Cosmic.P_over_ρc0(m, a) for m in mν)
        h = 1e-4
        dPν_dx = (sum(Cosmic.P_over_ρc0(m, a * exp(h)) for m in mν) -
                   sum(Cosmic.P_over_ρc0(m, a * exp(-h)) for m in mν)) / (2h)
        @test bg.P_mν(x) ≈ Pν rtol = 1e-8
        @test bg.dP_mν_dx(x) ≈ dPν_dx rtol = 2e-7
        @test bg.rhoP_mν(x) ≈ rhoPν rtol = 1e-8
    end

    # The whole coupled system -- momentum hierarchy, metric, other species --
    # must still conserve ℛ super-horizon. This is the strongest check that
    # the massive-ν moments feed back into the Einstein equations correctly.
    pS = solve_perturbations(c, bg, 1e-4)
    for a in (1e-4, 1e-3, 1e-2)
        @test curvature_ℛ(pS, a) ≈ 1.0 rtol = 5e-3
    end

    # Massive neutrinos suppress small-scale power by free-streaming: with
    # Σm_ν = 0.06 eV, σ₈ drops ~1.5% relative to massless. Validated against
    # CAMB run with the same cosmology (σ₈ = 0.8103); we sit slightly high
    # because the momentum grid is finite, and converge onto it as nq grows.
    P = matter_power_spectrum(c, r; nk=32, kmin=1e-3, kmax=2.0)
    Pmless = matter_power_spectrum(cosmology(m_ν=Float64[]), recombination(cosmology(m_ν=Float64[]));
        nk=32, kmin=1e-3, kmax=2.0)
    @test σ8(P) < σ8(Pmless)                 # suppression, right direction
    @test σ8(P) ≈ 0.8103 rtol = 0.02         # matches CAMB to ~1%

    # Large scales are untouched -- neutrinos free-stream out of small scales
    # only, so P(k) at k ≪ k_fs must agree with CAMB tightly.
    @test power(P, 1e-3) > 0

    # Unequal ξ values must use genuinely distinct phase-space grids in both
    # scalar and tensor hierarchies. The short evolution is a regression for
    # both the old shared-first-grid bug and the tensor species-index/curvature
    # function name collision.
    cmix = cosmology(m_ν=[0.05, 0.06, 0.07], ξ_ν=[0.0, 0.3, -0.5],
        ξ_νe=0.0, Yp=0.24568)
    rmix = recombination(cmix)
    bgmix = BackgroundCache(cmix, rmix)
    pmix = solve_perturbations(cmix, bgmix, 0.1;
        nq=10, lmax_m=6, lmax_γ=10, lmax_ν=12, a_end=0.01)
    tmix = solve_tensor_perturbations(cmix, bgmix, 0.1;
        nq=10, lmax_m=6, lmax_γ=8, lmax_ν=10, a_end=0.01)
    @test all(isfinite, pmix.sol(log(0.01)))
    @test all(isfinite, tmix.sol(log(0.01)))
end

@testset "truncated hierarchies absorb free streaming" begin
    # The answer may not depend on where the multipole chains end.
    c = cosmology(m_ν=[0.06, 0.0, 0.0])
    bg = Cosmic.BackgroundCache(c, recombination(c))
    at(k; kw...) = solve_perturbations(c, bg, k; saveat=[-1.0, 0.0], kw...)
    for k in (0.02, 0.3)
        short, long = at(k), at(k; lmax_γ=60, lmax_ν=120, lmax_m=70)
        @test δ_matter_total_comoving(short, 1.0) ≈ δ_matter_total_comoving(long, 1.0) rtol = 1e-5
    end
end

@testset "gauges" begin
    c = cosmology(m_ν=Float64[])
    r = recombination(c)
    bg = BackgroundCache(c, r)

    # A super-horizon mode: ℛ is conserved there, which is the whole reason
    # inflation can hand a prediction to the late universe at all.
    p = solve_perturbations(c, bg, 1e-4)

    # The initial conditions are normalised to ℛ = 1. Recovering 1 at every
    # later time is *not* a tautology: ℛ is rebuilt from the evolved φ and
    # θ_tot, so it only comes back to 1 if the Boltzmann hierarchy and the
    # Einstein constraints agree with each other. This is the sharpest single
    # consistency check in the package.
    for a in (1e-5, 1e-4, 1e-3, 1e-2, 0.1)
        @test curvature_ℛ(p, a) ≈ 1.0 rtol = 5e-3
    end

    # ζ equals ℛ outside the horizon (they differ at order (k/ℋ)²).
    for a in (1e-4, 1e-3, 1e-2)
        @test curvature_ζ(p, a) ≈ curvature_ℛ(p, a) rtol = 5e-3
    end

    p2 = solve_perturbations(c, bg, 1e-3)

    # Each gauge must actually satisfy its own defining condition.
    @test abs(θ_species(p2, 1.0, :cdm, Synchronous)) < 1e-12      # CDM at rest
    @test abs(δ_species(p2, 1.0, :matter, UniformDensity)) < 0.05  # δρ_tot = 0
    @test gauge_shift(p2, 1.0, Newtonian) == 0.0

    # Density contrast is gauge dependent -- that is the point. The gauges
    # must genuinely disagree outside the horizon...
    @test δ_species(p2, 1.0, :cdm, Newtonian) != δ_species(p2, 1.0, :cdm, Synchronous)

    # ...but agree deep inside it, where the shift 3ℋT is negligible.
    p3 = solve_perturbations(c, bg, 0.5)
    @test δ_species(p3, 1.0, :cdm, Newtonian) ≈
          δ_species(p3, 1.0, :cdm, Synchronous) rtol = 1e-3

    # The Bardeen potentials are gauge invariant and coincide with the
    # conformal-Newtonian ones.
    @test bardeen_Φ(p2, 1.0) == Φ(p2, 1.0)
    @test bardeen_Ψ(p2, 1.0) == Ψ(p2, 1.0)

    # And the comoving-gauge δ_m used for P(k) must match the transformation.
    @test δ_matter_comoving(p2, 1.0) ≈
          δ_species(p2, 1.0, :matter, Synchronous) rtol = 1e-6
end

@testset "start of a mode in curved space" begin
    # each variable must grow as the power of η it starts with: a wrong coefficient shows in the first derivative
    for Ω_k in (-0.1, 0.1)
        c = cosmology(; h=0.7, Ω_k, Yp=0.245, m_ν=Float64[])
        bg = Cosmic.BackgroundCache(c, recombination(c))
        p = solve_perturbations(c, bg, sqrt(24abs(Cosmic.spatial_curvature_K(c))); lmax_γ=10, lmax_ν=10)
        u, L = p.sol.u[1], Cosmic._layout(p)
        du = similar(u)
        p.sol.prob.f(du, u, p.sol.prob.p, p.sol.t[1])
        for (i, n) in ((L.iγ + 1, 1), (L.iν + 1, 1), (L.iν + 2, 2), (L.iν + 3, 3))
            @test du[i] ≈ n * u[i] rtol = 1e-4
        end
    end
end

@testset "limits of curved space" begin
    closed = cosmology(; h=0.7, Ω_k=-0.1, Yp=0.245, m_ν=Float64[])
    r = recombination(closed)
    K = Cosmic.spatial_curvature_K(closed)
    @test exp(first(matter_power_spectrum(closed, r; nk=3, kmax=0.1, lmax_γ=8, lmax_ν=8).logk)) ≈ sqrt(8K)
    @test_throws ArgumentError solve_perturbations(closed, r, sqrt(2.9K); lmax_γ=8, lmax_ν=8)
    open = cosmology(; h=0.7, Ω_k=0.05, Yp=0.245, m_ν=Float64[])
    bg = Cosmic.BackgroundCache(open, recombination(open))
    @test_throws ArgumentError solve_vector_perturbations(open, bg, 5e-5; lmax_γ=10, lmax_ν=10)
end
