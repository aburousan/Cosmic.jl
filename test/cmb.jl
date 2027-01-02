FULL_TESTS && @testset "CMB spectra" begin
    # Validated against CAMB 1.6.0 run with this same cosmology. These are
    # not round numbers from a table -- they are what CAMB produces.
    c = cosmology(m_ν=Float64[])
    r = recombination(c)

    # One spectrum, several ℓ. Each cmb_spectra call is a full Boltzmann sweep
    # over k, so the ℓ list is free but extra calls are not.
    ℓs = [50, 100, 200, 210, 220, 230, 260, 400, 1000]
    camb_TT = Dict(50 => 1423.4, 100 => 2704.1, 220 => 5765.1,
        400 => 1740.4, 1000 => 1033.8)   # D_ℓ, μK²

    s = cmb_spectra(c, r; lmax=1100, ℓs=ℓs)
    D = D_ℓ(s, :TT)

    for (i, ℓ) in enumerate(ℓs)
        haskey(camb_TT, ℓ) || continue
        @test D[i] ≈ camb_TT[ℓ] rtol = 3e-3
    end

    # The first acoustic peak. Its position is fixed by θ_*, which the
    # thermodynamics layer nails to 0.001% -- so if this drifts, something
    # upstream broke. (CAMB: 221.)
    @test 200 <= s.ℓ[argmax(D)] <= 240

    # E-modes are positive; TE is a correlation and must change sign.
    @test all(D_ℓ(s, :EE) .> 0)
    @test any(D_ℓ(s, :TE) .< 0) && any(D_ℓ(s, :TE) .> 0)

    # The Doppler term fills the acoustic troughs -- it is π/2 out of phase
    # with the density. Dropping it deepens them; *reversing* its sign deepens
    # them too, by turning constructive interference into destructive. That is
    # a silent 4x error, and the peaks stay put either way, so nothing else
    # catches it.
    ℓ_trough = [400]
    D_ok = D_ℓ(cmb_spectra(c, r; lmax=500, nk=2000, ℓs=ℓ_trough), :TT)[1]
    D_off = D_ℓ(cmb_spectra(c, r; lmax=500, nk=2000, ℓs=ℓ_trough, dop=0.0), :TT)[1]
    D_bad = D_ℓ(cmb_spectra(c, r; lmax=500, nk=2000, ℓs=ℓ_trough, dop=-1.0), :TT)[1]
    @test D_off < D_ok
    @test D_bad < D_ok

    # nk_solve interpolates the smooth sources onto the dense projection
    # grid instead of solving the hierarchy at every k. Same integral, same
    # grids -- the difference against the all-k path is pure source
    # interpolation error, and at 600 solve points it must sit well below
    # the physics tolerances above.
    ℓ_fast = [50, 220, 400]
    s_fast = cmb_spectra(c, r; lmax=500, nk=2000, ℓs=ℓ_fast)
    s_full = cmb_spectra(c, r; lmax=500, nk=2000, ℓs=ℓ_fast, nk_solve=nothing)
    for w in (:TT, :EE)
        @test all(abs.(D_ℓ(s_fast, w) ./ D_ℓ(s_full, w) .- 1) .< 5e-3)
    end
end

FULL_TESTS && @testset "CMB lensing" begin
    # j_ℓ from the recurrence in ℓ against SpecialFunctions
    for x in (1e-4, 0.3, 3.0, π, 47.3, 900.0, 2600.0)
        j = Cosmic._spherical_bessels!(zeros(2001), x)
        for ℓ in (0, 1, 2, 3, 30, 47, 400, 899, 905, 2000)
            @test j[ℓ+1] ≈ Cosmic.sphericalbesselj(ℓ, x) atol = 1e-13
        end
    end

    # The Wigner d-recurrence against closed forms, and orthogonality at a
    # multipole high enough to expose recursion instability if any existed.
    μ = [0.3, -0.7]
    d(m, mp) = Cosmic._wigner_d!(zeros(2, 13), Cosmic.WignerRecurrence(m, mp, 12), μ)
    @test d(0, 0)[:, 2] ≈ μ atol = 1e-14
    @test d(0, 0)[:, 3] ≈ (3μ .^ 2 .- 1) ./ 2 atol = 1e-14
    @test d(2, -2)[:, 3] ≈ ((1 .- μ) ./ 2) .^ 2 atol = 1e-14
    @test d(2, 0)[:, 3] ≈ sqrt(6) / 4 .* (1 .- μ .^ 2) atol = 1e-14
    @test d(2, 2)[:, 3] ≈ ((1 .+ μ) ./ 2) .^ 2 atol = 1e-14

    xs, ws = Cosmic.gauss(1024)
    big = Cosmic._wigner_d!(zeros(1024, 401), Cosmic.WignerRecurrence(3, -1, 400), xs)
    aa = sum(ws .* big[:, 301] .^ 2)      # ℓ = 300
    ab = sum(ws .* big[:, 301] .* big[:, 304])
    @test aa * 601 / 2 ≈ 1 rtol = 1e-10
    @test abs(ab) < 1e-12

    # Lensing with a null potential must return the inputs exactly -- the
    # correlation-function pipeline subtracts and adds back the unlensed
    # spectra, so any asymmetry in that bookkeeping shows up here.
    L = 300
    TT0 = [l < 2 ? 0.0 : 1000.0 / l^2 for l in 0:L]
    EE0 = [l < 2 ? 0.0 : 10.0 / l^2 for l in 0:L]
    TE0 = [l < 2 ? 0.0 : -30.0 / l^2 for l in 0:L]
    out = lensed_from_cls(TT0, EE0, TE0, zeros(L + 1); lmax_out=250)
    @test out.TT[3:251] == TT0[3:251]
    @test out.EE[3:251] == EE0[3:251]
    @test out.TE[3:251] == TE0[3:251]
    @test all(out.BB .== 0)

    # End-to-end. The φφ amplitude is the strongest
    # physics gate here. Converged, CLASS 3.3.4 gives [ℓ(ℓ+1)]²C_ℓ^φφ/2π =
    # 1.353e-7 at ℓ = 50 for this cosmology.
    c = cosmology(m_ν=Float64[])
    r = recombination(c; hydrogen=:hyrec)
    res = lensed_cmb_spectra(c, r; lmax=250, dl_buffer=150)
    u = res.unlensed
    i50 = findfirst(==(50), u.ℓ)
    @test (50 * 51)^2 * u.φφ[i50] / (2π) ≈ 1.353e-7 rtol = 5e-3
    @test u.Tφ[i50] > 0                       # ISW × lensing correlation
    @test all(res.lensed.BB .>= 0)            # lensing B-modes are a power transfer
    i100 = findfirst(==(100), res.lensed.ℓ)
    ui = findfirst(==(100), u.ℓ)
    @test abs(res.lensed.TT[i100] / u.TT[ui] - 1) < 0.01   # low-ℓ smoothing is sub-%
end

@testset "lensing only moves the light" begin
    # so the variance of the sky stays what it was, as does that of E and B together
    L = 0:1500
    smooth(A, ℓ0) = [ℓ < 2 ? 0.0 : A / (ℓ * (ℓ + 1)) * (1 + 0.8cos(ℓ / 95)) * exp(-(ℓ / ℓ0)^4) for ℓ in L]
    T, E, X = smooth(6e3, 500), smooth(30.0, 500), smooth(50.0, 500)
    φφ = [ℓ < 2 ? 0.0 : 3e-7 / (ℓ * (ℓ + 1.0))^2 / (1 + (ℓ / 60.0)^1.5) for ℓ in L]
    s = lensed_from_cls(T, E, X, φφ; lmax_out=1500)
    total(C) = sum((2ℓ + 1) * C[ℓ+1] for ℓ in L)
    @test total(s.TT) ≈ total(T) rtol = 1e-6
    @test total(s.EE) + total(s.BB) ≈ total(E) rtol = 1e-6
    @test total(s.BB) > 1e-5 * total(E)                     # and the lenses did something
end

@testset "low multipoles and P(k) against CAMB" begin
    # CAMB 1.6.5, accuracy boosted, z_reio = 7.67. E modes below ℓ = 30 come from a
    # source that oscillates quickly in k; a coarse solve grid gets them badly wrong.
    c = cosmology(Yp=0.24568)
    r = recombination(c; reionization=Reionization(z_reio=7.67), hydrogen=:recfast, photoionization=:gas)
    s = cmb_spectra(c, r; lmax=600, ℓs=[5, 10, 20, 500])
    @test D_ℓ(s, :EE) ≈ [2.29799431e-2, 3.04050034e-3, 5.05865887e-3, 8.14566405] rtol = 3e-3
    @test D_ℓ(s, :TT) ≈ [876.777312, 818.009151, 906.064610, 2463.47560] rtol = 2e-3
    P = matter_power_spectrum(c, r; kmax=1.2, total=true)
    k = [0.010234114, 0.16446762, 1.0]
    @test power.(Ref(P), k) ./ [79309.2322, 4217.45768, 86.8692526] ≈ ones(3) rtol = 1.5e-3
    # between the nodes, where the last acoustic wiggles are
    for k in (0.353, 0.42, 0.444)
        @test Cosmic.transfer(P, k) ≈ Cosmic.δ_matter_total_comoving(solve_perturbations(c, r, k; lmax_γ=25, lmax_ν=50), 1.0) rtol = 3e-5
    end

    # The GPU projection, on the CPU backend of KernelAbstractions
    g = cmb_spectra(c, r; lmax=600, ℓs=[5, 10, 20, 500], backend=KernelAbstractions.CPU())
    @test g.TT ≈ s.TT rtol = 1e-11
    @test g.EE ≈ s.EE rtol = 1e-11
end

@testset "tensor spectra against CAMB" begin
    # CAMB 1.6.5, r = 0.01, n_t = −r/8, accuracy boosts 2; D_ℓ in μK²
    c = cosmology(Yp=0.24568)
    r = recombination(c; reionization=Reionization(z_reio=7.67), hydrogen=:recfast, photoionization=:gas)
    t = tensor_cmb_spectra(c, r; r=0.01, lmax=100, ℓs=[8, 80])
    D(C) = [ℓ * (ℓ + 1) / 2π * x for (ℓ, x) in zip(t.ℓ, C)]
    @test D(t.BB) ≈ [3.4783831e-5, 6.5068593e-4] rtol = 5e-3
    @test D(t.EE) ≈ [2.3157465e-5, 8.8068954e-4] rtol = 5e-3
    @test D(t.TT) ≈ [3.7109855, 1.7613856] rtol = 5e-3
    g = tensor_cmb_spectra(c, r; r=0.01, lmax=100, ℓs=[8, 80], backend=KernelAbstractions.CPU())
    for X in (:TT, :EE, :BB, :TE)
        @test getfield(g, X) ≈ getfield(t, X) rtol = 1e-11
    end
end

FULL_TESTS && @testset "tensor polarization in curved space" begin
    # CAMB 1.6.5, r = 0.1, n_t = 0, τ = 0.0561, raw C_ℓ in μK². Multipoles of the plane wave times a
    # fixed angular pattern, which are exact in flat space only, miss E and B at ℓ = 3 by 4 % and 2 % here.
    for (Ωk, TT, EE, BB) in ((0.1, [23.6554534, 2.09338241e-2], [4.7386049e-4, 7.4850202e-6], [8.415345e-4, 5.8733398e-6]),
        (-0.05, [19.7875243, 1.45907772e-2], [4.599366e-4, 8.9361538e-6], [7.8465744e-4, 6.354826e-6]))
        c = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, Ω_k=Ωk, N_eff=3.044, Yp=0.2454, A_s=2.1e-9, n_s=0.965,
            m_ν=[0.0, 0.0, 0.0])
        r = recombination(c; reionization=Reionization(z_reio=z_reio_from_τ(c, 0.0561)), hydrogen=:recfast, photoionization=:gas)
        t = tensor_cmb_spectra(c, r; r=0.1, n_t=0.0, lmax=100, ℓs=[3, 80])
        @test t.TT ≈ TT rtol = 2e-3
        @test all(isapprox.(t.EE, EE; rtol=3e-3))
        @test all(isapprox.(t.BB, BB; rtol=3e-3))
    end
end

@testset "radial functions of a strongly closed space" begin
    # Beyond its turning point Φ_ℓ falls faster near the equator than in flat space. Up to version 0.5 the
    # recurrence over all distances ran on there and returned numbers many orders of magnitude too large.
    for (K, q) in ((1.0, 801.0), (1.0, 60.0), (-1.0, 800.0))
        χs = [0.01, 0.3, 0.8, 1.2, 1.5, 1.57]
        ℓs = collect(2:7:792)
        got = zeros(length(ℓs), length(χs))
        Cosmic._sweep_radials!((i, ℓ, r, nodes, Φ, Φ₋) -> (for (m, j) in enumerate(nodes)
            got[i, j] = Φ[m]
        end), K, q, ℓs, χs)
        for (j, χ) in enumerate(χs)
            Φ = first(Cosmic._hyperspherical_bessels(K, q, 792, χ))[ℓs.+1]
            @test maximum(abs, got[:, j] .- Φ) < 1e-4 * maximum(abs, Φ)
        end
    end
end

FULL_TESTS && @testset "single tensor modes of a closed space" begin
    # The multipoles of a mode with β = q/√K end at ℓ = β-1, so its hierarchy is finite and exact. The
    # line-of-sight projection has to give the same E and B, for the lowest modes too.
    c = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, Ω_k=-0.2, m_ν=[0.0, 0.0, 0.0])
    r = recombination(c; reionization=Reionization(z_reio=7.5))
    bg = Cosmic.BackgroundCache(c, r)
    K, η0 = Cosmic.spatial_curvature_K(c), bg.η(0.0)
    for β in (3, 4, 6)
        q = β * sqrt(K)
        k = sqrt(q^2 - 3K)
        p = Cosmic.solve_tensor_perturbations(c, bg, k; lmax_γ=35, lmax_ν=30, reltol=1e-10, abstol=1e-14)
        L, u, ℓs = Cosmic._tensor_layout(p), p.sol(0.0), collect(2:β-1)
        S = Cosmic.tensor_source_function(bg, p; xs=range(log(1e-5), 0.0; length=12000))
        _, E, B = Cosmic._project_tensor_curved(S, ℓs, K, k, q, η0)
        @test all(isapprox.(B ./ E, u[L.iB.+ℓs] ./ u[L.iG.+ℓs]; rtol=1e-4))
    end
end

FULL_TESTS && @testset "spectra of a strongly closed space" begin
    # CAMB 1.6.5 at Ω_k = -0.2 with raised accuracy, raw C_ℓ in μK²
    c = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, Ω_k=-0.2, N_eff=3.044, Yp=0.2454, A_s=2.1e-9, n_s=0.965,
        m_ν=[0.0, 0.0, 0.0])
    r = recombination(c; reionization=Reionization(z_reio=z_reio_from_τ(c, 0.0561)), hydrogen=:recfast, photoionization=:gas)
    ℓs = [10, 100, 400, 600]
    s = cmb_spectra(c, r; lmax=600, ℓs)
    @test all(isapprox.(s.TT, [53.6956081, 2.54144266, 9.92353781e-2, 4.35864296e-2]; rtol=3e-3))
    @test all(isapprox.(s.EE, [1.81206894e-4, 6.96728887e-4, 3.91610620e-4, 2.02948876e-4]; rtol=8e-3))
    t = tensor_cmb_spectra(c, r; r=0.1, n_t=0.0, lmax=400, ℓs=[10, 100, 400])
    @test all(isapprox.(t.TT, [2.2636951, 9.23090158e-4, 2.26986332e-6]; rtol=6e-3))
    @test all(isapprox.(t.EE, [3.14612204e-5, 4.83858271e-6, 2.130765e-8]; rtol=6e-3))
    @test all(isapprox.(t.BB, [3.07475662e-5, 2.33060832e-6, 1.45738333e-8]; rtol=6e-3))
end

FULL_TESTS && @testset "lensing by the non-linear matter spectrum" begin
    # CAMB 1.6.5, mead2020, Σm_ν = 0.06 eV, raw C_ℓ^φφ and BB in μK²
    c = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, N_eff=3.044, Yp=0.2454, A_s=2.1e-9, n_s=0.965,
        m_ν=[0.06, 0.0, 0.0])
    r = recombination(c; reionization=Reionization(z_reio=z_reio_from_τ(c, 0.0561)), hydrogen=:recfast, photoionization=:gas)
    s = lensed_cmb_spectra(c, r; lmax=2000, nonlinear=:hmcode)
    φφ = Cosmic._dense_cls(s.unlensed.ℓ, s.unlensed.φφ, 2000)
    ℓs = [100, 1000, 2000]
    @test all(isapprox.(φφ[ℓs.+1], [6.220164855e-15, 4.1516575e-20, 8.34035e-22]; rtol=2e-3))
    @test all(isapprox.(s.lensed.BB[ℓs.-1], [1.979679076e-6, 6.04266975e-7, 8.3565232e-8]; rtol=2e-3))
    @test_throws ArgumentError cmb_spectra(c, r; lensing=true, nonlinear=:halofit, logT_AGN=7.8)
    @test all(L -> last(Cosmic._default_ℓs(L)) == L, (30, 500, 2508, 4508))
    @test_throws ArgumentError lensed_cmb_spectra(c, r; lmax=100, dl_buffer=100, ℓs=2:150)
end

@testset "vector modes against CAMB" begin
    # CAMB 1.6.5 with AccuracyBoost = 3, σ = 1 with power 1e-10; C_ℓ in μK². At ℓ < 100 its E and B are 0.5 % off
    # an independent solution of its own equations, which agrees with this code.
    c = cosmology(h=0.6766, Ω_b=0.02242 / 0.6766^2, Ω_c=0.11933 / 0.6766^2, m_ν=[0.0, 0.0, 0.0], N_eff=3.046,
        Yp=0.2454)
    r = recombination(c; reionization=Reionization(z_reio=7.829898), hydrogen=:recfast, photoionization=:gas)
    s = vector_cmb_spectra(c, r; lmax=502, ℓs=[10, 102, 502])
    @test s.TT ≈ [35.813, 0.39097, 0.010660] rtol = 5e-4
    @test s.EE[2:3] ≈ [1.0742e-4, 2.1711e-5] rtol = 5e-4
    @test s.BB[2:3] ≈ [4.0924e-4, 1.2506e-4] rtol = 5e-4
    @test s.TE[2:3] ≈ [1.4286e-3, 9.5302e-5] rtol = 6e-4
    few = (; lmax=30, ℓs=[10, 30], kmax=0.01)
    TT(h) = (cp = cosmology(; h, m_ν=[0.0, 0.0, 0.06], Yp=0.2454);
             vector_cmb_spectra(cp, recombination(cp); few...).TT)
    @test ForwardDiff.derivative(TT, 0.67) ≈ (TT(0.671) - TT(0.669)) / 0.002 rtol = 1e-4
    # the momentum constraint, not used in the evolution, with massive neutrinos and curvature
    for Ωk in (0.0, 0.1, -0.1)
        c = cosmology(; m_ν=[0.0, 0.0, 0.3], Yp=0.2454, Ω_k=Ωk)
        bg = BackgroundCache(c, recombination(c))
        K = Cosmic.spatial_curvature_K(c)
        H0 = Cosmic.Constants.H0_in_invMpc(c.h)
        for k in (Ωk < 0 ? sqrt(14K) : 5e-4, 0.05)
            p = solve_vector_perturbations(c, bg, k)
            for x in range(p.x_start, 0.0; length=20)
                u, a = p.sol(x), exp(x)
                _, flux = Cosmic._vector_stress_and_flux(u, p.L, p.G, p.mν, a, bg.Ω, H0, Cosmic._curvature_streaming(K, k, 2, 1))
                photons = 3H0^2 / a^2 * bg.Ω.γ * abs(u[p.L.iF+1])
                @test abs(flux - (k^2 - 2K) * u[Cosmic._vector_shear(p.L)] / 2) < 1e-5 * (photons + abs(flux))
            end
        end
    end
end

FULL_TESTS && @testset "vector modes in curved space" begin
    base = (; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, m_ν=[0.0, 0.0, 0.0], N_eff=3.046, Yp=0.2454)
    history(c) = recombination(c; reionization=Reionization(z_reio=7.8))
    # A closed mode β has the multipoles ℓ < β only, so its hierarchy is finite and exact: T, E and B today have to
    # be those of the line-of-sight integral
    c = cosmology(; base..., Ω_k=-0.2)
    bg = BackgroundCache(c, history(c))
    K, η0 = Cosmic.spatial_curvature_K(c), bg.η(0.0)
    for β in (3, 4, 6, 9)
        q = β * sqrt(K)
        k = sqrt(q^2 - 2K)
        p = solve_vector_perturbations(c, bg, k; lmax_γ=35, lmax_ν=30, reltol=1e-10, abstol=1e-14)
        L, u, ℓs = p.L, p.sol(0.0), collect(2:β-1)
        t = Cosmic._vector_times(bg, range(log(1e-5), 0.0; length=12000))
        T, E, B = Cosmic._project_vector_curved(Cosmic._vector_sources(p, t)..., t.η, K, k, q, ℓs, η0)
        spin = [sqrt((ℓ - 1) * (ℓ + 2) / 2) for ℓ in ℓs]
        @test u[L.iF.+ℓs] ≈ [sqrt(ℓ * (ℓ + 1) / 2) for ℓ in ℓs] .* T rtol = 2e-4
        @test u[L.iG.+ℓs] ≈ -spin .* E rtol = 2e-4
        @test u[L.iB.+ℓs] ≈ spin .* B rtol = 2e-4
    end
    # the flat limit, first order in K from both sides
    ℓs = [2, 10, 60, 200]
    at(Ωk) = (c = cosmology(; base..., Ω_k=Ωk); vector_cmb_spectra(c, history(c); lmax=200, ℓs))
    o, f, cl = at(2e-4), at(0.0), at(-2e-4)
    for X in (:TT, :EE, :BB, :TE)
        @test (getfield(o, X) .+ getfield(cl, X)) ./ 2 ≈ getfield(f, X) rtol = 2e-3
    end
end

@testset "Planck likelihood reader" begin
    # the data are not shipped; run this where they are unpacked
    dir = get(ENV, "COSMIC_PLANCK_DIR", "")
    if isdir(dir)
        c = cosmology(h=0.6732, Ω_b=0.022383 / 0.6732^2, Ω_c=0.12011 / 0.6732^2,
            A_s=2.1005e-9, n_s=0.96605)
        r = recombination(c; reionization=Reionization(z_reio=7.67), hydrogen=:recfast, photoionization=:gas)
        s = lensed_cmb_spectra(c, r; lmax=2508).lensed
        # the spectra of CAMB 1.6.5, accuracy boosts 3, give 587.72; 1e-4 in all spectra moves this by 0.2
        @test planck_lite_χ²(load_planck_lite(joinpath(dir, "pl")), s) ≈ 587.72 atol = 0.6
        low = planck_lowℓ_χ²(load_planck_lowℓ(joinpath(dir, "lowT"), joinpath(dir, "lowE")), s)
        @test low.TT ≈ 23.25 atol = 0.1
        @test low.EE ≈ 396.04 atol = 0.1
    end
end

FULL_TESTS && @testset "tensor spectra" begin
    # The flat projector (Bessel table) and the curved projector
    # (hyperspherical recurrences) are independent code paths that must
    # agree in the K -> 0 limit. This catches regressions in either
    # without an external reference.
    K = 1e-12
    for ℓ in (2, 10), (ν, d) in ((2000, 8000.0), (10000, 13000.0))
        # Closed eigenmodes require integer β = q/√K, so fix the eigenmode
        # and derive (q, k); the open case reuses the same q.
        # Closed and open space miss the flat radial functions by equal and opposite
        # amounts at first order in K, so their mean must agree with flat to order K².
        curved = map((+1, -1)) do sgn
            q = ν * sqrt(K)
            k = sqrt(q^2 - 3 * sgn * K)
            only.(Cosmic._curved_tensor_radials(sgn * K, k, q, [ℓ], d))
        end
        k = ν * sqrt(K)
        B = Cosmic.TensorBesselTable([ℓ], 1.05 * k * d)
        # a source of unit weight at the distance d
        S = Cosmic.TensorSourceFunction(k, [0.0, 2.0], [1.0, 0.0], [1.0, 0.0])
        flat = only.(Cosmic._project_tensor(S, B, d))
        for (closed, open, f) in zip(curved..., flat)
            @test (closed + open) / 2 ≈ f atol = 1e-6 * maximum(abs, flat)
        end
    end

    # Tensors live at k² = q² - 3K. On S³ the modes are ν = 3, 4, …, and at large ν every
    # p-th one stands for p of them, so the weights must still add up to the whole range.
    Kc = 5e-10
    ks, qs, w = Cosmic._mode_grid(-Kc, 3, 14000.0, nothing, 0.03)
    @test all(@. abs(ks^2 - (qs^2 + 3Kc)) < 1e-18)
    @test sum(w) ≈ ks[end] - ks[1] rtol = 1e-6
    ks, qs, w = Cosmic._mode_grid(Kc, 3, 14000.0, nothing, 0.03)
    @test qs[1] ≈ 3 * sqrt(Kc) && issorted(qs) && allunique(qs)
    @test all(@. abs(ks^2 - (qs^2 - 3Kc)) < 1e-18)
    @test length(qs) < 0.03 / sqrt(Kc) - 100
    @test sum(w .* ks ./ qs) ≈ qs[end] - qs[1] rtol = 5e-3

    # Spectrum smoke test: 5.095 at ℓ = 2 with kmax = 0.056, where CLASS gives 5.099.
    c = cosmology(m_ν=Float64[])
    r = recombination(c; reionization=no_reionization)
    t = tensor_cmb_spectra(c, r; r=0.01, n_t=-0.01 / 8, lmax=20, ℓs=[2, 20],
        kmax=0.056, lmax_γ=16, lmax_ν=20)
    DT = D_ℓ(t, :TT)
    @test DT[1] ≈ 5.095 rtol = 0.05
    @test all(D_ℓ(t, :EE) .> 0) && all(D_ℓ(t, :BB) .> 0)
    @test all(D_ℓ(t, :TE) .< 0)
end
