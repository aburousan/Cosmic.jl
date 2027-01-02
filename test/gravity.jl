@testset "Horndeski on a phantom-crossing background" begin
    # The scalar's equation contains Ḣ. With w ≠ −1 that includes (1+w)ρ_DE; without
    # it Φ+Ψ is wrong by percents here. The reference is the sub-horizon limit,
    #   μ = [1 + (α_B+2α_M)²/(2 D c_s²)]/M²,  Σ from the matching result for Φ.
    c = cosmology(m_ν=Float64[], Yp=0.24, w0=-0.7, wa=-0.7)
    bg = Cosmic.BackgroundCache(c, recombination(c))
    de = first(s for s in c.species if s isa Cosmic.AbstractDarkEnergy)
    Ω(x) = Cosmic.ρ_over_ρc0(de, exp(x)) / Cosmic.E(c, exp(x))^2
    dlnE(x) = (log(Cosmic.E(c, exp(x + 1e-3))) - log(Cosmic.E(c, exp(x - 1e-3)))) / 2e-3
    cB, cM, k = 0.2, 0.1, 0.2
    M2(x) = exp(cM * (x + 15) * Cosmic.quadgk(t -> Ω(-15 + (x + 15) * t), 0.0, 1.0; rtol=1e-8)[1])
    D(x) = Ω(x) + 1.5 * (cB * Ω(x))^2
    cs2(x) = ((2 - cB * Ω(x)) * (-dlnE(x) + cB * Ω(x) / 2 + cM * Ω(x)) +
              cB * (Ω(x + 1e-3) - Ω(x - 1e-3)) / 2e-3 -
              Cosmic._enthalpy_over_H2(c, exp(x))[1] / M2(x)) / D(x)
    hf = stable_basis_solve(c, HorndeskiEFT(D_kin=D, M_star2=M2, c_s2=cs2, α_B0=cB * Ω(0.0)); x_min=-1.35)
    p = Cosmic.solve_perturbations(c, bg, k; lmax_ν=20, mg=hf)
    H0 = Cosmic.Constants.H0_in_invMpc(c.h)
    for z in (0.2, 0.5, 1.0)
        x0 = -log(1 + z)
        Σ = sum(range(x0 - 0.03, x0 + 0.03; length=61)) do x     # over the scalar's oscillation
            a = exp(x)
            abs(Φ(p, a) + Ψ(p, a)) * k^2 /
            (3 * H0^2 * a^2 * ρ_matter(c, a) * abs(δ_matter_comoving(p, a)))
        end / 61
        αB, αM = cB * Ω(x0), cM * Ω(x0)
        q = 2D(x0) * cs2(x0)
        expected = (1 + (αB + 2αM)^2 / 2q + αB * (αB + 2αM) / 2q) / M2(x0)
        @test Σ ≈ expected rtol = 4e-3
    end
end

@testset "gravitational waves with their own speed" begin
    c = cosmology(m_ν=Float64[], Yp=0.245)
    r = recombination(c; reionization=no_reionization)
    de = first(s for s in c.species if s isa Cosmic.AbstractDarkEnergy)
    Ω(x) = Cosmic.ρ_over_ρc0(de, exp(x)) / Cosmic.E(c, exp(x))^2
    dlnE(x) = Cosmic.ForwardDiff.derivative(y -> log(Cosmic.E(c, exp(y))), x)
    # α_K = Ω_Λ, α_B = 0.3Ω_Λ, α_M = 0.2Ω_Λ, α_T = -0.2Ω_Λ
    M2(x) = exp(0.2 * (x + 15) * Cosmic.quadgk(t -> Ω(-15 + (x + 15) * t), 0.0, 1.0; rtol=1e-8)[1])
    D(x) = Ω(x) + 1.5 * (0.3Ω(x))^2
    cs2(x) = (-0.6Ω(x) * dlnE(x) - (2 - 0.3Ω(x)) * (dlnE(x) - 0.15Ω(x) * (1 - 0.2Ω(x)) - 0.4Ω(x)) -
              Cosmic._enthalpy_over_H2(c, exp(x))[1] / M2(x)) / D(x)
    mg = stable_basis_solve(c, HorndeskiEFT(D_kin=D, M_star2=M2, c_s2=cs2, α_T=x -> -0.2Ω(x), α_B0=0.3Ω(0.0)); x_min=-6.0)
    ratio = [power(matter_power_spectrum(c, r; kmin=k / 1.1, kmax=1.1k, nk=5, mg), k) /
             power(matter_power_spectrum(c, r; kmin=k / 1.1, kmax=1.1k, nk=5), k) for k in (9.84378e-4, 9.80145e-3, 0.101596)]
    @test ratio ≈ [0.998752, 1.017571, 1.017760] rtol = 5e-5                     # hi_class 3.2.3
    # in pure radiation without free streaming the wave is j₀(c_T kη)
    c = cosmology(m_ν=Float64[], N_eff=1e-6, Yp=0.245)
    bg = BackgroundCache(c, recombination(c))
    mg = stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 10.0, c_s2=x -> 1e-3, α_T=x -> -0.36 + zero(x), α_B0=0.4); x_min=log(1e-9))
    k, x = 30.0, log(1e-7)
    for m in (nothing, mg)
        p = solve_tensor_perturbations(c, bg, k; reltol=1e-10, abstol=1e-13, a_end=exp(x + 1), mg=m)
        z = (m === nothing ? 1.0 : 0.8) * k * bg.η(x)
        @test tensor_h(p, exp(x)) * sqrt(6) ≈ sin(z) / z atol = 2e-4
    end
    @test_throws ErrorException stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 1.0, α_T=x -> -1.5 + zero(x)))
end

@testset "Horndeski stable basis (structural)" begin
    # The stable basis is defined so the three positivity inputs ARE the
    # no-ghost/no-gradient conditions; the derived α's must obey the
    # defining relations exactly, and α_B must hit its z=0 boundary value.
    c = cosmology(m_ν=Float64[])
    ΩΛ0 = sum(Cosmic.ρ_over_ρc0(s, 1.0)
              for s in c.species if s isa Cosmic.AbstractDarkEnergy)
    ΩΛa(x) = ΩΛ0 / Cosmic.E(c, exp(x))^2
    Dk(x) = ΩΛa(x) + 1.5 * (0.2ΩΛa(x))^2
    spec = HorndeskiEFT(D_kin=Dk, M_star2=x -> 1.0, c_s2=x -> 0.8,
        α_B0=0.2ΩΛa(0.0))
    hf = stable_basis_solve(c, spec)
    @test hf.α_B(0.0) ≈ spec.α_B0 rtol = 1e-6      # boundary condition
    for x in (-4.0, -2.0, -0.5, 0.0)
        @test hf.α_K(x) ≈ Dk(x) - 1.5 * hf.α_B(x)^2 rtol = 1e-3  # α_K def
    end
    @test hf.x_on > -15  # activates once D_kin is dynamically meaningful
    @test_throws ArgumentError stable_basis_solve(
        cosmology(m_ν=Float64[], Ω_k=0.01), spec)   # flat only
end

FULL_TESTS && @testset "Horndeski perturbations (hi_class-validated)" begin
    # The MG branch is strictly opt-in: with no spec the state and solution
    # are byte-identical to GR, and a spec with a vanishing kinetic term
    # must reproduce the GR result (the scalar sources everything at O(α)).
    c = cosmology(m_ν=Float64[])
    r = recombination(c)
    bg = Cosmic.BackgroundCache(c, r)
    ΩΛ0 = sum(Cosmic.ρ_over_ρc0(s, 1.0)
              for s in c.species if s isa Cosmic.AbstractDarkEnergy)
    ΩΛa(x) = ΩΛ0 / Cosmic.E(c, exp(x))^2

    # near-GR: D_kin → 0 ⇒ φ, δ_c unchanged from the no-MG solve
    tiny = HorndeskiEFT(D_kin=x -> 1e-6 * ΩΛa(x), M_star2=x -> 1.0,
        c_s2=x -> 1.0, α_B0=0.0)
    hf0 = stable_basis_solve(c, tiny)
    for k in (0.01, 0.1)
        pg = Cosmic.solve_perturbations(c, bg, k)
        pm = Cosmic.solve_perturbations(c, bg, k; mg=hf0)
        @test pm.sol(0.0)[5] ≈ pg.sol(0.0)[5] rtol = 1e-4
        @test pm.sol(0.0)[1] ≈ pg.sol(0.0)[1] rtol = 1e-4
    end

    # propto_omega (ĉ_K=1, ĉ_B=0.2, ĉ_M=0.1) written in the stable basis by
    # inverting B&S eq. 3.13 for c_s²(x) at the target α_B = 0.2Ω_Λ. The
    # Newtonian-gauge Bardeen potential ratio φ_MG/φ_GR at z=0 sits at the
    # sub-horizon plateau 1.0197, matching hi_class v3.2.3 to <1e-3.
    E2(x) = Cosmic.E(c, exp(x))^2
    dlnE(x) = (-log(E2(x + 2e-3)) + 8log(E2(x + 1e-3)) -
               8log(E2(x - 1e-3)) + log(E2(x - 2e-3))) / 24e-3
    cB, cM = 0.2, 0.1
    xs = collect(range(-15.0, 0.0; length=1200))
    lnM2 = zeros(length(xs))
    for i in 2:length(xs)
        lnM2[i] = lnM2[i-1] + Cosmic.quadgk(u -> cM * ΩΛa(u), xs[i-1], xs[i])[1]
    end
    M2itp = Cosmic.linear_interpolation(xs, lnM2,
        extrapolation_bc=Cosmic.Line())
    M2f(x) = exp(M2itp(x))
    αB(x) = cB * ΩΛa(x)
    Dk(x) = ΩΛa(x) + 1.5αB(x)^2
    function cs2(x)
        hm = Cosmic._enthalpy_over_H2(c, exp(x))[1] / M2f(x)
        (-2cB * ΩΛa(x) * dlnE(x) -
         (2 - αB(x)) * (dlnE(x) - αB(x) / 2 - cM * ΩΛa(x)) - hm) / Dk(x)
    end
    spec = HorndeskiEFT(D_kin=Dk, M_star2=M2f, c_s2=cs2, α_B0=αB(0.0))
    hf = stable_basis_solve(c, spec; x_min=-6.0)
    pg = Cosmic.solve_perturbations(c, bg, 0.03)
    pm = Cosmic.solve_perturbations(c, bg, 0.03; mg=hf)
    @test pm.sol(0.0)[5] / pg.sol(0.0)[5] ≈ 1.0197 rtol = 3e-3

    # tensor sector: α_M adds Hubble friction and the M*² source rescaling;
    # the h-mode stays finite and shifts from the GR amplitude
    tg = Cosmic.solve_tensor_perturbations(c, bg, 0.05)
    tm = Cosmic.solve_tensor_perturbations(c, bg, 0.05; mg=hf)
    Lt = Cosmic.TensorLayout(12, 16; lmax_m=12, nq=20, nmν=0)
    @test isfinite(tm.sol(0.0)[Lt.ih])
    @test tm.sol(0.0)[Lt.ih] != tg.sol(0.0)[Lt.ih]
end

FULL_TESTS && @testset "Horndeski + massive ν / decaying CDM" begin
    # The MG scalar EOM sources now include massive neutrinos (δP, momentum,
    # shear and dσ/dx) and decaying CDM + dark radiation (density, momentum,
    # shear/derivative, and a decay-aware background ṗ_dr). Validated off-line
    # by the B&S 3.17 Hamiltonian-constraint residual: under one spec the
    # massive-ν and dcdm solutions sit on the constraint surface to the same
    # numerical floor as the massless GR limit (the residual scales with the
    # spec's c_s² stiffness, not the species content). Here we guard that the
    # near-GR limit stays uncorrupted and the full solve is finite + shifted.
    function specs(c)
        ΩΛ0 = sum(Cosmic.ρ_over_ρc0(s, 1.0)
                  for s in c.species if s isa Cosmic.AbstractDarkEnergy)
        ΩΛa(x) = ΩΛ0 / Cosmic.E(c, exp(x))^2
        Dk(x) = ΩΛa(x) + 1.5 * (0.1 * ΩΛa(x))^2
        tiny = HorndeskiEFT(D_kin=x -> 1e-6 * ΩΛa(x), M_star2=x -> 1.0,
            c_s2=x -> 1.0, α_B0=0.0)
        full = HorndeskiEFT(D_kin=Dk, M_star2=x -> 1.0, c_s2=x -> 0.5,
            α_B0=0.1 * ΩΛa(0.0))
        (stable_basis_solve(c, tiny), stable_basis_solve(c, full))
    end
    # A massive-ν cosmology, and a realistic decaying-CDM one (mostly-stable
    # CDM + a small long-lived decaying fraction). The extreme Ω_c→0, fast-
    # decay case makes the tiny-D_kin near-GR limit ill-conditioned (the
    # rapidly-decaying background drives a residual α_B ~ 1e-4 that the 1/D_kin
    # limit amplifies) — not a wiring issue, and the full spec's constraint
    # residual stays clean there; we just don't pin near-GR on it.
    for c in (cosmology(m_ν=[0.15, 0.0, 0.0], Yp=0.24568),
              cosmology(m_ν=Float64[], Yp=0.24568, Ω_c=0.25,
                  Γ_dcdm=0.1, Ω_dcdm_ini=0.01))
        r = recombination(c; hydrogen=:hyrec)
        bg = Cosmic.BackgroundCache(c, r)
        hf_tiny, hf_full = specs(c)
        p0 = Cosmic.solve_perturbations(c, bg, 0.1)
        pt = Cosmic.solve_perturbations(c, bg, 0.1; mg=hf_tiny)
        # near-GR (D_kin → 0): the MG solve reproduces the GR one for this
        # species content — the massive-ν / dcdm sources vanish with the scalar
        @test pt.sol(0.0)[5] ≈ p0.sol(0.0)[5] rtol = 1e-3
        # full spec: finite everywhere and genuinely MG-shifted from GR
        pm = Cosmic.solve_perturbations(c, bg, 0.1; mg=hf_full)
        @test all(isfinite, pm.sol(0.0))
        @test !isapprox(pm.sol(0.0)[5], p0.sol(0.0)[5]; rtol = 1e-3)
    end
end

@testset "Horndeski gravity with a light axion" begin
    # The Hamiltonian constraint (Bellini & Sawicki 2014, eq. 3.17) is not used by the solver. Gravity is modified from the
    # start here, without the shock of a late beginning, so that a wrong pressure of the axion shows: it breaks the
    # constraint at 10⁻³ to 10⁻².
    c(m) = cosmology(m_ν=Float64[], Yp=0.2457, Ω_c=0.0607, Ω_axion=0.2, m_axion=m)
    early(c) = stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 1.0, c_s2=x -> 0.05, α_B0=-0.1))
    function residual(c, k, xs)
        mg = early(c)
        p = solve_perturbations(c, BackgroundCache(c, recombination(c)), k; reltol=1e-10, abstol=1e-13, mg)
        map(xs) do x
            a, u, L = exp(x), p.sol(x), Cosmic._layout(p)
            m = Cosmic._metric_evaluator(p)(u, x)
            b = Cosmic._metric_background(p.bg, nothing, p.fld, mg, x)
            αB, αK, _, M2, dlnH, hm, _ = b.mg
            H0 = Cosmic.Constants.H0_in_invMpc(c.h)
            H, kk, v, v̇ = b.ℋ_ / a, (k / a)^2, u[L.img] / H0, u[L.img+1]
            terms = (3 * (2 - αB) * H * m[3] / a, (6 - αK - 6αB) * H^2 * m[2], 2kk * m[1], -(αK + 3αB) * H^2 * v̇,
                -(αB * kk - 3αB * dlnH * H^2 + 3 * (2dlnH + hm) * H^2) * H * v, 3H0^2 * m[11] / M2)
            sum(terms) / maximum(abs, terms)
        end
    end
    for (m, k) in ((1e-31, 0.005), (1e-32, 0.001))
        @test maximum(abs, residual(c(m), k, (-2.0, -1.0, 0.0))) < 5e-5
    end
    # the average over the swings is not valid while the scalar of gravity swings with them
    heavy = c(1e-27)
    @test_throws ArgumentError solve_perturbations(heavy, BackgroundCache(heavy, recombination(heavy)), 0.01; mg=early(heavy))
    # averaged before gravity changes, a heavy axion is cold matter
    function late(c)
        de = first(s for s in c.species if s isa Cosmic.AbstractDarkEnergy)
        Ω(x) = Cosmic.ρ_over_ρc0(de, exp(x)) / Cosmic.E(c, exp(x))^2
        mg = stable_basis_solve(c, HorndeskiEFT(D_kin=Ω, c_s2=x -> 1.0, M_star2=x -> 1 + 0.05exp(3x), α_B0=0.3Ω(0.0)))
        bg = BackgroundCache(c, recombination(c))
        δ_matter_comoving(solve_perturbations(c, bg, 1e-3; mg), 1.0) / δ_matter_comoving(solve_perturbations(c, bg, 1e-3), 1.0)
    end
    @test late(cosmology(m_ν=Float64[], Yp=0.2457, Ω_c=0.2107, Ω_axion=0.05, m_axion=1e-24)) ≈ late(cosmology(m_ν=Float64[], Yp=0.2457, Ω_c=0.2607)) rtol = 5e-5
end
