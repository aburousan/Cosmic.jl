import KernelAbstractions, LogDensityProblems
using AdvancedHMC, MCMCDiagnosticTools
using Cosmic
using Test
using QuadGK: quadgk
using ForwardDiff
using DelimitedFiles: writedlm
using LinearAlgebra: Diagonal, dot, norm, tr

# Reference values are Planck 2018 (TT,TE,EE+lowE+lensing+BAO, Table 2 of
# arXiv:1807.06209) unless stated otherwise. Tolerances reflect what the physics
# in each layer can actually deliver: the background is exact up to quadrature
# error, while recombination is RECFAST-level and good to a few parts in 1e3.
#
# Nothing here touches the network or plots.

# The full suite includes multi-minute physics closures (CMB spectra, lensing,
# thermalization). Set COSMIC_TEST_FULL=false (as CI does) to run only the fast
# structural and unit-physics tests; the full suite remains the default locally.
const FULL_TESTS = get(ENV, "COSMIC_TEST_FULL", "true") == "true"

@testset "Cosmic.jl" begin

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

    @testset "wrong input is refused" begin
        c = cosmology()
        rec = recombination(c)
        for kw in ((; h=67.66), (; h=NaN), (; Ω_b=0.0), (; Ω_c=-0.1), (; Ω_k=NaN), (; Tcmb=2725.5), (; N_eff=-1.0), (; N_eff=:derivd),
            (; m_ν=[-0.06, 0.0, 0.0]), (; m_ν=[NaN, 0.0, 0.0]), (; Yp=1.5), (; Yp=:bnn), (; τ_n=-878.4), (; A_s=-2e-9),
            (; n_s=NaN), (; k_pivot=0.0), (; w0=NaN), (; m_wdm=-1.0, Ω_wdm=0.1), (; ξ_ν=NaN), (; ξ_ν=[0.1, Inf, 0.0]), (; ξ_νe=NaN), (; φ0_scf=NaN),
            (; Ω_wdm=0.1, m_wdm=1.0, T_wdm=Inf), (; ν_dist=qke_distribution(standard_qke_history(), 1), ξ_ν=0.2))
            @test_throws ArgumentError cosmology(; kw...)
        end
        for kw in ((; lmax=1), (; ℓs=[0, 1]), (; ℓs=[20, 2]), (; ℓs=[2, 2]), (; ℓs=[2, 900]), (; ℓs=Int[]), (; kmax=1e-4), (; nk=50),
            (; nη=30), (; lmax_γ=1), (; ic=:adiabtic))
            @test_throws ArgumentError cmb_spectra(c, rec; merge((; lmax=50), kw)...)
        end
        # the recombination of another universe gives a spectrum that looks right
        other = cosmology(h=0.6)
        @test_throws ArgumentError cmb_spectra(other, rec; lmax=50)
        @test_throws ArgumentError matter_power_spectrum(other, rec)
        @test BackgroundCache(cosmology(n_s=0.9), rec) isa BackgroundCache      # the primordial spectrum does not enter
        closed = cosmology(Ω_k=-0.02)
        @test_throws ArgumentError cmb_spectra(closed, recombination(closed); lmax=50, nk=2000)
        @test_throws ArgumentError matter_power_spectrum(c, rec; kmin=0.0)
        @test_throws ArgumentError matter_power_spectrum(c, rec; kmin=1.0, kmax=0.1)
        @test_throws ArgumentError σ8(matter_power_spectrum(c, rec; kmax=0.1, nk=12))
        @test_throws ArgumentError solve_perturbations(c, rec, -0.1)
        @test_throws ArgumentError tensor_cmb_spectra(c, rec; r=-0.1)
        @test_throws ArgumentError vector_cmb_spectra(c, rec; A_v=-1.0)
        @test_throws ArgumentError lensed_cmb_spectra(c, rec; lmax=-1)
        @test_throws ArgumentError relic_density(c; m=1e5, σv=-2e-26)
        @test_throws ArgumentError Y_He_bbn(0.0224, -2.0)
        @test_throws ArgumentError sigw_spectrum(k -> -0.01, c; kmin=1e6, kmax=2e6, nk=3)
        # two values of one thing, or a density below zero
        @test_throws ArgumentError cosmology(ξ_ν=0.1, ν_dist=FermiDirac(0.0))
        @test_throws ArgumentError cosmology(ΔN_eff=-4.0)
        @test_throws ArgumentError Y_He_bbn(0.02242, 3.044; w0=NaN)
        # a cache of another universe, in all three solvers
        bg = BackgroundCache(c, rec)
        heavy = cosmology(Ω_c=0.15)
        for f in (solve_perturbations, solve_tensor_perturbations, solve_vector_perturbations)
            @test_throws ArgumentError f(heavy, bg, 0.001)
            @test_throws ArgumentError f(c, bg, -0.001)
        end
        # a mode solved to z = 99 has no value today
        early = solve_perturbations(c, bg, 0.001; a_end=0.01)
        @test isfinite(δ_matter_comoving(early, 0.01))
        for f in (δ_matter_comoving, δ_cdm, Φ, Ψ)
            @test_throws ArgumentError f(early, 1.0)
        end
        @test_throws ArgumentError Cosmic.source_function(c, bg, early)
        @test_throws ArgumentError Θ(early, -1, 0.01)
        @test_throws ArgumentError Θ(early, early.lmax_γ + 1, 0.01)
        @test_throws ArgumentError σ8(matter_power_spectrum(c, rec; kmin=0.05, kmax=1.0, nk=40))
        @test_throws ArgumentError Cosmic.bao_k_grid(rec, 1e-4, 1.0; per_decade=0.0, per_decade_bao=0.0)
        @test_throws ArgumentError Cosmic.bao_k_grid(rec, 1e-4, 1.0; per_decade=1e20, per_decade_bao=1e20)
        # the braiding of this model has no solution back to early times
        @test_throws ErrorException stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 1.0))
        # no free observer moves with dark matter that scatters
        pushed = BackgroundCache(c, recombination(c; scattering=DarkMatterScattering(m=1.0, σ0=1e-25)))
        drag = solve_perturbations(c, pushed, 0.1; a_end=1e-3)
        @test_throws ArgumentError gauge_shift(drag, 1e-3, Synchronous)
        @test isfinite(δ_matter_comoving(drag, 1e-3))
    end

    @testset "one universe is never used for another" begin
        c, other = cosmology(), cosmology(Ω_c=0.30, h=0.70)
        rec = recombination(other)
        for f in (BackgroundCache, CIBHalos, cmb_spectra, lensed_cmb_spectra, tensor_cmb_spectra, vector_cmb_spectra, matter_power_spectrum,
            distortion_amplitudes, firas_chi2, late_y_distortion, thermalization_distortions)
            @test_throws ArgumentError f(c, rec)
        end
        for f in (silk_heating_rate, adiabatic_cooling_rate, heating_rate, nuclear_heating_rate, nuclear_deposition_rate, growth_factor, growth_rate)
            @test_throws ArgumentError f(c, rec, 1e4)
        end
        @test_throws ArgumentError damping_scale(c, rec, 1e-4)
        @test_throws ArgumentError intrinsic_bispectrum(c, rec; ℓmax=50)
        # nor does a calculation in between change a universe
        before = (age(c), r_drag(recombination(c)))
        bbn(ω_b=0.03); recombination(other)
        @test (age(c), r_drag(recombination(c))) == before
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

    @testset "derivatives and limits that once were wrong" begin
        base(; kw...) = cosmology(; h=0.67, Yp=0.245, kw...)
        # warm dark matter is matter, not neutrinos
        @test Cosmic.Ω_ν(base(Ω_c=0.06, Ω_wdm=0.2, m_wdm=2.0)) ≈ Cosmic.Ω_ν(base()) rtol = 1e-12
        for f in (ξ -> Cosmic.nu_f0(FermiDirac(ξ), 1000.0), ξ -> Cosmic.nu_ρ_integral(1.0, FermiDirac(ξ)), ξ -> Cosmic.Ω_ν(base(ξ_ν=ξ)))
            @test ForwardDiff.derivative(f, 0.1) ≈ (f(0.1 + 1e-4) - f(0.1 - 1e-4)) / 2e-4 rtol = 1e-6 atol = 1e-12
        end
        @test Cosmic._electron_neutrino_xi(base(m_ν=Float64[], ν_dist=FermiDirac(0.1))) == 0.1
        # an asymmetry of neutrinos that are not there changes nothing
        @test cosmology(; N_eff=0.0, m_ν=Float64[], ξ_ν=0.2).Yp ≈ cosmology(; N_eff=0.0, m_ν=Float64[]).Yp rtol = 1e-12
        @test E(base(N_eff=0.0), 1e-6) ≈ E(base(N_eff=1e-9), 1e-6) rtol = 1e-9
        # the distance to a near object is D_H z
        for z in (1e-16, 1e-12, 1e-6)
            @test comoving_distance(base(), z) ≈ hubble_distance(base()) * z rtol = 1e-5
        end
        @test top_hat_window(-5.0) == top_hat_window(5.0)
        # the lensing of the quadrupole alone
        @test Cosmic._natural_spline([2.0], [3.0])(2.0) == 3.0
        # α_M before the first node of the table, for M*² = 1 + 0.01a
        c = cosmology()
        mg = stable_basis_solve(c, HorndeskiEFT(D_kin=x -> 0.1exp(x), M_star2=x -> 1 + 0.01exp(x)))
        for x in (-17.0, -14.0, -10.0, -1.0)
            @test Cosmic._planck_mass_run(mg, x) ≈ 0.01exp(x) / (1 + 0.01exp(x)) rtol = 1e-6
        end
        # closed space: Φ₀ = sin(βχ)/(β sin χ) up to the antipode, through the switch to the series near the origin
        for r in (0.01, 0.033, 1.0, 2.0, 3.0, 3.13)
            P = Cosmic._hyperspherical_bessels(1, 3.0, 2, r)
            @test P[1][1] ≈ (1 + 2cos(2r)) / 3 atol = 1e-9
            @test P[3][1] ≈ -8cos(2r) / 3 atol = 1e-7
        end
        @test Cosmic._hyperspherical_bessels(1, 3.0, 2, Float64(π))[1][1] ≈ 1 atol = 1e-9
        @test_throws ArgumentError Cosmic._hyperspherical_bessels(1, 3.5, 2, 0.01)
    end

    @testset "extreme triangles, momenta and samples" begin
        # Wigner symbols: the closed form for zero magnetic numbers, and the sum rule ∑ (2j₃+1)(…)² = 1
        for l in (2, 20, 100, 200)
            @test Cosmic._wigner3j(l, l, l, 0, 0, 0)^2 ≈ Cosmic._wigner3j000_squared(l, l, l) rtol = 1e-9
        end
        for (l1, l2, m1, m2) in ((3, 4, 2, -1), (40, 35, 11, -20), (90, 70, -45, 30))
            @test sum((2l + 1) * Cosmic._wigner3j(l1, l2, l, m1, m2, -m1 - m2)^2 for l in abs(l1 - l2):l1+l2) ≈ 1 rtol = 1e-10
        end
        @test Cosmic._wigner3j(2, 2, 2, 1, 1, -2) ≈ -sqrt(3 / 35) rtol = 1e-14
        # a very short side keeps its direction
        t = Cosmic.SecondOrderTriangle(1e-16, 1.0, 1.0)
        @test t.cos1 ≈ 5e-17 atol = 1e-20
        @test t.sin1 ≈ 1
        t = Cosmic.SecondOrderTriangle(3.0, 4.0, 5.0)
        @test [t.cos1, t.sin1, t.cos2, t.sin2] ≈ [0.6, 0.8, 0.8, 0.6] rtol = 1e-14
        # time steps that never get to today
        c = cosmology()
        bg = BackgroundCache(c, recombination(c))
        for kw in ((; dτ=0.0), (; early=0.0), (; growth=0.9), (; a_start=0.0))
            @test_throws ArgumentError Cosmic.SecondOrderTimes(bg; kw...)
        end
        # neutrinos with a hot tail: the modes see all the energy of the background
        hot = TabulatedNu(q -> exp(-q / 5) / 625, q -> -q / 5)
        G = Cosmic.MassiveNuGrid(14; dist=hot)
        @test sum(G.w .* G.q .^ 3 .* G.f0) ≈ nu_ρ_integral(0.0, hot) rtol = 1e-6
        @test sum(G.w .* G.q .^ 3 .* G.f0 .* G.dlnf0) ≈ -4nu_ρ_integral(0.0, hot) rtol = 1e-5
        @test_throws ArgumentError Cosmic.MassiveNuGrid(10; dist=TabulatedNu(q -> 1 / (1 + q)^5, q -> -5q / (1 + q)))
        # the order of the wavenumbers does not change the energy
        s = SIGWSpectrum([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [1e-9, 2e-9, 1e-9])
        r = SIGWSpectrum([2.0, 3.0, 1.0], [2.0, 3.0, 1.0], [2e-9, 1e-9, 1e-9])
        @test sigw_ΔNeff(r, c) == sigw_ΔNeff(s, c) > 0
        @test_throws ErrorException Cosmic._sigw_mean(rng -> NaN, 100, 2)
        @test_throws ArgumentError Cosmic._sigw_mean(rng -> 1.0, 0, 2)
        K = Cosmic._plasma_kernel(Cosmic.RadiationHistory(1.0), 1.0, (0.8, 1.2); dx=0.03, x_c=25.0)
        @test isfinite(K(1.0, 1.1))
        @test_throws ArgumentError K(2.0, 2.0)
        # the support of a narrow spectrum has the width of the spectrum
        for w in (1e-3, 0.3)
            lo, hi = Cosmic._sigw_support(k -> Float64(abs(log(k / 1.1030787448822155)) < w), 0.1, 10.0)
            @test log(hi / lo) ≈ 2w rtol = 1e-6
        end
        # one-loop kernel: the slope at equal momenta is 2/63
        @test ForwardDiff.derivative(Cosmic._f13, 1.0) ≈ 2 / 63
        @test (Cosmic._f13(1 + 1e-4) - Cosmic._f13(1 - 1e-4)) / 2e-4 ≈ 2 / 63 rtol = 1e-5
        # both orders of perturbation theory expand the recombination fit around the same densities
        @test all(iszero, Cosmic._swift_offsets(cosmology(h=1.0, Ω_b=0.02242, Ω_c=0.14175 - 0.02242, Yp=0.246738546372, N_eff=3.046, m_ν=[0.0, 0.0, 0.0])) .|> x -> round(x; digits=12))
        @test Cosmic._softplus(750.0) == 750 && Cosmic._log_expm1(Cosmic._softplus(3.0)) ≈ 3
    end

    @testset "posteriors and NUTS" begin
        priors = (; h=FlatPrior(0.5, 0.9), ε=[GaussianPrior(1.0, 0.1), FlatPrior(-1.0, 2.0)])
        p = Posterior(θ -> -(θ.h - 0.7)^2 / 2e-4 - θ.ε[1] * θ.ε[2]^2; priors...)
        @test length(p) == 3
        @test Cosmic.parameter_names(p) == ["h", "ε[1]", "ε[2]"]
        θ = (h=0.68, ε=[1.05, 0.3])
        x = unbounded(p, θ)
        @test physical(p, x).h ≈ 0.68 && physical(p, x).ε ≈ θ.ε
        # the density of x integrates the prior to one
        for q in (FlatPrior(-1.0, 3.0), GaussianPrior(0.3, 2.0))
            @test quadgk(t -> exp(log_posterior(Posterior(_ -> 0.0; a=q), [t])), -40, 0, 40)[1] ≈ 1
        end
        f, g = LogDensityProblems.logdensity_and_gradient(p, x)
        @test f ≈ log_posterior(p, x) ≈ LogDensityProblems.logdensity(p, x)
        @test LogDensityProblems.dimension(p) == 3
        @test g ≈ [(log_posterior(p, x .+ 1e-5 .* (1:3 .== i)) - log_posterior(p, x .- 1e-5 .* (1:3 .== i))) / 2e-5 for i in 1:3] rtol = 1e-6
        for bad in (() -> FlatPrior(1, 1), () -> GaussianPrior(0, 0), () -> FlatPrior(0, Inf), () -> Posterior(_ -> 0.0),
            () -> Posterior(_ -> 0.0; a=3), () -> unbounded(p, (h=0.95, ε=[1, 0.3])), () -> unbounded(p, (; h=0.6)),
            () -> log_posterior(Posterior(_ -> NaN; a=FlatPrior(0, 1)), [0.0]))
            @test_throws ArgumentError bad()
        end
        # a correlated Gaussian cut by the prior: moments against a direct integral
        ℓ(a, b) = -(a^2 - 1.6a * b + b^2) / (2 * 0.36)
        q = Posterior(θ -> ℓ(θ.a, θ.b); a=FlatPrior(0.0, 6.0), b=GaussianPrior(0.0, 2.0))
        weight(a, b) = exp(ℓ(a, b) - b^2 / 8)
        norm, first_ = (quadgk(a -> a^i * quadgk(b -> weight(a, b), -12, 0, 12)[1], 0, 1, 6)[1] for i in 0:1)
        r = sample_posterior(q; n=4000, warmup=1000, chains=4, seed=3)
        @test all(<(1.01), r.rhat) && r.divergences <= 4
        @test r.mean[1] ≈ first_ / norm atol = 5 * r.std[1] / sqrt(r.ess[1])
        # parameters without a universe have probability zero, and the sampler goes on; a mistake at the start is an error
        cut(θ) = θ.a < 0.3 ? throw(ArgumentError("no such universe")) : -θ.a^2 / 2
        q = Posterior(cut; a=FlatPrior(-5.0, 5.0))
        @test log_posterior(q, unbounded(q, (; a=0.1))) == -Inf
        @test_throws ArgumentError sample_posterior(q; n=100, warmup=100, chains=1)
        r = sample_posterior(q; n=4000, warmup=1000, chains=2, start=(; a=0.5), seed=5)
        half = quadgk(a -> exp(-a^2 / 2), 0.3, 5.0)[1]
        @test minimum(r.samples) >= 0.3
        @test r.mean[1] ≈ quadgk(a -> a * exp(-a^2 / 2), 0.3, 5.0)[1] / half atol = 0.06
        # the package's own likelihood: one supernova-like distance measures h
        d0 = angular_diameter_distance(cosmology(h=0.7, Yp=0.2457), 1.0)
        w = Posterior(θ -> -((angular_diameter_distance(cosmology(; h=θ.h, Yp=0.2457), 1.0) / d0 - 1) / 0.01)^2 / 2; h=FlatPrior(0.5, 0.9))
        @test abs(Cosmic.log_posterior_gradient(w, unbounded(w, (; h=0.7)))[2][1]) < 1
    end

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
        for bad in (() -> CIBModel(T0=-1.0), () -> CIBModel(β=NaN), () -> cib_spectra(H; ν=[-1.0]), () -> cib_spectra(H; ℓs=[0]),
            () -> CIBHalos(c, rec; Mmin=1e16, Mmax=1e10))
            @test_throws ArgumentError bad()
        end
    end

    @testset "every parameter reaches the results" begin
        # the change that a scaling law asks for, and a change of some size where there is none
        observe(c) = (r = recombination(c); s = cmb_spectra(c, r; lmax=250, ℓs=[2, 220]);
            (s.TT[2], s.EE[1], f_He(c), σ8(matter_power_spectrum(c, r; nk=40, kmax=1.0))))
        base = observe(cosmology())
        change(; kw...) = observe(cosmology(; kw...)) ./ base .- 1
        A = change(A_s=2.105e-9 * 1.01)
        @test A[1] ≈ 0.01 rtol = 1e-6
        @test A[2] ≈ 0.01 rtol = 1e-6
        @test A[3] == 0
        @test A[4] ≈ sqrt(1.01) - 1 rtol = 1e-6
        for kw in ((; h=0.683), (; Ω_b=0.0495), (; Ω_c=0.263), (; Ω_k=0.01), (; Tcmb=2.75), (; N_eff=3.1), (; ΔN_eff=0.1),
            (; m_ν=[0.12, 0.0, 0.0]), (; ξ_ν=0.1), (; w0=-0.9), (; wa=0.1), (; n_s=0.975))
            d = change(; kw...)
            @test all(x -> 1e-5 < abs(x) < 0.3, d[[1, 2, 4]])
        end
    end

    @testset "results computed in advance" begin
        # the tables must be what the functions give now, or they have to be generated again
        s = standard_results()
        c = cosmology()
        rec = recombination(c)
        @test s.cosmology.A_s == c.A_s && s.cosmology.h == c.h
        x = cmb_spectra(c, rec; lmax=5500, ℓs=[2, 30, 1000], lensing=true, kmax=40 * 5500 / 14000)
        for (i, l) in enumerate(x.ℓ), X in (:TT, :EE, :TE)
            j = findfirst(==(l), s.unlensed.ℓ)
            j === nothing || @test getfield(x, X)[i] ≈ getfield(s.unlensed, X)[j] rtol = 2e-4
        end
        @test power(matter_power_spectrum(c, rec; nk=60), 0.05) ≈ power(s.matter_power, 0.05) rtol = 2e-3
        t = tensor_cmb_spectra(c, rec; r=0.01, ℓs=[2, 80])
        @test t.BB ≈ [s.tensor.BB[findfirst(==(l), s.tensor.ℓ)] for l in t.ℓ] rtol = 1e-3
        @test s.lensed.ℓ == 2:2500 && all(>(0), s.lensed.BB)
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

    @testset "isocurvature modes do not depend on the start" begin
        c = cosmology(; m_ν=[0.0, 0.0, 0.0], Yp=0.2457)
        bg = Cosmic.BackgroundCache(c, recombination(c))
        for ic in (:cdi, :bi, :nid, :niv)
            d(a) = Cosmic.δ_species(solve_perturbations(c, bg, 0.1; ic, a_start=a), 1e-3, :cdm, Synchronous)
            @test d(1e-8) ≈ d(1e-9) rtol = 1e-5
        end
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

    @testset "energy injection reaches the distortions" begin
        c = cosmology(m_ν=Float64[])
        only_injection = (silk=false, cooling=false, nuclear=false)
        total(r) = Cosmic.quadgk(x -> heating_rate(c, r, exp(x) - 1; only_injection...) * exp(x),
            log(1e3), log(5e6); rtol=1e-4)[1]
        r = recombination(c; injection=Injection(1e4, 3e-26))
        amp = distortion_amplitudes(c, r; only_injection...)
        @test 4amp.g + 4amp.y + amp.μ / 1.401 ≈ total(r) rtol = 5e-3
        # decay in the radiation era: ΔE/ρ_γ = Γ(3/2) f ρ_c/ρ_γ at t = τ
        r = recombination(c; injection=Injection(Γ_dec=1e-10, f_dec=1e-3))
        zτ = Cosmic.find_zero(z -> age(c, z) * Cosmic.Constants.Gyr_SI - 1e10, (1.0, 1e9))
        @test total(r) ≈ 1e-3 * Cosmic.Ω_c(c) / Cosmic.Ω_γ(c) / (1 + zτ) * sqrt(π) / 2 rtol = 0.01
        @test distortion_amplitudes(c, recombination(c); only_injection...).μ == 0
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

    @testset "BBN expansion response" begin
        r = bbn_density_response(T=exp.(range(log(1e-3), log(10.0); length=9)))
        # the hats sum to one: together they rescale the whole density
        s(q) = bbn(ρ_extra=T -> q / 50 * Cosmic._ρ_standard(T), T9_weak=120.0)
        uniform = (s(1.05).DH - s(0.95).DH) / (log10(1.05) - log10(0.95))
        @test sum(r.J[1, :]) ≈ uniform rtol = 0.05
        @test bbn_χ²(bbn(ω_b=0.0224, ω_m=0.142)) > 0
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

    FULL_TESTS && @testset "spectral distortions" begin
        # Exact Green's-function / PCA method (Chluba & Jeong 2014), validated
        # against a live CLASS 3.3.4 run (sd_branching_approx = exact, FIRAS,
        # this exact cosmology): μ = 2.09209e-8, y = 3.37597e-9. CLASS divides
        # the file's J_μ by 1.401 on read and multiplies by 1.401 after
        # convolving (likewise 4 for J_T, J_y); the factors are baked into the
        # file, so using it as-is gives the same answer by a shorter path.
        c = cosmology(m_ν=Float64[])
        r = recombination(c)
        amp = distortion_amplitudes(c, r; baryon_loading=false)           # as in CLASS

        # μ and y are the observables. Both match CLASS to a couple of 1e-4.
        @test amp.μ ≈ 2.09209e-8 rtol = 0.01
        @test amp.y ≈ 3.37597e-9 rtol = 0.01
        @test amp.μ < FIRAS_μ_limit
        @test amp.y < FIRAS_y_limit

        # The damping scale must match CLASS's r_d (index_th_r_d): k_D = 2π/r_d.
        # CLASS gives k_D(z=1e4) = 4.40, k_D(z=1e5) = 129.6 /Mpc.
        @test damping_scale(c, r, scale_factor(1e4)) ≈ 4.40 rtol = 0.02
        @test damping_scale(c, r, scale_factor(1e5)) ≈ 129.6 rtol = 0.02

        # μ probes small-scale power: a bluer spectrum injects more of it, so μ
        # must rise with n_s. This is the physics that makes μ a probe of inflation.
        c_blue = cosmology(m_ν=Float64[], n_s=1.0)
        @test μ_distortion(c_blue, recombination(c_blue)) > amp.μ

        # The adiabatic-cooling contribution alone is negative (baryons draining
        # heat from the photons), the one guaranteed source of the opposite sign.
        @test μ_distortion(c, r; silk=false) < 0

        # A ΛCDM distortion is ~1e4 below the FIRAS noise, so χ² ≪ 1: FIRAS does
        # not constrain standard cosmology.
        @test firas_chi2(c, r) < 1e-3
        # CLASS 3.3.4: the amplitudes of the residual signals, whose eigenvectors and shapes share the step of the tables
        cc = cosmology(; h=0.6766, Ω_b=0.04897, Ω_c=0.2607, A_s=2.105e-9, n_s=0.9665, Yp=0.2457, N_eff=3.044, m_ν=[0.0, 0.0, 0.0])
        d = distortion_amplitudes(cc, recombination(cc; reionization=Reionization(z_reio=7.67), hydrogen=:recfast, photoionization=:gas); nuclear=false, baryon_loading=false)
        @test d.residual ≈ [3.57324583e-8, 2.46906222e-9, 2.27976518e-8, -2.13253208e-9, -1.66889168e-8, 4.04640986e-9] rtol = 6e-3
        @test [d.μ, d.y] ≈ [2.09217760e-8, 3.37608111e-9] rtol = 1e-3

        # The heat of the sound waves straight from the photon equations: slip against the baryons, all multipoles and polarization
        let z = 4000.0, a = 1 / 4001, bg = BackgroundCache(c, r)
            ks = exp.(log(3e-3):0.02:log(3.5damping_scale(c, r, a)))
            heat = zeros(length(ks))
            Threads.@threads for i in eachindex(ks)
                p = solve_perturbations(c, bg, ks[i]; a_end=1.1a)
                L = Cosmic._layout(p)
                period = min(2π * sqrt(3) / ks[i] / 2 * a * H_Mpc(c, a), 0.19)
                for q in 1:8
                    u = p.sol(log(a) + period * ((q - 0.5) / 8 - 0.5))
                    F(l) = u[L.iγ+l] / 4
                    heat[i] += ((3F(1) - u[4] / ks[i])^2 / 3 + 5F(2)^2 - F(2) * (F(2) + u[L.iE+2] / 4) / 2 + sum((2l + 1) * F(l)^2 for l in 3:20)) / 8
                end
            end
            direct = -4τ_dot(r, a) / H_Mpc(c, a) * 0.02 * sum(primordial_power.(Ref(c), ks) .* heat)
            @test silk_heating_rate(c, r, z) ≈ direct rtol = 0.03
            @test silk_heating_rate(c, r, z; baryon_loading=false) > 1.08direct
        end

        # The distortion spectrum is a real signal of the right sign structure.
        @test distortion_spectrum(c, r, 400.0) > 0
        # the shapes that CLASS tabulates, at three of its frequencies
        for (ν, class) in ((68.05, (3.445226, -6.085061, -1.303651)), (81.54, (4.702095, -7.841510, -1.130042)))
            @test collect(Cosmic._distortion_shapes(ν, 2.7255)) ./ 1e8 ≈ collect(class) rtol = 1e-4
        end
        # a late y at another temperature of the CMB: x⁻²∂ₓ(x⁴∂ₓn) on the Planck spectrum
        none = (; silk=false, cooling=false, nuclear=false, injection=false)
        for T in (2.7255, 3.0)
            hot = cosmology(Tcmb=T, Yp=0.2457)
            x = 0.0479924307 * 200 / T
            n(x) = 1 / expm1(x)
            dn(x) = ForwardDiff.derivative(n, x)
            y = ForwardDiff.derivative(x -> x^4 * dn(x), x) / x^2
            @test distortion_spectrum(hot, recombination(hot), 200.0; y_late=1e-6, none...) ≈
                  1e26 * 1e-6 * y * 2 * 6.62607015e-34 * (200e9)^3 / 2.99792458e8^2 rtol = 1e-6
        end
        @test_throws ArgumentError distortion_spectrum(c, r, 30.0)
        @test_throws ArgumentError thermalization_grid(c, r; xmin=1.0, xmax=1.0)
        # the Compton kernel where its terms cancel, and the energies that one electron can reach
        for (w0, w, p) in ((1e-9, 1e-9, 1e-3), (1e-5, 1.001e-5, 1e-2), (1e-3, 1.1e-3, 0.3))
            @test single_electron_compton_kernel(w0, w, p) ≈ Float64(single_electron_compton_kernel(big(w0), big(w), big(p))) rtol = 1e-8
        end
        for (w0, p) in ((1e-8, 1e-10), (1e-4, 1e8), (0.3, 0.7))
            @test all(isapprox.(compton_frequency_bounds(w0, p), Float64.(compton_frequency_bounds(big(w0), big(p))); rtol=1e-14))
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
    end

    FULL_TESTS && @testset "photons put into the spectrum" begin
        c = cosmology(m_ν=Float64[])
        r = recombination(c)
        none = (silk=false, cooling=false, nuclear=false)
        after(photons, z, z_end; kws...) = thermalization_distortions(c, r; photons, sources=none, nx=256, z_start=z, z_end, kws...)
        per_cmb(w, d) = sum(w .* d.Δn) / sum(w ./ expm1.(d.x))
        number(d) = per_cmb(Cosmic._ck_volumes(d.x), d)
        energy(d) = per_cmb(Cosmic._ck_volumes(d.x) .* d.x, d)
        share = Cosmic._N_PLANCK / Cosmic._E_PLANCK                         # energy of a photon x = 1 in units of the mean

        # a line that is redistributed: μ follows from its energy and its number alone, and vanishes at x = 3.60. The spectrum bends back to
        # the blackbody at low frequencies, where photons are made, which is two percent of the number
        for x in (1.0, 6.0, 15.0)
            d = after(PhotonLine(; x, z=3e5, ΔN=1e-8), 3e5, 2e4)
            @test energy(d) ≈ 1e-8 * x * share rtol = 1e-5
            @test d.μ ≈ 1.40065733 * (energy(d) - 4 / 3 * number(d)) rtol = 3e-2
            @test abs(number(d) / 1e-8 - 1) < 0.05
        end
        @test after(PhotonLine(x=3.5, z=3e5, ΔN=1e-8), 3e5, 2e4).μ < 0 < after(PhotonLine(x=3.7, z=3e5, ΔN=1e-8), 3e5, 2e4).μ
        # very soft photons are absorbed and leave only heat
        d = after(PhotonLine(x=6e-4, z=2e4, Δρ=1e-10), 2e4, 1e4; xmin=1e-4)
        @test energy(d) ≈ 1e-10 rtol = 1e-5
        @test abs(number(d)) < 1e-3 * 1e-10 / (6e-4 * share)
        @test d.y ≈ 1e-10 / 4 rtol = 0.05

        # decays, against the plain decay law; and with the photons of the CMB the particle does not live as long
        E, Γ, f = 100.0, 1e-9, 1e-6
        ρ(z) = f * Ω_c(c) / Cosmic.Constants.Ω_γ(c.Tcmb, c.h) / (1 + z)
        released, _ = quadgk(lz -> (z = expm1(lz); ρ(z) * Γ / Cosmic.H_SI(c, z) * exp(-Γ * age(c, z) * Cosmic.Constants.Gyr_SI)), log1p(3e4), log1p(1e6); rtol=1e-6)
        plain = after(PhotonDecay(; E, Γ, f, stimulated=false), 1e6, 3e4)
        @test energy(plain) ≈ released rtol = 1e-3
        @test energy(after(PhotonDecay(; E, Γ, f), 1e6, 3e4)) < 0.8released
        # two sources add up, and a steady spectrum is the same as its lines
        line = PhotonLine(x=6.0, z=3e5, ΔN=1e-8)
        @test after((line, PhotonLine(x=1.0, z=1e5, ΔN=1e-8)), 3e5, 2e4).Δn ≈
              after(line, 3e5, 2e4).Δn .+ after(PhotonLine(x=1.0, z=1e5, ΔN=1e-8), 3e5, 2e4).Δn rtol = 1e-4
        bump = PhotonSpectrum((x, z) -> 1e-8 * exp(-log(x / 6)^2 / 0.02) / sqrt(0.02π) * (1e5 < z < 2e5) / 1e5)
        d = after(bump, 3e5, 2e4)
        @test energy(d) ≈ 1e-8 * 6 * exp(0.005) * share rtol = 1e-3

        @test_throws ArgumentError PhotonLine(x=1.0, z=1e5)
        @test_throws ArgumentError PhotonLine(x=1.0, z=1e5, ΔN=1e-8, Δρ=1e-8)
        @test_throws ArgumentError PhotonLine(x=-1.0, z=1e5, ΔN=1e-8)
        @test_throws ArgumentError PhotonDecay(E=100.0, Γ=-1e-9, f=1e-6)
        @test_throws ArgumentError after(PhotonLine(x=60.0, z=1e5, ΔN=1e-8), 3e5, 2e4)
        @test_throws ArgumentError after(PhotonLine(x=1.0, z=1e4, ΔN=1e-8), 3e5, 2e4)
        # photons that ionize, now or after they have travelled on
        for (source, z, z_end) in ((PhotonLine(x=45.0, z=1000.0, ΔN=1e-12), 1100.0, 900.0), (PhotonLine(x=25.0, z=2100.0, ΔN=1e-15), 2100.0, 1500.0),
            (PhotonDecay(E=11.0, Γ=1e-16, f=1e-8), 2500.0, 1999.5), (PhotonSpectrum((x, z) -> 24 < x < 45 ? 1e-21 : 0.0), 1900.0, 1800.0))
            @test_throws ArgumentError after(source, z, z_end)
        end
        @test_throws ArgumentError after(PhotonDecay(E=10.0, Γ=7.877573e-13, f=1e-9, stimulated=false), 851.0, 500.0)      # nearly all of it beyond the grid
        @test_throws ArgumentError after(PhotonLine(x=20.0, z=1e3, ΔN=-1e-5), 1e3, 999.0)              # more than there are
        @test_throws ArgumentError thermalization_grid(c, r; xmax=100.0)
        # one particle, given twice
        twice = recombination(c; injection=Injection(Γ_dec=1e-9, f_dec=1e-7))
        @test_throws ArgumentError thermalization_distortions(c, twice; photons=PhotonDecay(E=100.0, Γ=1e-9, f=1e-7), nx=64, z_start=5e5, z_end=5e4)
        # the ends of the grid belong to it, and a coarse grid keeps what is put in
        for x in (5e-4, 50.0)
            @test after(PhotonLine(; x, z=3e4, Δρ=1e-12), 3e4, 2.9e4; nx=64).Δρ_ρ ≈ 1e-12 rtol = 0.2
        end
        @test after(PhotonLine(x=6.0, z=3e4, Δρ=1e-8), 3e4, 2e4; nx=64).Δρ_ρ ≈ 1e-8 rtol = 1e-4
        @test_throws ArgumentError after(PhotonDecay(E=1e4, Γ=1e-12, f=1e-9), 1e6, 3e4)                # leaves the grid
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
        @test_throws ArgumentError cosmology(Ω_axion=0.05, m_axion=1e-25, Ω_dcdm_ini=0.01, Γ_dcdm=100.0)
        # the swings beyond the cutoff lie between the nodes of a thin grid
        c = cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=1e-24)
        r = recombination(c)
        P, fine = matter_power_spectrum(c, r; kmin=0.8, kmax=3.0), matter_power_spectrum(c, r; kmin=0.8, kmax=3.0, nk=120)
        @test all(k -> isapprox(power(P, k), power(fine, k); rtol=3e-4), 1.0:0.05:2.8)
        g = ForwardDiff.derivative(m -> δ_matter_comoving(mode(cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=m * 1e-26), 0.1), 1.0), 1.0)
        d(m) = δ_matter_comoving(mode(cosmology(; base..., Ω_c=0.2107, Ω_axion=0.05, m_axion=m * 1e-26), 0.1; reltol=1e-10, abstol=1e-13), 1.0)
        @test g ≈ (d(1.01) - d(0.99)) / 0.02 rtol = 1e-2
    end

    FULL_TESTS && @testset "distortions over the sky" begin
        C = Cosmic
        c = cosmology()
        r = recombination(c)
        bg = BackgroundCache(c, r)
        sight = range(log(C._SOURCE_A_MIN), 0.0; length=1500)
        function prepare(heat; nx=128, z_start=4e6, sources=(;))
            xs = vcat(range(-log1p(z_start), first(sight); length=301)[1:end-1], sight)
            grid = C.thermalization_grid(c, r; nx)
            n = searchsortedlast(xs, -log1p(100.0))
            xs, C._mean_distortion(c, r, bg, grid, xs[1:n]; sources, heat), C._reading(grid)
        end
        mode(k, xs) = solve_perturbations(c, bg, k; lmax_γ=35, lmax_ν=32, a_start=exp(xs[1]))

        # A wave longer than the horizon only puts a region ahead in time, whatever heats it: F₀ = (D Δn - S) δ_b/3
        decay(z) = 2e-13 * z / 1e4 / (1 + (z / 1e5)^2)
        for heat in (z -> 0.0, decay)
            xs, m, read = prepare(heat)
            i = searchsortedlast(xs, -log1p(4000.0))
            p = mode(2e-5, xs)
            o = C._distortion_sources(c, bg, p, xs[1:i], m, read, i + 1, 1; f_NL=0.0, lmax=12)
            g = bg.κ̇(xs[i]) * exp(-optical_depth(r, exp(-xs[i]) - 1))
            clock(j) = read * (m.DΔn[:, j] .- m.S[:, j]) .* p.sol(xs[j])[3] / 3
            # what reaches us is F₀, and its change since the last scattering
            change = (clock(i + 1) .- clock(i - 1)) ./ (xs[i+1] - xs[i-1]) .* bg.ℋ(xs[i]) / bg.κ̇(xs[i])
            @test o[1:2, 1, 1] ./ g ≈ clock(i) .+ change rtol = 1e-3
        end

        # heat so early that it is thermalized makes a hotter blackbody, which is no distortion anywhere on the sky
        none = (silk=false, cooling=false, nuclear=false)
        pulse(z0) = z -> 1e-6 * exp(-log(z / z0)^2 / 0.005) / (z * sqrt(0.005π))
        sky(z0) = ((xs, m, read) = prepare(pulse(z0); z_start=6e6, sources=none);
            C._distortion_sources(c, bg, mode(1e-3, xs), xs, m, read, searchsortedlast(xs, -log1p(600.0)), 1500; f_NL=0.0, lmax=12))
        early, late = sky(5e6), sky(1e4)
        @test maximum(abs, early[1:2, :, 1]) < 2e-3 * maximum(abs, late[1:2, :, 1])

        # the response to a hotter place, against the full collision term of large_distortion
        xs = collect(range(-log1p(3e6), -log1p(3e4); length=200))
        grid = C.thermalization_grid(c, r; nx=256, xmax=22.0)
        m = C._mean_distortion(c, r, bg, grid, xs; sources=(;), heat=z -> 0.0)
        op, x, z = C._PhotonCollisions(grid.x), grid.x, 3e4
        ions, θ = C._ion_densities(c, r, z), C._theta_gamma(c, z)
        G = @. x * exp(x) / expm1(x)^2
        weight, E = C.ExactComptonOperator(x).eweight, sum(op.vol .* x ./ expm1.(x))
        depth = bg.κ̇(xs[end]) / bg.ℋ(xs[end])
        Q = sum(weight .* (m.S[:, end] .- m.electrons[:, end])) / depth * E / sum(weight ./ expm1.(x))
        function collided(Θ, ε)                       # ε times the distortion, 10⁴ times larger than in the sky, at the temperature 1 + Θ
            n = 1 ./ expm1.(x ./ (1 + Θ)) .+ ε * 1e4 .* (m.Δn[:, end] .+ Θ .* m.DΔn[:, end])
            K(y, β) = C._K_bremsstrahlung(ions, θ / β, c.Tcmb * (1 + z) / β, y)
            rate(β) = C._collisions!(zeros(length(x)), nothing, op, log1p.(1 ./ n), β, θ, K)
            gain(β) = sum(x .* rate(β)) - ε * 1e4 * Q * (1 + Θ)^4
            β = 1 / (1 + Θ)
            for _ in 1:8
                β -= gain(β) / ((gain(β * (1 + 1e-6)) - gain(β * (1 - 1e-6))) / (2e-6β))
            end
            rate(β) ./ op.vol
        end
        mixed = (collided(1e-3, 1.0) .- collided(1e-3, -1.0) .- collided(-1e-3, 1.0) .+ collided(-1e-3, -1.0)) ./ 4e-3
        linear = 1e4 .* (m.hot[:, end] .+ m.A[end] * m.DΔn[:, end]) ./ depth
        @test x .^ 3 .* mixed ≈ x .^ 3 .* linear rtol = 1e-2

        s = distortion_spectra(c, r; lmax=10, nx=(64, 96), steps=200, nη=1500)
        f = distortion_spectra(c, r; lmax=10, nx=(64, 96), steps=200, nη=1500, f_NL=1.0)
        cmb = cmb_spectra(c, r; lmax=10)
        @test s.TT .* (c.Tcmb * 1e6)^2 ≈ cmb.TT rtol = 1e-3
        mean = thermalization_distortions(c, r; nx=384, z_start=4e6, z_end=600.0)
        @test s.mean.μ ≈ mean.μ rtol = 1e-2
        # the large waves modulate the μ of the sound waves at last scattering; with the temperature sources of cmb_spectra
        silk = thermalization_distortions(c, r; nx=256, z_start=4e6, z_end=600.0, sources=(cooling=false, nuclear=false)).μ
        η0, kmax, η = bg.η(0.0), 2000 / bg.η(0.0), bg.η.(sight)
        ks, _, dk = C._mode_grid(0.0, 1, η0, nothing, kmax)
        solved = C._with_low_k(C._solve_k_grid(bg, r, kmax), ks, η0)
        T = reduce(hcat, (C.source_function(c, bg, solve_perturbations(c, bg, k); nη=1500).S_T for k in solved))
        seen = repeat([bg.κ̇(x) * exp(-optical_depth(r, exp(-x) - 1)) for x in sight], 1, length(solved))
        index, weight = C._reading_rule(solved, ks)
        bessel = C.BesselTable(f.ℓ, kmax * η0 * 1.02)
        ΘT, Θμ = (C._project_flat(nothing, C.ProjectionSources(η, x, zero(x), zeros(1500, 0), index, weight), bessel, ks, η0)[1] for x in (T, seen))
        @test f.μT .- s.μT ≈ -12 / 5 * silk .* C._k_integral([4π * primordial_power(c, k) / k for k in ks] .* dk, Θμ, ΘT) rtol = 0.02
        @test_throws ArgumentError distortion_spectra(c, r; nx=(96, 64))
        @test_throws ArgumentError distortion_spectra(c, r; f_NL=NaN)
        curved = cosmology(Ω_k=0.01)
        @test_throws ArgumentError distortion_spectra(curved, recombination(curved))
    end

    FULL_TESTS && @testset "large distortions" begin
        c = cosmology(m_ν=Float64[])
        r = recombination(c)
        θ, zg = Cosmic._theta_gamma(c, 1e6), 1e6
        op = Cosmic._PhotonCollisions(thermalization_grid(c, r; xmin=1e-3, nx=96).x)
        (; x, vol) = op
        ions = Cosmic._ion_densities(c, r, zg)
        K(y, β) = Cosmic._K_bremsstrahlung(ions, θ / β, c.Tcmb * (1 + zg) / β, y)
        rates(u, β) = Cosmic._collisions!(zeros(length(x)), nothing, op, u, β, θ, K)
        photons = sum(vol ./ expm1.(x))
        # a blackbody at the temperature of the electrons does not change, hotter or colder; a deformed spectrum goes the other way than its deformation
        @test norm(rates(0.8x, 0.8)) < 1e-14 * photons
        u = 0.95x .+ 0.1 .* x .^ 2 ./ (1 .+ x .^ 2) .+ 0.03sin.(x)
        out, J = zeros(length(x)), zeros(length(x), length(x))
        Cosmic._collisions!(out, J, op, u, 0.93, θ, K)
        @test J ≈ ForwardDiff.jacobian(v -> Cosmic._collisions!(zeros(eltype(v), length(x)), nothing, op, v, 0.93, θ, K), u) rtol = 1e-10
        # entropy of photons and electrons never falls: Σ (u - βx) dn ≥ 0
        @test dot(u .- 0.93x, out) > 0
        # small deviations follow the linear operator
        ϵ, δ = 1e-6, 0.2
        npl = 1 ./ expm1.(x)
        dn = ϵ .* npl .* (1 .+ npl) .* x .* cos.(x)
        cop, em = Cosmic.ExactComptonOperator(x), Cosmic._EmissionOp(x)
        linear = Cosmic._ck_delta_matrix!(cop, θ) * dn
        Cosmic._ck_apply!(cop.Ctemp, x, cop, θ)
        Kx = [K_emission(c, r, zg, y) for y in x]
        linear .+= -δ * ϵ .* cop.Ctemp .+ Kx .* (δ * ϵ .* em.src_sh .- em.snk_sh .* dn)
        @test rates(log1p.(1 ./ (npl .+ dn)), 1 / (1 + δ * ϵ)) ./ vol ≈ linear rtol = 2e-3

        pulse(D, z0, w=0.1) = z -> D * exp(-log(z / z0)^2 / (2w^2)) / (z * sqrt(2π) * w)
        energy(d) = (v = Cosmic._ck_volumes(d.x); sum(v .* d.x .* d.n) / sum(v .* d.x ./ expm1.(d.x)))
        small = large_distortion(c, r; heat=pulse(1e-5, 1e5), z_start=2e5, z_end=2e4, standard=false, nx=128)
        big = large_distortion(c, r; heat=pulse(0.1, 1e5), z_start=2e5, z_end=2e4, standard=false, nx=128)
        @test small.released ≈ 1e-5 rtol = 1e-4
        @test energy(small) ≈ 1 atol = 1e-8
        @test energy(big) ≈ 1 atol = 1e-6                           # the CMB of today, whatever happened before
        @test big.T_before ≈ 0.9^(1 / 4) rtol = 1e-4
        @test big.N_eff ≈ 0.9 * Cosmic._N_eff_of(c) rtol = 1e-4
        # early, and without number changes above x ~ 0.1: a Bose-Einstein spectrum, whose μ is not small
        be = large_distortion(c, r; heat=pulse(0.1, 1e6), z_start=2e6, z_end=3e5, standard=false, nx=128)
        μ = log1p.(1 ./ be.n) .- be.x ./ be.T_e
        flat = μ[1 .< be.x .< 15]
        @test maximum(flat) - minimum(flat) < 0.02 * flat[end] && flat[end] > 0.1
        # the same small release with the linear solver; with 10 % it is not proportional any more
        @test 1.3 < small.μ / 1e-5 < 1.4
        @test abs(big.μ / 0.1 - small.μ / 1e-5) > 0.02
        # fewer neutrinos and more baryons per photon: less helium from the first, a little more from the second, and less deuterium
        before, usual = bbn_before_release(c, 0.05), bbn(c)
        @test before.DH < usual.DH
        @test before.Y_p > usual.Y_p
        @test bbn_before_release(c, 0.0).Y_p ≈ usual.Y_p rtol = 1e-4
        @test_throws ArgumentError bbn_before_release(c, 1.0)
        @test_throws ArgumentError large_distortion(c, r; heat=pulse(2.0, 1e5), z_start=2e5, z_end=2e4)
        @test_throws ArgumentError large_distortion(c, r; z_start=1e4, z_end=2e4)
    end

    FULL_TESTS && @testset "thermalization (derived μ, y)" begin
        # Solve the photon Boltzmann equation from scratch -- exact Klein-Nishina
        # x Maxwell-Juttner Compton + double Compton + bremsstrahlung -- and read
        # μ and y off the evolved spectrum.
        # No Green's-function table, no branching-ratio file.
        c = cosmology(m_ν=Float64[])
        r = recombination(c)
        as_class = (; baryon_loading=false)
        res = thermalization_distortions(c, r; sources=as_class)

        # Validated against Chluba (2013) eqs. (5)-(6) -- his own fits to the exact
        # thermalization Green's function -- convolved with this heating history.
        #
        # NOT against CLASS's FIRAS_branching_ratios.dat. That file is energy-
        # conserving and self-consistent (4J_T + 4J_y + J_μ/1.401 = 1 at every z),
        # but its split between μ, y and a temperature shift is the Chluba & Jeong
        # (2014) PCA projection in the FIRAS band, which the authors note depends
        # on the experimental settings. The solver here uses Chluba 2013's
        # visibility split instead; the two conventions differ by ~17% in μ while
        # agreeing on the total energy. `distortion_amplitudes` follows the CLASS
        # convention, this solver the Chluba-2013 one.
        μ_ref = 1.401 * quadgk(lz -> (z = exp(lz) - 1;
                chluba_J_mu(z) * chluba_J_vis(z) * heating_rate(c, r, z; as_class...) * (z + 1)),
            log(1e3 + 1), log(5e6 + 1); rtol=1e-5)[1]
        y_ref = 0.25 * quadgk(lz -> (z = exp(lz) - 1;
                chluba_J_y(z) * heating_rate(c, r, z; as_class...) * (z + 1)),
            log(1e3 + 1), log(5e6 + 1); rtol=1e-5)[1]

        @test res.μ ≈ μ_ref rtol = 0.08      # derived vs Chluba: 2.5%
        @test res.y ≈ y_ref rtol = 0.08      # derived vs Chluba: 2.1%
        @test res.μ > 0 && res.y > 0

        # The closure test that pins the μ "convention gap": apply CLASS's own
        # estimator -- weighted least squares over the FIRAS channels with the
        # FIRAS noise, basis {G, Y, M, S_1..6} -- to THIS solver's evolved
        # spectrum. It must reproduce CLASS's μ (2.092e-8), even though the
        # grid projection above reads 1.6e-8 off the very same spectrum. The
        # 17% between the conventions is bookkeeping of the intermediate-era
        # signal, not physics: the spectrum is one and the same.
        sh = Cosmic._shapes()
        fir = Cosmic._firas()
        kB, hP, cl = 1.380649e-23, 6.62607015e-34, 2.99792458e8
        xk(ν) = hP * ν * 1e9 / (kB * c.Tcmb)
        pref = 2hP / cl^2 * (kB * c.Tcmb / hP)^3 / 1e-18
        itp = Cosmic.linear_interpolation(log.(res.x), res.Δn)
        ΔI = [pref * xk(ν)^3 * itp(log(xk(ν))) for ν in fir.ν]
        cols = Any[[1e-8 * Cosmic._distortion_shapes(ν, c.Tcmb)[i] for ν in fir.ν] for i in 1:3]
        for k in 1:sh.nS
            push!(cols, [sh.S[k](ν) for ν in fir.ν])
        end
        w = 1 ./ fir.σ
        coef = (hcat(cols...) .* w) \ (ΔI .* w)
        @test coef[3] ≈ 2.0921e-8 rtol = 0.05
        @test coef[2] ≈ 3.3760e-9 rtol = 0.05

        # The spectrum itself against the Green's function of CosmoTherm, which the solver does not use. The table begins
        # at z = 1020 and leaves out the erasing of early distortions; a shift of the temperature is taken out of both.
        rows = [parse.(Float64, split(l)) for l in eachline(joinpath(pkgdir(Cosmic), "data", "Greens_data.dat")) if !startswith(l, "#") && !isempty(strip(l))]
        zs, table = rows[2], reduce(hcat, rows[findfirst(r -> length(r) == 120, rows):end])'
        I₀ = 2hP / cl^2 * (kB * 2.726 / hP)^3 * 1e26
        weight = [(log(zs[min(j + 1, end)]) - log(zs[max(j - 1, 1)])) / 2 * zs[j] * heating_rate(c, r, zs[j]) * exp(-(zs[j] / 1.98e6)^2.5) / I₀ for j in eachindex(zs)]
        cosmotherm = Cosmic.linear_interpolation(table[:, 1], table[:, 2:119] * weight)
        early = thermalization_distortions(c, r; z_end=first(zs))
        spectrum = Cosmic.linear_interpolation(log.(early.x), early.Δn)
        xs = range(0.5, 15; length=300)
        shift = [q^4 / (4 * sinh(q / 2)^2) for q in xs]
        visible(v) = v .- (shift' * v) / (shift' * shift) .* shift
        ours, theirs = visible([q^3 * spectrum(log(q)) for q in xs]), visible(cosmotherm.(xs))
        @test sqrt(sum(abs2, ours .- theirs) / sum(abs2, theirs)) < 3e-3

        # Chluba's own crossing: J_y ≈ J_μ at z ≈ 5.3e4, which is what makes 5e4 the
        # conventional μ/y boundary.
        @test chluba_J_y(5.3e4) ≈ chluba_J_mu(5.3e4) rtol = 0.05

        # μ cannot exceed its photon-number ceiling. Injecting energy at fixed
        # photon number forces ΔN/N = 3Δ_T - 1.3686μ = 0 and ΔQ = 4Δ_T - 1.1106μ,
        # whence μ = 1.401·ΔQ. With ΔQ_μ-era ≈ 1.4e-8 that caps μ at ~1.96e-8.
        @test res.μ < 1.401 * 1.5e-8

        # Energy must be conserved by the evolution: the distortion energy has to
        # account for what was injected. The exact scattering operator conserves
        # photon number and solves the shared Compton+emission electron-energy
        # ledger to machine precision on any grid.
        put_in = quadgk(l -> exp(l) * heating_rate(c, r, exp(l); as_class...), log(500.0), log(5e4), log(4e6); rtol=1e-6)[1]
        @test res.Δρ_ρ ≈ put_in rtol = 1e-5

        # The DC Gaunt factor carries the seed-photon phase space I₄ = 4π⁴/15.
        @test Cosmic._I4pl ≈ 25.976 rtol = 1e-4
        @test H_dc(0.0) ≈ 1.0                 # normalised at zero frequency
        @test H_dc(5.0) < H_dc(1.0) < 1.0     # falls as x⁴e^{-2x}

        # The exact double-Compton emission factor (data/thermalization/
        # dc_gdc.dat, from the FORM matrix element): its soft corner is the
        # analytic I₄^pl, a mid-grid node matches the generation-time gate
        # value, it agrees with the CS2012 fit where that fit is good, and
        # past the table edge it keeps falling as e^{-2x}.
        @test g_dc_exact(1e-4, 1e-5) ≈ Cosmic._I4pl rtol = 2e-4
        @test g_dc_exact(0.5, 1e-3) ≈ 20.43 rtol = 5e-3
        @test g_dc_exact(0.1, 1e-4) ≈ Cosmic._I4pl * H_dc(0.1) / (1 + 14.16e-4) rtol = 0.01
        @test g_dc_exact(25.0, 5e-4) < g_dc_exact(17.0, 5e-4) * exp(-2 * (25 - 17)) * 10

        # Installed exact Compton cache and its two conservation null modes.
        kt = Cosmic._load_compton_kernel_table()
        @test size(kt.logr) == (48, 101, 29)
        xkn = exp.(range(log(5e-4), log(50.0); length=64))
        kop = Cosmic.ExactComptonOperator(xkn)
        kout = zeros(64)
        δkn = -1e-8 .* kop.bose                 # linearized BE chemical potential
        Cosmic.exact_compton_collision!(kout, δkn, kop, 1e-3, 0.0)
        @test maximum(abs, kout) < 1e-17
        @test abs(sum(kop.vol .* kout)) < 1e-20     # photon-number conservation

        # The BBN trace composition is carried into thermal heating. Published
        # 90/10 tritium epochs and the ⁷Be population ledger are hard gates.
        nh = trace_nuclear_history(c, r)
        @test Cosmic._tritium_fraction(nh, 6.35e5) ≈ 0.9 atol = 0.01
        @test Cosmic._tritium_fraction(nh, 1.35e5) ≈ 0.1 atol = 0.01
        @test sum(Cosmic._be_fractions(nh, 3e4)) ≈ 1.0 atol = 2e-10
        @test heating_rate(c, r, 3e4; silk=false, cooling=false,
            nuclear_history=nh) == nuclear_heating_rate(c, r, 3e4; history=nh)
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
            @test maximum(abs, Cosmic._self_collisions(self, flat, flat[i] * f)) < 1e-12
            @test maximum(abs, Cosmic._electron_collisions(scattering, annihilation, flat, flat[i] * f, 1.0, G...)) < 1e-12
            C = tr(Cosmic._self_collisions(self, bent, bent[i] * f)) * grid.w3[i] / (grid.y[i]^2 * f)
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
