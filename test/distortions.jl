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

FULL_TESTS && @testset "distortions over the sky" begin
    C = Cosmic
    world(c) = (r = recombination(c); (c, r, BackgroundCache(c, r)))
    c, r, bg = standard = world(cosmology())
    sight = range(log(C._SOURCE_A_MIN), 0.0; length=1500)
    function prepare(heat; nx=128, z_start=4e6, sources=(;), in=standard)
        c, r, bg = in
        xs = vcat(range(-log1p(z_start), first(sight); length=301)[1:end-1], sight)
        grid = C.thermalization_grid(c, r; nx)
        n = searchsortedlast(xs, -log1p(100.0))
        xs, C._mean_distortion(c, r, bg, grid, xs[1:n]; sources, heat), C._reading(grid)
    end
    mode(k, xs, (c, r, bg)=standard) = solve_perturbations(c, bg, k; lmax_γ=35, lmax_ν=32, a_start=exp(xs[1]))

    # A wave longer than the horizon only puts a region ahead in time, whatever heats it: F₀ = (D Δn - S) δ_b/3
    decay(z) = 2e-13 * z / 1e4 / (1 + (z / 1e5)^2)
    # dark matter that is disappearing at that time keeps the same clock
    short = world(cosmology(Ω_dcdm_ini=1e-3, Γ_dcdm=5e7))
    for (heat, place) in ((z -> 0.0, standard), (decay, standard), (decay, short))
        c, r, bg = place
        xs, m, read = prepare(heat; in=place)
        i = searchsortedlast(xs, -log1p(4000.0))
        p = mode(2e-5, xs, place)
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
    # so much energy that the electrons leave the table of the kernel
    @test_throws ArgumentError large_distortion(c, r; heat=pulse(0.9, 1e5), z_start=2e5, z_end=2e4, standard=false, nx=128)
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
