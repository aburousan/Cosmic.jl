# Vector perturbations and their CMB temperature, E and B spectra, in flat space.
#
# The metric carries the shear σ of the frame of cold dark matter, whose vorticity is zero (A. Lewis,
# astro-ph/0406096). For one mode along z the intensity is sinθ cosφ f(μ), and the polarization
# Q ∝ μ sinθ cosφ g(μ), U ∝ sinθ sinφ g(μ), because every scattering emits this pattern. The ordinary
# multipoles f_ℓ, g_ℓ of the two functions stream like those of scalar modes:
#
#     f' : 4κ̇ v in f₀ and (4kσ + 15κ̇ζ/2)/3 in f₁,     g' : κ̇ ζ in g₀,     ζ = π/10 + 3E₂/5,
#
# with the heat flux q = (f₀ + f₂)/3, the stress π = 2(f₁ + f₃)/5 and E₂ = g₀ + 5g₂/7 - 2g₄/7. Nothing is
# expanded in tight coupling. Vorticity is not generated at first order; the growing regular mode has photons and
# neutrinos rotating against each other. The state is laid out as for tensors, with (σ, v_b) in place of (h, h').

_vector_shear(L::TensorLayout) = L.ih
_vector_baryon(L::TensorLayout) = L.ihdot

@inline _vector_flux(u, i0) = (u[i0] + u[i0+2]) / 3
@inline _vector_stress(u, i0) = 2 * (u[i0+1] + u[i0+3]) / 5
@inline _vector_ζ(u, L) = _vector_stress(u, L.iF) / 10 +
                          3 * (u[L.iG] + 5u[L.iG+2] / 7 - 2u[L.iG+4] / 7) / 5

"8πG a² Σ ρ π, and 8πG a² Σ (ρ+p) v of everything, which the constraint sets to k²σ/2."
function _vector_stress_and_flux(u, L, G, mν, a, Ω, H0)
    K = 3H0^2 * a^2
    ργ, ρν = K * Ω.γ / a^4, K * Ω.ν / a^4
    stress = ργ * _vector_stress(u, L.iF) + ρν * _vector_stress(u, L.iN)
    flux = ργ * _vector_flux(u, L.iF) + ρν * _vector_flux(u, L.iN) + K * Ω.b / a^3 * u[_vector_baryon(L)]
    for (s, m) in enumerate(mν)
        g = _nu_grid(G, s)
        norm = K * m.Ω_rel / m.F_norm / a^4
        @inbounds for iq in 1:L.nq
            q, i0 = g.q[iq], _itν(L, s, iq, 0)
            w = norm * g.w[iq] * g.f0[iq] * q^3
            stress += w * q / sqrt(q^2 + (m.y1 * a)^2) * _vector_stress(u, i0)
            flux += w * _vector_flux(u, i0)
        end
    end
    stress, flux
end

function _vector_rhs!(du, u, p, x)
    bg, k, L, G, mν, tw = p
    a = exp(x)
    ℋ, κ̇ = bg.ℋ(x), bg.κ̇(x)
    H0 = Constants.H0_in_invMpc(bg.cosmo.h)
    σ, v = u[_vector_shear(L)], u[_vector_baryon(L)]
    ζ = _vector_ζ(u, L)

    hierarchy!(i0, lmax, rate, damp, shear) = begin
        du[i0] = -rate * u[i0+1] - damp * u[i0]
        _tower!(du, u, i0, 1:lmax-1, tw, rate, damp)
        _tower_top!(du, u, i0, lmax, tw, rate, 1 / bg.η(x), damp)
        du[i0+1] += k * σ * shear / 3
    end
    hierarchy!(L.iF, L.lmax_γ, k, κ̇, 4)
    hierarchy!(L.iG, L.lmax_γ, k, κ̇, 0)
    hierarchy!(L.iN, L.lmax_ν, k, zero(k), 4)
    du[L.iF] += 4κ̇ * v
    du[L.iF+1] += 5κ̇ * ζ / 2
    du[L.iG] += κ̇ * ζ
    for (s, m) in enumerate(mν), iq in 1:L.nq
        g = _nu_grid(G, s)
        q = g.q[iq]
        hierarchy!(_itν(L, s, iq, 0), L.lmax_m, k * q / sqrt(q^2 + (m.y1 * a)^2), zero(k), -g.dlnf0[iq])
    end

    stress, _ = _vector_stress_and_flux(u, L, G, mν, a, bg.Ω, H0)
    du[_vector_shear(L)] = -2ℋ * σ - stress / k
    du[_vector_baryon(L)] = -ℋ * v - bg.Ω.γ / (bg.Ω.b * a) * κ̇ * (4v / 3 - _vector_flux(u, L.iF))
    du ./= ℋ
    nothing
end

# Regular mode with σ = 1 at early times: photons and baryons rotate together against the neutrinos. The
# constraint gives the neutrino flux, so that no decaying mode enters.
function _vector_initial_conditions(bg, k, L, G, mν, x0)
    a, η = exp(x0), bg.η(x0)
    H0 = Constants.H0_in_invMpc(bg.cosmo.h)
    Ων = bg.Ω.ν + sum(m.Ω_rel for m in mν; init=0.0)
    Ων > 0 || throw(ArgumentError("the regular vector mode needs neutrinos"))
    Rν = Ων / (Ων + bg.Ω.γ)
    # matter against radiation: a = √Ω_r H₀η (1 + ω/4), as in CAMB
    ωm = (bg.Ω.b + bg.Ω.c) / sqrt(bg.Ω.γ + Ων) * H0 * η
    ωb = bg.Ω.b / sqrt(bg.Ω.γ + Ων) * H0 * η
    σ = 1 - 15ωm / (2 * (4Rν + 15))
    # the momentum of the photon-baryon fluid stays constant
    v = (4Rν + 5) / (4 * (1 - Rν)) / (1 + 3ωb / (4 * (1 - Rν)))
    K = 3H0^2 / a^2
    qν = (k^2 * σ / 2 - K * (4 / 3 * bg.Ω.γ + bg.Ω.b * a) * v) / (K * Ων)
    π_ν = -2k * η / (3Rν)

    u = zeros(typeof(bg.κ̇(x0) * bg.ℋ(x0) * qν), L.n)
    u[_vector_shear(L)], u[_vector_baryon(L)] = σ, v
    ζ = 4k * (v + σ) / (15 * bg.κ̇(x0))                    # tight coupling: π = 32k(v+σ)/45κ̇, ζ = E₂ + …
    u[L.iF], u[L.iF+1], u[L.iG] = 4v, 5 * (32 / 45) * k * (v + σ) / bg.κ̇(x0) / 2, ζ
    for (i0, f) in ((L.iN, 1.0), ((_itν(L, s, iq, 0), -_nu_grid(G, s).dlnf0[iq] / 4)
                                  for s in 1:L.nmν for iq in 1:L.nq)...)
        u[i0], u[i0+1] = 3qν * f, 5π_ν / 2 * f
    end
    u
end

"""
    solve_vector_perturbations(c, bg, k; ...)

Evolve the regular vector mode of wavenumber `k` (1/Mpc) from σ = 1 to today, with photons, baryons, massless and
massive neutrinos, in flat space. The result is used by [`vector_cmb_spectra`](@ref).
"""
function solve_vector_perturbations(c::Cosmology, bg::BackgroundCache, k::Real;
    lmax_γ=35, lmax_ν=30, lmax_m=16, nq=10, reltol=1e-8, abstol=1e-11, saveat=nothing, stiff_ratio=30.0)

    iszero(spatial_curvature_K(c)) || throw(ArgumentError("vector modes are for flat space only"))
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    G = _massive_ν_grids(mν, nq)
    L = TensorLayout(lmax_γ, lmax_ν; lmax_m, nq, nmν=length(mν), m=1)
    k = float(k)
    x0 = _tensor_start(bg, k)
    tw = _tower_coefficients(zero(k), k, max(lmax_γ, lmax_ν, lmax_m))
    u0 = _vector_initial_conditions(bg, k, L, G, mν, x0)
    prob = ODEProblem(ODEFunction(_vector_rhs!; jac=_hierarchy_jacobian(L, _vector_rhs!)), u0, (x0, 0.0),
        (bg, k, L, G, mν, tw))
    stiff(integ) = bg.κ̇(integ.t) > stiff_ratio * max(k, bg.ℋ(integ.t))
    alg = CompositeAlgorithm((KenCarp4(linsolve=ChainSolver(L, 4)), DP8()), integ -> stiff(integ) ? 1 : 2)
    keep = saveat === nothing ? (;) : (; saveat, dense=false, save_everystep=false)
    sol = solve(prob, alg; reltol, abstol, maxiters=10^7,
        internalnorm=_mode_norm(bg, k, zero(k), stiff_ratio), keep...)
    _finished(sol, "vector perturbations at k = $k")
    (; k, sol, L, G, mν, x_start=x0)
end

"""
Transfer functions of one mode at the multipoles of the table `B`, from ∫dη [S₁ j/x + S₂ (j/x)′],
∫dη S_P (j′/x + j/x²) and -∫dη S_P j/x.
"""
function _project_vector(S₁, S₂, S_P, η, k, B, η0)
    R = typeof(S₁[1] * k * η0)
    nℓ, nx, dx = length(B.ℓs), size(B.j, 2), B.dx
    T, E, M = zeros(R, nℓ), zeros(R, nℓ), zeros(R, nℓ)
    w = _trapezoid_weights(η)
    near = zeros(typeof(k * η0), B.ℓs[end] + 2 > 20 ? 20 : B.ℓs[end] + 3)
    @inbounds for i in eachindex(η)
        x = k * (η0 - η[i])
        s₁, s₂, p = w[i] * S₁[i], w[i] * S₂[i], w[i] * S_P[i]
        if x < 1e-3
            # j₂ = x²/15: j/x vanishes, j′/x = 2/15 and j/x² = 1/15
            B.ℓs[1] == 2 && (T[1] += (s₁ * x + s₂) / 15; E[1] += p / 5; M[1] -= p * x / 15)
            continue
        end
        a0, a1 = s₁ / x - s₂ / x^2, s₂ / x
        e0, e1 = p / x^2, p / x
        if x < 1
            _spherical_bessels!(near, x)
            for l in 1:nℓ
                ℓ = B.ℓs[l]
                ℓ + 2 > length(near) && break
                j = near[ℓ+1]
                jp = ℓ / x * j - near[ℓ+2]
                T[l] += a0 * j + a1 * jp
                E[l] += e0 * j + e1 * jp
                M[l] -= e1 * j
            end
            continue
        end
        t = x / dx
        n = floor(Int, t) + 1
        n >= nx && continue
        w0, w1, d0, d1 = _hermite(t - (n - 1))
        d0, d1 = dx * d0, dx * d1
        @simd ivdep for l in 1:searchsortedlast(B.ℓs, _bessel_reach(_value(x)))
            j = w0 * B.j[l, n] + w1 * B.j[l, n+1] + d0 * B.jp[l, n] + d1 * B.jp[l, n+1]
            jp = w0 * B.jp[l, n] + w1 * B.jp[l, n+1] + d0 * B.jpp[l, n] + d1 * B.jpp[l, n+1]
            T[l] += a0 * j + a1 * jp
            E[l] += e0 * j + e1 * jp
            M[l] -= e1 * j
        end
    end
    T, E, M
end

"""
    vector_cmb_spectra(c, rec; A_v = 1e-10, n_v = 0, lmax = 300, ...) -> TensorCMBSpectra

CMB spectra of primordial vector modes in flat space: raw C_ℓ in μK², TT, EE, BB and TE. The initial shear has the power
`A_v (k/k_pivot)^n_v` per ln k, both helicities together, in the regular mode where photons and neutrinos rotate
against each other. Inflation does not produce it; other vorticity decays before it can be seen.
"""
function vector_cmb_spectra(c::Cosmology, rec::RecombinationSolution; A_v=1e-10, n_v=0.0, lmax=300, nk=nothing,
    kmax=nothing, ℓs=nothing, lmax_γ=35, lmax_ν=30, lmax_m=16, nq=10, refine_η=1.0, reltol=1e-8)

    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    kmax = _value(something(kmax, max(4lmax / _value(η0), 0.1)))
    ks, _, dk = _mode_grid(spatial_curvature_K(c), 1, η0, nk, kmax)
    ℓlist = ℓs === nothing ? _default_ℓs(lmax) : sort(collect(Int.(ℓs)))
    B = TensorBesselTable(ℓlist, 1.02 * kmax * _value(η0))
    ΔT = zeros(typeof(η0 * bg.κ̇(0.0)), length(ℓlist), length(ks))
    ΔE, ΔB = similar(ΔT), similar(ΔT)
    xs = _tensor_time_grid(bg, kmax, refine_η)
    η = [bg.η(x) * one(bg.κ̇(x)) for x in xs]
    e⁻κ = [exp(-optical_depth(rec, redshift(exp(x)))) for x in xs]
    g = [bg.κ̇(x) for x in xs] .* e⁻κ
    _with_serial_blas() do
        Threads.@threads :greedy for j in reverse(eachindex(ks))
            k = ks[j]
            p = solve_vector_perturbations(c, bg, k; lmax_γ, lmax_ν, lmax_m, nq, reltol, saveat=xs)
            u = [p.sol(x) for x in xs]
            v, σ = getindex.(u, _vector_baryon(p.L)), getindex.(u, _vector_shear(p.L))
            S_P = [15 / 2 * g[i] * _vector_ζ(u[i], p.L) for i in eachindex(u)]
            ΔT[:, j], ΔE[:, j], ΔB[:, j] =
                _project_vector(4 .* g .* v, 4k .* e⁻κ .* σ .+ S_P, S_P, η, k, B, η0)
        end
    end
    # ∑ over both helicities; 4 for the temperature in units of the intensity
    w = [π / 8 * A_v * (k / c.k_pivot)^n_v / k for k in ks] .* dk .* (c.Tcmb * 1e6)^2
    t = [float(ℓ * (ℓ + 1)) for ℓ in ℓlist]
    TensorCMBSpectra(ℓlist, t .* _k_integral(w, ΔT, ΔT), (t .- 2) .* _k_integral(w, ΔE, ΔE),
        (t .- 2) .* _k_integral(w, ΔB, ΔB), sqrt.(t .* (t .- 2)) .* _k_integral(w, ΔT, ΔE))
end
