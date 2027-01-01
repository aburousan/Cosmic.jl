# Vector perturbations and their CMB temperature, E and B spectra, in flat and curved space.
#
# The metric carries the shear σ of the frame of cold dark matter, whose vorticity is zero (A. Lewis,
# astro-ph/0406096). Photons and neutrinos follow the total-angular-momentum hierarchies with m = 1 of Hu, Seljak, White &
# Zaldarriaga (astro-ph/9709066), with q² = k² + 2K. With Θ_ℓ their multipoles the state holds F_ℓ = 4Θ_ℓ/(2ℓ+1), and the
# same for E and B:
#
#     F₁' = … + (4/3)κ̇ v,     F₂' = … + (4/5)(κ̇P + k s₂σ/√3),     E₂' = … - (4/5)√6 κ̇P,     P = (Θ₂ - √6 E₂)/10,
#
# s₂² = 1 - 2K/k². The synchronous shear of their paper is σ = -h_V'/k, for which
#
#     σ' + 2ℋσ = -8πG a² Σ pπ/k,     (k² - 2K)σ/2 = 8πG a² Σ (ρ+p) v,     pπ = (2/√3) ρF₂/s₂.
#
# (Their synchronous Einstein equation, unlike the Newtonian one, has a wrong sign and a factor 1/k² too much: the constraint
# is preserved only by the equation above.) Nothing is
# expanded in tight coupling. Vorticity is not generated at first order; the growing regular mode has photons and
# neutrinos rotating against each other. The state is laid out as for tensors, with (σ, v_b) in place of (h, h').

_vector_shear(L::TensorLayout) = L.ih
_vector_baryon(L::TensorLayout) = L.ihdot

"P = (Θ₂ - √6 E₂)/10"
@inline _vector_P(u, L) = (u[L.iF+2] - sqrt(6) * u[L.iG+2]) / 8

"8πG a² Σ pπ, and 8πG a² Σ (ρ+p) v of everything, which the constraint sets to (k²-2K)σ/2."
function _vector_stress_and_flux(u, L, G, mν, a, Ω, H0, s2)
    K = 3H0^2 * a^2
    ργ, ρν = K * Ω.γ / a^4, K * Ω.ν / a^4
    stress = ργ * u[L.iF+2] + ρν * u[L.iN+2]
    flux = ργ * u[L.iF+1] + ρν * u[L.iN+1] + K * Ω.b / a^3 * u[_vector_baryon(L)]
    for (s, m) in enumerate(mν)
        g = _nu_grid(G, s)
        norm = K * m.Ω_rel / m.F_norm / a^4
        @inbounds for iq in 1:L.nq
            q, i0 = g.q[iq], _itν(L, s, iq, 0)
            w = norm * g.w[iq] * g.f0[iq] * q^3
            stress += w * q / sqrt(q^2 + (m.y1 * a)^2) * u[i0+2]
            flux += w * u[i0+1]
        end
    end
    2 / (sqrt(3) * s2) * stress, flux
end

function _vector_rhs!(du, u, p, x; rotate=true)
    bg, k, K, L, G, mν, tw, te = p
    a = exp(x)
    ℋ, κ̇ = bg.ℋ(x), bg.κ̇(x)
    H0 = Constants.H0_in_invMpc(bg.cosmo.h)
    σ, v = u[_vector_shear(L)], u[_vector_baryon(L)]
    s2 = _curvature_streaming(K, k, 2, 1)
    P = _vector_P(u, L)
    drive = 4 / (5 * sqrt(3)) * k * s2 * σ
    drain = k * _curvature_cot_closure(K, k, bg.η(x))

    hierarchy!(i0, lmin, lmax, tw, rate, damp) = begin
        du[i0+lmin] = -rate * tw.up[lmin+1] * u[i0+lmin+1] - damp * u[i0+lmin]
        _tower!(du, u, i0, lmin+1:lmax-1, tw, rate, damp)
        _tower_top!(du, u, i0, lmax, tw, rate, drain, damp)
    end
    hierarchy!(L.iF, 1, L.lmax_γ, tw, k, κ̇)
    hierarchy!(L.iN, 1, L.lmax_ν, tw, k, zero(k))
    # E and B start at ℓ = 2; their places for ℓ = 1 stay empty
    for i0 in (L.iG, L.iB)
        du[i0+1] = zero(du[1])
        hierarchy!(i0, 2, L.lmax_γ, te, k, κ̇)
    end
    rotate && _rotate_polarization!(du, u, L, k * _curvature_streaming(K, k, 0, 1))
    du[L.iF+1] += 4κ̇ * v / 3
    du[L.iF+2] += drive + 4κ̇ * P / 5
    du[L.iG+2] -= 4sqrt(6) * κ̇ * P / 5
    du[L.iN+2] += drive
    for (s, m) in enumerate(mν), iq in 1:L.nq
        g = _nu_grid(G, s)
        q, i0 = g.q[iq], _itν(L, s, iq, 0)
        hierarchy!(i0, 1, L.lmax_m, tw, k * q / sqrt(q^2 + (m.y1 * a)^2), zero(k))
        du[i0+2] -= drive * g.dlnf0[iq] / 4
    end

    stress, _ = _vector_stress_and_flux(u, L, G, mν, a, bg.Ω, H0, s2)
    du[_vector_shear(L)] = -2ℋ * σ - stress / k
    du[_vector_baryon(L)] = -ℋ * v - bg.Ω.γ / (bg.Ω.b * a) * κ̇ * (4v / 3 - u[L.iF+1])
    du ./= ℋ
    nothing
end

# Regular mode with σ = 1 at early times: photons and baryons rotate together against the neutrinos. The
# constraint gives the neutrino flux, so that no decaying mode enters.
function _vector_initial_conditions(bg, k, K, L, G, mν, x0)
    a, η = exp(x0), bg.η(x0)
    H0 = Constants.H0_in_invMpc(bg.cosmo.h)
    Ων = bg.Ω.ν + sum(m.Ω_rel for m in mν if !_is_warm(m) && m.y1 * a < 0.1; init=0.0)
    Ων > 0 || throw(ArgumentError("the regular vector mode needs neutrinos"))
    Rν = Ων / (Ων + bg.Ω.γ)
    s2 = _curvature_streaming(K, k, 2, 1)
    # matter against radiation: a = √Ω_r H₀η (1 + ω/4), as in CAMB
    ωm = (bg.Ω.b + bg.Ω.c) / sqrt(bg.Ω.γ + Ων) * H0 * η
    ωb = bg.Ω.b / sqrt(bg.Ω.γ + Ων) * H0 * η
    σ = 1 - 15ωm / (2 * (4Rν + 15))
    # the momentum of the photon-baryon fluid stays constant
    v = (4Rν + 5) / (4 * (1 - Rν)) / (1 + 3ωb / (4 * (1 - Rν)))
    G8 = 3H0^2 / a^2
    F1ν = ((k^2 - 2K) * σ / 2 - G8 * (4 / 3 * bg.Ω.γ + bg.Ω.b * a) * v) / (G8 * Ων)
    F2ν = -k * s2 * η / (sqrt(3) * Rν)

    u = zeros(typeof(bg.κ̇(x0) * bg.ℋ(x0) * F1ν * s2), L.n)
    u[_vector_shear(L)], u[_vector_baryon(L)] = σ, v
    # tight coupling: Θ₂ = 4P, E₂ = -√6P
    F2 = 16 / (15 * sqrt(3)) * k * s2 * (v + σ) / bg.κ̇(x0)
    u[L.iF+1], u[L.iF+2], u[L.iG+2] = 4v / 3, F2, -sqrt(6) / 4 * F2
    for (i0, f) in ((L.iN, 1.0), ((_itν(L, s, iq, 0), -_nu_grid(G, s).dlnf0[iq] / 4)
                                  for s in 1:L.nmν for iq in 1:L.nq)...)
        u[i0+1], u[i0+2] = F1ν * f, F2ν * f
    end
    u
end

"""
    solve_vector_perturbations(c, bg, k; ...)

Evolve the regular vector mode of wavenumber `k` (1/Mpc) from σ = 1 to today, with photons, baryons, massless and
massive neutrinos, in flat or curved space. The result is used by [`vector_cmb_spectra`](@ref).
"""
function solve_vector_perturbations(c::Cosmology, bg::BackgroundCache, k::Real;
    lmax_γ=35, lmax_ν=30, lmax_m=16, nq=10, reltol=1e-8, abstol=1e-11, saveat=nothing, stiff_ratio=30.0)

    _check_range("k", k, 0, Inf; open=true, hint="in 1/Mpc")
    _check_cache(c, bg)
    _dcdm_params(c) === nothing && bg.rec.dm === nothing || throw(ArgumentError(
        "vector modes are for stable dark matter that does not scatter"))
    mν = Tuple(get_all_species(c, MassiveNeutrinos))
    G = _massive_ν_grids(mν, nq)
    L = TensorLayout(lmax_γ, lmax_ν; lmax_m, nq, nmν=length(mν), m=1)
    k, K = float(k), spatial_curvature_K(c)
    k^2 > 2abs(K) || throw(ArgumentError(K >= 0 ?
        "a vector mode with k² ≤ 2K has no multipole above the dipole" :
        "an open-space vector mode in the continuum requires k² > -2K"))
    x0 = _tensor_start(bg, k)
    tw = _tower_coefficients(K, k, max(lmax_γ, lmax_ν, lmax_m), 1)
    te = _tower_coefficients(K, k, lmax_γ, 1, 2)
    u0 = _vector_initial_conditions(bg, k, K, L, G, mν, x0)
    jac = _hierarchy_jacobian(L, (du, u, p, x) -> _vector_rhs!(du, u, p, x; rotate=false))
    prob = ODEProblem(ODEFunction(_vector_rhs!; jac), u0, (x0, 0.0), (bg, k, K, L, G, mν, tw, te))
    stiff(integ) = bg.κ̇(integ.t) > stiff_ratio * max(k, bg.ℋ(integ.t))
    alg = CompositeAlgorithm((KenCarp4(linsolve=ChainSolver(L, 2)), DP8()), integ -> stiff(integ) ? 1 : 2)
    keep = saveat === nothing ? (;) : (; saveat, dense=false, save_everystep=false)
    sol = solve(prob, alg; reltol, abstol, maxiters=10^7,
        internalnorm=_mode_norm(bg, k, K, stiff_ratio), keep...)
    _finished(sol, "vector perturbations at k = $k")
    (; k, sol, L, G, mν, x_start=x0)
end

"Conformal time, e^{-κ} and κ̇e^{-κ} at the times x = ln a."
function _vector_times(bg, xs)
    e⁻κ = [exp(-optical_depth(bg.rec, redshift(exp(x)))) for x in xs]
    (; xs, η=[bg.η(x) * one(bg.κ̇(x)) for x in xs], e⁻κ, g=[bg.κ̇(x) for x in xs] .* e⁻κ)
end

"Line-of-sight sources of one mode: the Doppler term 4κ̇v, the shear 4kσ and the scattered light 4√3κ̇P, damped."
function _vector_sources(p, t)
    u = [p.sol(x) for x in t.xs]
    v, σ = getindex.(u, _vector_baryon(p.L)), getindex.(u, _vector_shear(p.L))
    4 .* t.g .* v, 4p.k .* t.e⁻κ .* σ, [4sqrt(3) * t.g[i] * _vector_P(u[i], p.L) for i in eachindex(u)]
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
The same in curved space, from ∫dη [S₁ Φ/(N₁S) + (S₂/k + S_P/N₂)(Φ/S)′/N₁], ∫dη S_P (cot_K Φ + Φ′)/(N₁N₂S) and -∫dη S_P qΦ/(N₁N₂S) with
S = S_K(χ), N₁² = k² + K, N₂² = k² - 2K (astro-ph/9709066, appendix on radial functions). S₂ holds the shear alone here.
"""
function _project_vector_curved(S₁, S₂, S_P, η, K, k, q, ℓs, η0)
    R = typeof(S₁[1] * k * η0 * K)
    T, E, M = zeros(R, length(ℓs)), zeros(R, length(ℓs)), zeros(R, length(ℓs))
    N1, N2 = sqrt(k^2 + K), sqrt(k^2 - 2K)
    χ = [max(η0 - t, 1e-5 / q) for t in η]
    w = _trapezoid_weights(η)
    cot = [_cotK(K, x) for x in χ]
    over = [w[i] / _sinK(K, χ[i]) for i in eachindex(χ)]
    slope = [over[i] * (S₂[i] / k + S_P[i] / N2) / N1 for i in eachindex(χ)]
    t0 = [over[i] * S₁[i] / N1 - slope[i] * cot[i] for i in eachindex(χ)]
    e1 = [over[i] * S_P[i] / (N1 * N2) for i in eachindex(χ)]
    _sweep_radials!(K, q, ℓs, χ) do j, ℓ, r, nodes, Φ, Φ₋
        x = y = z = zero(R)
        @inbounds @simd for m in eachindex(nodes)
            i = nodes[m]
            dΦ = r * Φ₋[m] - (ℓ + 1) * cot[i] * Φ[m]
            x += t0[i] * Φ[m] + slope[i] * dΦ
            y += e1[i] * (cot[i] * Φ[m] + dΦ)
            z -= e1[i] * q * Φ[m]
        end
        T[j], E[j], M[j] = x, y, z
    end
    T, E, M
end

"""
    vector_cmb_spectra(c, rec; A_v = 1e-10, n_v = 0, lmax = 300, ...) -> TensorCMBSpectra

CMB spectra of primordial vector modes: raw C_ℓ in μK², TT, EE, BB and TE. The initial shear at any point has the variance
`A_v (k/k_pivot)^n_v` per ln k, both helicities together, in the regular mode where photons and neutrinos rotate
against each other. Inflation does not produce it; other vorticity decays before it can be seen.
"""
function vector_cmb_spectra(c::Cosmology, rec::RecombinationSolution; A_v=1e-10, n_v=0.0, lmax=300, nk=nothing,
    kmax=nothing, ℓs=nothing, lmax_γ=35, lmax_ν=30, lmax_m=16, nq=10, refine_η=1.0, reltol=1e-8)

    A_v >= 0 || throw(ArgumentError("the amplitude A_v must be zero or positive"))
    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    kmax = _value(something(kmax, max(4lmax / _value(η0), 0.1)))
    K = spatial_curvature_K(c)
    ks, qs, dk = _mode_grid(K, 2, η0, nk, kmax)
    ℓlist = _multipoles(ℓs, lmax)
    _check_reach(kmax, η0, ℓlist)
    B = iszero(K) ? TensorBesselTable(ℓlist, 1.02 * kmax * _value(η0)) : nothing
    ΔT = zeros(typeof(η0 * bg.κ̇(0.0) * K), length(ℓlist), length(ks))
    ΔE, ΔB = similar(ΔT), similar(ΔT)
    xs = _tensor_time_grid(bg, kmax, refine_η)
    times = _vector_times(bg, xs)
    _with_serial_blas() do
        Threads.@threads :greedy for j in reverse(eachindex(ks))
            k = ks[j]
            p = solve_vector_perturbations(c, bg, k; lmax_γ, lmax_ν, lmax_m, nq, reltol, saveat=xs)
            S₁, S₂, S_P = _vector_sources(p, times)
            ΔT[:, j], ΔE[:, j], ΔB[:, j] = iszero(K) ? _project_vector(S₁, S₂ .+ S_P, S_P, times.η, k, B, η0) :
                                           _project_vector_curved(S₁, S₂, S_P, times.η, K, k, qs[j], ℓlist, η0)
        end
    end
    # ∑ over both helicities; 4 for the temperature in units of the intensity
    w = [π / 8 * A_v * (k / c.k_pivot)^n_v / k for k in ks] .* dk .* (c.Tcmb * 1e6)^2
    t = [float(ℓ * (ℓ + 1)) for ℓ in ℓlist]
    TensorCMBSpectra(ℓlist, t .* _k_integral(w, ΔT, ΔT), (t .- 2) .* _k_integral(w, ΔE, ΔE),
        (t .- 2) .* _k_integral(w, ΔB, ΔB), sqrt.(t .* (t .- 2)) .* _k_integral(w, ΔT, ΔE))
end
