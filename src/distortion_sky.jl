# Distortions of the CMB spectrum that differ from place to place on the sky.
#
# The occupation is n = n_Pl(x) + Δn̄(x, η) + G Θ + F, with the mean distortion Δn̄, the usual temperature perturbation Θ (G = -∂n_Pl/∂ln x) and F,
# which is first order both in the perturbations and in the distortion. With D = -∂/∂ln x, S = Δn̄′, θ_b = k v and conformal time,
#   F_ℓ′ = streaming - κ̇ F_ℓ + δ_ℓ0 [κ̇ F₀ + Φ′ DΔn̄ + Ψ S + R] + δ_ℓ1 [(kΨ + κ̇ v) DΔn̄ + v (D - 1) S]/3 + δ_ℓ2 κ̇ Π/10,
# and the same E tower as for Θ. R is the change of S from place to place: of F itself, of the temperature, of the densities and of the heat. A region hotter
# by Θ₀ does what the mean plasma does at that temperature, on a frequency scale stretched by 1 + Θ₀, which gives R exactly to this order.
# The energy that Compton scattering moves in the anisotropic part of F, of order kT/m_e per scattering against one, is left out.

using LinearAlgebra: I, lu!

"The mean distortion at the nodes `xs` (ln a), and how its rate of change S (per ln a) reacts to what differs from place to place."
struct _MeanDistortion
    A::Vector{Matrix{Float64}}      # ∂S/∂Δn
    Δn::Matrix{Float64}             # all of these [frequency, node]
    DΔn::Matrix{Float64}
    S::Matrix{Float64}
    DS::Matrix{Float64}             # (D - 1) S
    hot::Matrix{Float64}            # ∂S for Θ₀
    electrons::Matrix{Float64}      # ∂S for δ ln n_e
    ions::Matrix{Float64}           # ∂S for δ_b through the ions that make bremsstrahlung
    later::Matrix{Float64}          # ∂S for a clock that is ahead, for heat that follows it: ∂(heat per conformal time at fixed a)/∂ln a
    silk::Matrix{Float64}           # the parts of S from the damping of sound waves,
    cooling::Matrix{Float64}        # from the baryons, which cool faster than the light,
    decay::Matrix{Float64}          # from what goes with the density of dark matter
    annihilation::Matrix{Float64}   # and with its square
end

"Coefficients of the two-step implicit rule of second order for steps h (new) and g (old): c₀uₙ₊₁ = c₁uₙ - c₂uₙ₋₁ + h f."
_two_step(h, g) = (r = h / g; ((1 + 2r) / (1 + r), 1 + r, r^2 / (1 + r)))

"Heat per dz in units of the photon energy, by the way in which it differs from place to place."
function _sorted_heat(c, rec, sources, heat)
    on(key) = get(sources, key, true)
    loading, inj = get(sources, :baryon_loading, true), rec.injection
    history = on(:nuclear) ? get(() -> trace_nuclear_history(c, rec), sources, :nuclear_history) : nothing
    none = z -> 0.0
    injected(keep) = on(:injection) && _has_injection(keep) ? z -> injection_heating_rate(c, rec, z, keep) : none
    (silk=on(:silk) ? z -> silk_heating_rate(c, rec, z; baryon_loading=loading) : none,
        nuclear=on(:nuclear) ? z -> nuclear_heating_rate(c, rec, z; history) : none,
        cooling=on(:cooling) ? z -> adiabatic_cooling_rate(c, rec, z) : none,
        decay=(f = injected(Injection(; inj.Γ_dec, inj.f_dec, inj.f_eff)); z -> f(z) + heat(z)),
        annihilation=injected(Injection(; inj.p_ann, inj.f_halo, inj.z_halo, inj.f_eff)))
end

function _mean_distortion(c, rec, bg, grid, xs; sources, heat)
    x, nx, n = grid.x, length(grid.x), length(xs)
    op, em, dlnx = ExactComptonOperator(x), _EmissionOp(x), step(range(grid.lnx[1], grid.lnx[end]; length=nx))
    npl = 1 ./ expm1.(x)
    E = dot(op.eweight, npl)
    D(y) = -_slope(y, dlnx)
    # per ln a
    nodes = range(xs[1] - 0.01, xs[end] + 0.01; length=600)
    q = map(f -> _smooth_table(nodes, [exp(-y) * f(exp(-y) - 1) for y in nodes]), _sorted_heat(c, rec, sources, heat))
    clock(y) = q.silk(y) + q.nuclear(y) + q.decay(y) + q.annihilation(y)
    rate(y) = clock(y) + q.cooling(y)
    # matrix of the collisions per scattering and the spectrum of one unit of heat
    J, energy = zeros(nx, nx), zeros(nx)
    function collisions(θ, T, ions)
        K = [(4 * _α_fs / 3π) * θ^2 * g_dc_exact(y, θ) + _K_bremsstrahlung(ions, θ, T, y) for y in x]
        make = K .* em.src_sh
        _exact_collision_emission_jacobian!(J, energy, op, θ, make, K .* em.snk_sh)
        t = make .- op.Ctemp
        copy(J), t .* (E / dot(op.eweight, t))
    end
    m = _MeanDistortion(Matrix{Float64}[], ntuple(_ -> zeros(nx, n), 12)...)
    plasma(y) = (z = exp(-y) - 1; (_theta_gamma(c, z), c.Tcmb * (1 + z), _ion_densities(c, rec, z), bg.κ̇(y) / bg.ℋ(y)))
    H = zeros(nx, n)
    for (i, y) in enumerate(xs)
        θ, T, ions, depth = plasma(y)
        C, h = collisions(θ, T, ions)
        A = depth .* C
        push!(m.A, A)
        if i > 1
            c0, c1, c2 = i == 2 ? (1.0, 1.0, 0.0) : _two_step(xs[i] - xs[i-1], xs[i-1] - xs[i-2])
            s = xs[i] - xs[i-1]
            old = c1 .* view(m.Δn, :, i - 1)
            i > 2 && (old .-= c2 .* view(m.Δn, :, i - 2))
            m.Δn[:, i] .= (c0 * I - s .* A) \ (old .+ (s * rate(y)) .* h)
        end
        H[:, i] .= h
        m.electrons[:, i] .= A * view(m.Δn, :, i)
        m.S[:, i] .= view(m.electrons, :, i) .+ rate(y) .* h
    end
    # A blackbody at another temperature is no distortion, and the light that is now at T₀ was colder before it was heated. So the spectrum is compared with a
    # blackbody at the temperature it ends with. All rates below are the same for both choices.
    G = @. x * exp(x) / expm1(x)^2
    shift = distortion_from_spectrum(grid, m.Δn[:, n]).g
    ε = 1e-3
    slope(f, y) = (f(y + 5e-3) - f(y - 5e-3)) / 1e-2
    for (i, y) in enumerate(xs)
        θ, T, ions, depth = plasma(y)
        Δn, S, h = m.Δn[:, i], m.S[:, i], H[:, i]
        response(a, b) = (depth .* ((a[1] .- b[1]) * Δn) .+ rate(y) .* (a[2] .- b[2])) ./ 2ε
        hot = response(collisions(θ * (1 + ε), T * (1 + ε), ions), collisions(θ * (1 - ε), T * (1 - ε), ions))
        # in a region denser by δ_b = ε the ions are those of a time earlier by ε/3
        early, late = (_ion_densities(c, rec, exp(-y - s * ε / 3) - 1) for s in (-1, 1))
        m.ions[:, i] .= response(collisions(θ, T, early), collisions(θ, T, late))
        m.Δn[:, i] .-= shift .* G
        m.DΔn[:, i] .= D(m.Δn[:, i])
        m.DS[:, i] .= D(S) .- S
        m.hot[:, i] .= hot .+ D(S) .- m.A[i] * m.DΔn[:, i]
        m.later[:, i] .= h .* (slope(clock, y) + (slope(log ∘ bg.ℋ, y) - 1) * clock(y))
        m.silk[:, i] .= h .* q.silk(y)
        m.cooling[:, i] .= h .* q.cooling(y)
        m.decay[:, i] .= h .* q.decay(y)
        m.annihilation[:, i] .= h .* q.annihilation(y)
    end
    m
end

"The linear reading of μ and y from a spectrum on the grid, as rows."
function _reading(grid)
    unit(i) = (e = zeros(length(grid.x)); e[i] = 1.0; d = distortion_from_spectrum(grid, e); [d.μ, d.y])
    reduce(hcat, unit.(eachindex(grid.x)))
end

"""
The sources of μ and y along the line of sight for one mode, at the last `length(ηs)` nodes. The last column is the temperature, followed by the same equations
as a check. `first_read` is the node from which on the spectrum no longer changes and only its reading is followed.
"""
function _distortion_sources(c, bg, p, xs, m::_MeanDistortion, read, first_read, n_out; f_NL, lmax)
    k, nx, rec = p.k, size(m.S, 1), bg.rec
    metric, L = _metric_evaluator(p), _layout(p)
    n, E2 = 2lmax, lmax + 2                # intensity 0:lmax at 1:lmax+1, polarization 2:lmax behind it
    ti, te = _tower_coefficients(0.0, k, lmax), _tower_coefficients(0.0, k, lmax, 0, 2)
    M = zeros(n, n)
    U, U1 = zeros(nx + 1, n), zeros(nx + 1, n)
    wide(R) = vcat(hcat(R, zeros(2)), [zeros(1, size(R, 2)) 1.0])
    late, dcdm = false, _dcdm_params(c)
    out = zeros(3, n_out, 3)               # monopole, dipole and g Π by reading and node
    u = zeros(L.n)
    for (i, x) in enumerate(xs)
        if !late && i == first_read
            U, U1, late = wide(read) * U, wide(read) * U1, true
        end
        a, ℋ_, κ̇, η = exp(x), bg.ℋ(x), bg.κ̇(x), bg.η(x)
        p.sol(u, x)
        φ, ψ, φ̇ = metric(u, x)
        δ_b, v, Θ0, δ_c = u[3], u[4] / k, u[L.iγ] / 4, u[1]
        # what decays, beyond the decay that the clock of the region already counts
        δ_d = L.has_dcdm ? u[L.idc] - a * dcdm.Γ / (3ℋ_) * δ_b : δ_c
        # the electrons follow the clock of the baryons
        ionized(y) = log(n_e(rec, exp(-y) - 1)) + 3y
        δ_e = δ_b * (1 - (ionized(x + 1e-3) - ionized(x - 1e-3)) / 6e-3)
        mono, dip = zeros(size(U, 1)), zeros(size(U, 1))
        j = min(i, size(m.S, 2))
        # per ln a
        at(A) = late ? read * view(A, :, j) : A[:, j]
        DΔ, S = at(m.DΔn), at(m.S)
        active = i <= size(m.S, 2)
        mono[1:end-1] .= (φ̇ / ℋ_) .* DΔ
        mono[end] = φ̇ / ℋ_
        dip[1:end-1] .= ((k * ψ + κ̇ * v) / ℋ_) .* DΔ
        dip[end] = (k * ψ + κ̇ * v) / ℋ_
        if active
            late_light = 4Θ0 - 4 / 3 * δ_b     # zero while all species share one clock, as is δ_c - δ_b
            mono[1:end-1] .+= ψ .* S .+ Θ0 .* at(m.hot) .+ δ_e .* at(m.electrons) .+ δ_b .* at(m.ions) .- (δ_b / 3) .* at(m.later) .+
                              # modes are normalized to ζ = -1, and the small waves have the power 1 + (12/5) f_NL ζ
                              (-12 / 5 * f_NL) .* at(m.silk) .+ (δ_d - δ_b - late_light) .* at(m.decay) .+
                              (2 * (δ_c - δ_b) - late_light) .* at(m.annihilation) .+
                              # N kT (T′/T - (2/3) n′/n)/ρ_γ, from the energy and the number of the baryons
                              (δ_b - 3Θ0 - ψ + ((2u[4] - 3k / 4 * u[L.iγ+1]) / 3 - φ̇) / ℋ_) .* at(m.cooling)
            dip[1:end-1] .+= v .* at(m.DS)
        end
        if i == 1
            # all species share one clock, and nothing flows in the frame of the plasma
            U[1:end-1, 1] .= (DΔ .- S) .* (δ_b / 3)
            U[end, 1] = δ_b / 3
            U[1:end-1, 2] .= DΔ .* (v / 3)
            U[end, 2] = v / 3
            continue
        end
        fill!(M, 0.0)
        for (s, t, o) in ((0, ti, 1), (2, te, E2 - 2)), l in s:lmax
            r = o + l
            l > s && (M[r, r-1] = k / ℋ_ * t.dn[l+1])
            l < lmax && (M[r, r+1] = -k / ℋ_ * t.up[l+1])
            l > 0 && (M[r, r] = -κ̇ / ℋ_)
            if l == lmax                    # free streaming, as in the solver of the temperature
                M[r, r-1] = k / ℋ_ * t.top[l+1]
                M[r, r] -= (l + 1 + s) / (η * ℋ_)
            end
        end
        for (r, w) in ((3, 0.1), (E2, 0.6)), q in (3, E2)
            M[r, q] += w * κ̇ / ℋ_
        end
        h = x - xs[i-1]
        c0, c1, c2 = i == 2 ? (1.0, 1.0, 0.0) : _two_step(h, xs[i-1] - xs[i-2])
        R = c1 .* U .- c2 .* U1
        R[:, 1] .+= h .* mono
        R[:, 2] .+= (h / 3) .* dip
        F = lu!(c0 * I - h .* M)
        V = (F \ R')'                      # rows of U are frequencies
        if active && !late
            # scattering mixes frequencies in the monopole alone
            e = zeros(n); e[1] = 1.0
            g = (F \ e)
            W = (I - (g[1] * h) .* m.A[i]) \ V[1:end-1, 1]
            V = Matrix(V)
            V[1:end-1, :] .+= (h .* (m.A[i] * W)) .* g'
        end
        U1, U = U, Matrix(V)
        o = i - (length(xs) - n_out)
        if o > 0
            g, eτ = κ̇, exp(-optical_depth(rec, exp(-x) - 1))
            P = late ? U : wide(read) * U
            full(y) = late ? y : wide(read) * y
            change = full(mono)
            active && !late && (change[1:2] .+= read * (m.A[i] * U[1:end-1, 1]))
            Π = P[:, 3] .+ P[:, E2]
            out[:, o, 1] .= eτ .* (g .* (P[:, 1] .+ Π ./ 4) .+ ℋ_ .* change)
            out[:, o, 2] .= (eτ * ℋ_) .* full(dip)
            out[:, o, 3] .= (eτ * g) .* Π
        end
    end
    out
end

"""
    distortion_spectra(c, rec; lmax = 200, f_NL = 0, heat = z -> 0, sources = (;), ...)
        -> (; ℓ, μT, yT, μE, yE, μμ, yy, μy, TT, mean)

Spectra of the μ and y distortion over the sky and their correlation with the temperature and polarization of the CMB. All are dimensionless C_ℓ: the temperature is
ΔT/T. `mean` holds μ and y of the average spectrum when they stop changing.

A distortion that is the same everywhere still looks different from place to place, because the light is shifted by motion and gravity, and because hotter and denser
regions thermalize, cool and dilute at another rate. All of this is solved with the spectrum on a grid of frequencies for every wave. The error of a grid of `n` points
falls as 1/n², and the two grids `nx` are used to remove it.

- `f_NL`: local non-Gaussianity. The power of the small waves follows the large ones, and with it the heat that they leave. The sign is that of Planck,
  and of [`fisher_fNL`](@ref).
- `heat(z)`: further heat, in units of the photon energy per dz, that goes with the density of dark matter, as from its decay. Positive is heating. The decay
  and annihilation in `rec` are included, the second with the square of the density.
- `sources`: the keywords of [`heating_rate`](@ref), for example `(silk=false,)`.

Flat space, adiabatic initial conditions, and no distortion made after recombination: for hot gas in halos see [`late_y_distortion`](@ref).

```julia
s = distortion_spectra(c, r; f_NL = 1)
s.μT[1]                 # the quadrupole
```
"""
function distortion_spectra(c::Cosmology, rec::RecombinationSolution; lmax=200, ℓs=nothing, f_NL=0.0, heat=z -> 0.0, sources=(;), nx=(128, 192), z_start=4e6, z_end=50.0,
    steps=400, nη=3000, lmax_γ=20, kmax=nothing, nk_solve=nothing)
    _check_recombination(c, rec)
    iszero(spatial_curvature_K(c)) || throw(ArgumentError("the distortions of the sky are solved for flat space"))
    1e5 <= z_start <= 6e6 || throw(ArgumentError("need 1e5 ≤ z_start ≤ 6e6, where the Compton kernel is tabulated"))
    50 <= z_end <= 600 || throw(ArgumentError("need 50 ≤ z_end ≤ 600"))
    steps >= 50 && nη >= 1000 && lmax_γ >= 8 || throw(ArgumentError("need steps ≥ 50, nη ≥ 1000 and lmax_γ ≥ 8"))
    isfinite(f_NL) || throw(ArgumentError("f_NL = $f_NL must be finite"))
    length(nx) == 2 && 64 <= nx[1] < nx[2] || throw(ArgumentError("nx needs two numbers of frequencies, the smaller one first, not $nx"))
    bg = BackgroundCache(c, rec)
    η0 = bg.η(0.0)
    # coarse steps while the light is opaque, then the grid of the line of sight
    sight = range(log(_SOURCE_A_MIN), 0.0; length=nη)
    xs = vcat(range(-log1p(z_start), first(sight); length=steps + 1)[1:end-1], sight)
    spectral = searchsortedlast(xs, -log1p(z_end))
    first_read = searchsortedlast(xs, -log1p(600.0))      # scattering moves no more energy
    square = ((nx[2] - 1) / (nx[1] - 1))^2
    share = (-1 / (square - 1), square / (square - 1))
    grids = map(nx) do n
        grid = thermalization_grid(c, rec; nx=n)
        _mean_distortion(c, rec, bg, grid, xs[1:spectral]; sources, heat), _reading(grid)
    end
    ℓ_list = _multipoles(ℓs, lmax)
    kmax === nothing && (kmax = (1.5 * lmax + 2000) / η0)
    _check_reach(kmax, η0, ℓ_list)
    ks, _, dk = _mode_grid(0.0, 1, η0, nothing, kmax)
    solve_ks = _with_low_k(_solve_k_grid(bg, rec, kmax; n=nk_solve), ks, η0)
    n = length(solve_ks)
    η = [bg.η(x) for x in sight]
    T, E, Sμ, Sy, Pμ = ntuple(_ -> zeros(nη, n), 5)
    ddη(y) = _slope(y, step(sight)) .* bg.ℋ.(sight)
    _with_serial_blas() do
        Threads.@threads :greedy for j in n:-1:1
            k = solve_ks[j]
            p = solve_perturbations(c, bg, k; lmax_γ=35, lmax_ν=32, a_start=exp(xs[1]))
            s = source_function(c, bg, p; nη)
            T[:, j] .= s.S_T
            E[:, j] .= s.S_E
            o = sum(w .* _distortion_sources(c, bg, p, xs, m, read, first_read, nη; f_NL, lmax=lmax_γ) for (w, (m, read)) in zip(share, grids))
            line(i) = o[i, :, 1] .+ ddη(o[i, :, 2]) ./ k .+ 3 / (4k^2) .* ddη(ddη(o[i, :, 3]))
            Sμ[:, j] .= line(1)
            Sy[:, j] .= line(2)
        end
    end
    B = BesselTable(ℓ_list, kmax * η0 * 1.02)
    index, weight = _reading_rule(solve_ks, ks)
    ΘT, ΘE, _ = _project_flat(nothing, ProjectionSources(η, T, E, zeros(nη, 0), index, weight), B, ks, η0)
    Θμ, _, Θy = _project_flat(nothing, ProjectionSources(η, Sμ, Pμ, Sy, index, weight), B, ks, η0)
    w = [4π * primordial_power(c, k) / k for k in ks] .* dk
    cross(a, b) = _k_integral(w, a, b)
    mean = sum(w .* (read * m.Δn[:, end]) for (w, (m, read)) in zip(share, grids))
    (; ℓ=ℓ_list, μT=cross(Θμ, ΘT), yT=cross(Θy, ΘT), μE=cross(Θμ, ΘE), yE=cross(Θy, ΘE), μμ=cross(Θμ, Θμ), yy=cross(Θy, Θy), μy=cross(Θμ, Θy),
        TT=cross(ΘT, ΘT), mean=(μ=mean[1], y=mean[2]))
end
