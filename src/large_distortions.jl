"""
Large distortions: the photon equation without any expansion around a blackbody.

With u = ln(1 + 1/n), y = hν/kT_e and h = u - y, a reaction that turns photon i into photon o and its reverse have the ratio

    reverse / forward = exp[-(h_o - h_i)]

for every spectrum n, as the kernel obeys detailed balance at the temperature of the electrons. The net flux is forward × (1 - e^{-(h_o - h_i)}).
It moves one photon from i to o, which keeps the number, and it vanishes for h = const, which is a Bose-Einstein spectrum. Stimulated scattering
n(1 + n') is inside. Emission and absorption vanish for h = 0 only, a blackbody at T_e.
"""

using OrdinaryDiffEq: Rodas5P
using ForwardDiff: derivative

"Work space of the non-linear collision terms on the grid `x` = hν/kT₀(1+z)."
struct _PhotonCollisions
    x::Vector{Float64}
    vol::Vector{Float64}
    table::ComptonKernelTable
end
_PhotonCollisions(x) = _PhotonCollisions(x, _ck_volumes(x), _load_compton_kernel_table())

"""
Scattering and emission per Thomson optical depth: adds vol·dn/dτ of each grid point to `out` and, if `J` is given, its derivative with respect to u.
`β` = T₀(1+z)/T_e, `θ` = kT₀(1+z)/m_ec², `K_ff(y, β)` the coefficient of bremsstrahlung.
"""
function _collisions!(out, J, op::_PhotonCollisions, u, β, θ, K_ff)
    x, vol, tbl = op.x, op.vol, op.table
    θe = θ / β
    T = eltype(out)
    shift = exp.(sqrt(θe) .* tbl.y)
    it, wt = _ck_nodes(tbl.ltheta, log(θe))
    rate = zeros(typeof(float(θe)), length(tbl.y))
    @inbounds for i in eachindex(x)
        ix, wx = _ck_nodes(tbl.lx, log(β * x[i]))
        fill!(rate, 0)
        for (t, a) in zip(it, wt), (q, b) in zip(ix, wx), k in eachindex(rate)
            rate[k] += a * b * tbl.logr[k, q, t]
        end
        n = 1 / expm1(u[i])
        for k in eachindex(rate)
            xo = x[i] * shift[k]
            j1, j2, f1, f2 = _ck_deposit(x, xo)
            uo = f1 * u[j1] + f2 * u[j2]
            no = 1 / expm1(uo)
            s = (uo - u[i]) - β * (f1 * x[j1] + f2 * x[j2] - x[i])
            # the two halves of a pair are met from both sides, hence 1/2
            forward = vol[i] * n * (1 + no) * tbl.wy[k] * exp(rate[k]) / 2
            flux = -forward * expm1(-s)
            out[i] -= flux
            out[j1] += f1 * flux
            out[j2] += f2 * flux
            if J !== nothing
                back = forward - flux
                di, dO = -flux * (1 + n) - back, -flux * no + back
                for (row, sign) in ((i, -1.0), (j1, f1), (j2, f2))
                    J[row, i] += sign * di
                    J[row, j1] += sign * f1 * dO
                    J[row, j2] += sign * f2 * dO
                end
            end
        end
    end

    # Double Compton scattering: the exact factor for a blackbody at T_e, times the number of photons that can emit, ∫y⁴n(1+n)dy. This is exact for soft
    # photons, which is where photons are made.
    seeds = zero(T)
    for i in eachindex(x)
        n = 1 / expm1(u[i])
        seeds += vol[i] * x[i]^2 * n * (1 + n)
    end
    seeds *= β^5 / _I4pl
    @inbounds for i in eachindex(x)
        y = β * x[i]
        n = 1 / expm1(u[i])
        K_dc = (4 * _α_fs / (3π)) * θe^2 * g_dc_exact(y, θe)
        open = (1 - n * expm1(y)) * vol[i] / y^3
        K = K_dc * seeds + K_ff(y, β)
        out[i] += K * open
        if J !== nothing
            J[i, i] += K * n * (1 + n) * expm1(y) * vol[i] / y^3
            for j in eachindex(x)
                m = 1 / expm1(u[j])
                J[i, j] -= K_dc * open * β^5 / _I4pl * vol[j] * x[j]^2 * m * (1 + m) * (1 + 2m)
            end
        end
    end
    out
end

"""
    large_distortion(c, rec; heat = z -> 0, photons = (), z_start = 5e6, z_end = 1e4, ...)

Spectrum of the CMB after an energy release of any size. `heat(z)` is the energy given to the electrons per unit of redshift, and `photons` holds sources as
in [`solve_thermalization`](@ref), both relative to a blackbody of today's temperature, T₀(1+z). The whole equation is solved: scattering with stimulated emission, double
Compton scattering, bremsstrahlung, and electrons at the temperature at which they gain as much as they lose.

The energy of the CMB today is known, so the spectrum has to start *colder* than T₀(1+z). This changes what happened before the release, and the result
holds what the rest of a calculation needs:

- `x`, `n`: frequency hν/kT₀(1+z) and occupation at `z_end`; `T_e`: temperature of the electrons there, in units of T₀(1+z)
- `released`: the energy ``D`` of all sources, as a share of the CMB of today
- `T_before` ``= (1-D)^{1/4}``, the temperature before, in units of T₀(1+z)
- `N_eff`: of the neutrinos after the release. They decoupled before it and did not get any of it, so that they are ``1-D`` times as important
- `μ`, `y`: the projections of [`distortion_from_spectrum`](@ref), which mean something for small distortions only

The light elements saw more baryons per photon, [`bbn_before_release`](@ref). Both go into the cosmology for recombination and everything later:

```julia
d = large_distortion(c, r; heat = z -> 0.05 * exp(-log(z / 3e6)^2 / 0.02) / (z * sqrt(0.02π)))      # 5 % at z = 3×10⁶
u = cosmology(N_eff = d.N_eff, Yp = bbn_before_release(c, d.released).Y_p)
```

`standard = false` leaves out the heat that is always there. The expansion follows the energy of the photons and neutrinos; the density of what releases
the energy is not known here and not included.
"""
function large_distortion(c::Cosmology, rec::RecombinationSolution; heat=z -> 0.0, photons=(), z_start=5e6, z_end=1e4, standard=true,
    nx=256, xmin=1e-3, xmax=50.0, reltol=1e-7, abstol=1e-9)
    _check_recombination(c, rec)
    1e3 <= z_end < z_start <= 6e6 || throw(ArgumentError("need 1000 ≤ z_end < z_start ≤ 6e6, where the kernel is tabulated"))
    grid = thermalization_grid(c, rec; xmin, xmax, nx)
    op = _PhotonCollisions(grid.x)
    x, vol = op.x, op.vol
    w = vol .* x
    E0 = sum(w ./ expm1.(x))
    photons = _sources(photons)
    any(s -> s isa PhotonLine, photons) && throw(ArgumentError("use a PhotonSpectrum with a width in time: a sudden line has no electron temperature"))
    steady = filter(!isnothing, map(s -> _steady(s, c, x, vol, z_start, z_end), photons))
    lo, hi = log1p(z_end), log1p(z_start)

    # everything that enters, per unit of ln(1+z), from the later to the earlier time
    lzs = range(lo, hi; length=600)
    always = standard ? (h = trace_nuclear_history(c, rec); [heating_rate(c, rec, expm1(s); nuclear_history=h) * exp(s) for s in lzs]) : zeros(length(lzs))
    usual = _smooth_table(lzs, always)
    q(s) = usual(s) + heat(expm1(s)) * exp(s)
    function light(s)
        S = zeros(nx)
        foreach(add! -> add!(S, s, 1), steady)
        S
    end
    entering(s) = q(s) + (isempty(steady) ? 0.0 : dot(w, light(s)) / E0)
    nodes, weights = gauss(8, 0.0, 1.0)
    released = step(lzs) * sum(sum(weights .* entering.(s .+ step(lzs) .* nodes)) for s in lzs[1:end-1])
    released < 1 || throw(ArgumentError("more energy is released than the CMB holds today"))
    T_before = (1 - released)^(1 / 4)

    Ωγ = Constants.Ω_γ(c.Tcmb, c.h)
    H0 = H_SI(c, 0.0)
    function gas(s, u)
        z = expm1(s)
        energy = sum(w[i] / expm1(u[i]) for i in eachindex(w)) / E0
        # the photons as they are, and the neutrinos for a CMB that was colder when they decoupled
        H = sqrt(H_SI(c, z)^2 + H0^2 * Ωγ * (1 + z)^4 * (energy - 1 - released * 7 / 8 * Constants.T_ν_over_T_γ^4 * _N_eff_of(c)))
        ions = _ion_densities(c, rec, z)
        θ = _theta_gamma(c, z)
        Tz = c.Tcmb * (1 + z)
        K_ff(y, β) = _K_bremsstrahlung(ions, θ / β, Tz / β, y)
        # d ln τ/du = radiation × w n(1+n)/E0
        (; τ=_dtau_dt(c, rec, z) / H, θ, K_ff, radiation=H0^2 * Ωγ * (1 + z)^4 / 2H^2)
    end
    # state: u on the grid, then β, which follows from the energy of the electrons without a derivative
    function rhs!(du, v, _, s)
        u, β = @view(v[1:nx]), v[end]
        g = gas(s, u)
        out = zeros(eltype(du), nx)
        _collisions!(out, nothing, op, u, β, g.θ, g.K_ff)
        S = isempty(steady) ? nothing : light(s)
        for i in 1:nx
            n = 1 / expm1(u[i])
            gain = g.τ * out[i] / vol[i] + (S === nothing ? 0.0 : S[i])
            du[i] = gain / (n * (1 + n))                         # dn = -n(1+n) du, and time runs towards smaller s
        end
        du[end] = dot(x, out) / E0 - q(s) / g.τ
        nothing
    end
    function jac!(J, v, _, s)
        u, β = @view(v[1:nx]), v[end]
        g = gas(s, u)
        out, A = zeros(nx), zeros(nx, nx)
        _collisions!(out, A, op, u, β, g.θ, g.K_ff)
        column = derivative(b -> _collisions!(zeros(typeof(b), nx), nothing, op, u, b, g.θ, g.K_ff), β)
        S = isempty(steady) ? zeros(nx) : light(s)
        for i in 1:nx
            n = 1 / expm1(u[i])
            scale = g.τ / (vol[i] * n * (1 + n))
            for j in 1:nx
                J[i, j] = scale * (A[i, j] + out[i] * g.radiation * w[j] / E0 / (4sinh(u[j] / 2)^2))
            end
            J[i, i] += (g.τ * out[i] / vol[i] + S[i]) * (1 + 2n) / (n * (1 + n))
            J[i, end] = scale * column[i]
        end
        for j in 1:nx
            J[end, j] = (sum(x[i] * A[i, j] for i in 1:nx) + q(s) / g.τ * g.radiation * w[j] / (4sinh(u[j] / 2)^2)) / E0
        end
        J[end, end] = dot(x, column) / E0
        nothing
    end
    v = [x ./ T_before; 1 / T_before]
    M = Diagonal([ones(nx); 0.0])
    sol = _finished(solve(ODEProblem(ODEFunction(rhs!; jac=jac!, mass_matrix=M), v, (hi, lo)), Rodas5P(autodiff=false);
            reltol, abstol, dtmax=0.05, maxiters=10^6, isoutofdomain=(v, _, _) -> any(<=(0), v)), "large distortion")
    tbl = _load_compton_kernel_table()
    for (s, v) in zip(sol.t, sol.u)
        tbl.ltheta[1] <= log(_theta_gamma(c, expm1(s)) / v[end]) <= tbl.ltheta[end] && log(v[end] * xmax) <= tbl.lx[end] || throw(ArgumentError(
            "at z = $(round(expm1(s); sigdigits=3)) the electrons leave the range for which scattering is tabulated: release less energy, or later, or lower xmax"))
    end
    n = 1 ./ expm1.(sol.u[end][1:nx])
    abs(dot(w, n) / E0 - 1) < 1e-6 + 1e-3 * abs(released) || throw(ArgumentError(
        "the energy does not add up to that of the CMB today: the release is too sudden, spread it over more redshift"))
    d = distortion_from_spectrum(grid, n .- 1 ./ expm1.(x))
    (; x, n, T_e=1 / sol.u[end][end], released, T_before, N_eff=_N_eff_of(c) * (1 - released), d.μ, d.y)
end

"""
    bbn_before_release(c, D; kwargs...)

Light elements of a universe whose CMB received the share `D` of its energy of today after nucleosynthesis, as `released` of [`large_distortion`](@ref) gives
it. The photons were colder then, by ``(1-D)^{1/4}`` at the same expansion, so there were more baryons for each of them. `c` holds the baryons of today and the neutrinos
as they decoupled.
"""
function bbn_before_release(c::Cosmology, D; kwargs...)
    D < 1 || throw(ArgumentError("D is a share of the energy of the CMB, below 1"))
    bbn(; ω_b=Ω_b(c) * c.h^2, ω_m=(Ω_b(c) + Ω_c(c)) * c.h^2, N_eff=_N_eff_of(c), ξ_ν=_electron_neutrino_xi(c), Tcmb=c.Tcmb * (1 - D)^(1 / 4), kwargs...)
end
