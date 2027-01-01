# Kinetic decoupling of cold dark matter from the thermal plasma, and the cutoff it leaves in
# the density perturbations.
#
# Collisions with light particles push a heavy particle around as in Brownian motion, so its
# phase-space density obeys a Fokker-Planck equation (Bertschinger, astro-ph/0607319,
# eqs. 7-16) with momentum-exchange rate γ(T). Its solution for a given plasma is Gaussian and
# can be written down. With g(τ) = ∫γa dτ,
#
#     Z(τ,s) = a(s) ∫_s^τ e^{g(s)−g(t)} dt/a(t)               distance per unit velocity at s
#     D(τ,s) = Z² T_χ(s)/m + ∫_s^τ 2γa (T/m) Z(τ,t)² dt       variance of the distance travelled
#
# the density contrast is
#
#     δ(τ) = ∫ ds e^{−k²D/2} [3Φ̇ − k²Z²((T_χ/m)Φ̇ + γa T₁/m + γa (T−T_χ)/m (T₁ dlnγ/dT + Φ)) − k²Z(Φ_tot + γa u)],
#
# where u, T₁ are the velocity potential and temperature perturbation of the plasma. The last bracket of the
# temperature term is the collision rate itself, which is higher where the plasma is hotter. The first
# exponent is free streaming, the γ terms are the acoustic oscillations and the friction. The
# gravity of the dark matter itself enters through Φ_tot, which makes this a Volterra equation
# and carries the solution through matter domination to today. Baryons are left out of that
# last step: they do not cluster on these scales.

"""
    KineticDecoupling(c; m, T_kd, γ = nothing, plasma = PlasmaHistory(c))

Dark matter of mass `m` that exchanges momentum with the plasma at the rate γ = 2H at the
temperature `T_kd` (both MeV), and γ ∝ T⁶ as for scattering on relativistic leptons with
|M|² ∝ E². For another interaction pass the rate `γ(T)` in 1/Mpc instead of `T_kd`.
See [`decoupling_transfer`](@ref).
"""
struct KineticDecoupling{C,H,M<:Real,G}
    cosmo::C
    plasma::H
    m::M
    γ::G
end
function KineticDecoupling(c::Cosmology; m, T_kd=nothing, γ=nothing, plasma=PlasmaHistory(c))
    (T_kd === nothing) == (γ === nothing) && throw(ArgumentError("give either T_kd or γ"))
    if γ === nothing
        3 <= T_kd < m / 3 || throw(ArgumentError(
            "T_kd must be above 3 MeV, before the neutrinos decouple, and well below m"))
        rate = 2 * _aH_radiation(c, T_kd) / _a_of_T(c, T_kd)
        γ = T -> rate * (T / T_kd)^6
    end
    KineticDecoupling(c, plasma, float(m), γ)
end

# T(a) on a fine table, for a below 2 keV; T ∝ 1/a after that
function _temperature_table(c::Cosmology)
    lnT = range(log(2e-3), last(_GSTAR.lnT); length=20_000)
    lna = [log(_a_of_T(c, exp(t))) for t in lnT]
    f = interpolate(reverse(lna), reverse(collect(lnT)), FritschCarlsonMonotonicInterpolation())
    lo, hi = lna[end], lna[1]
    x -> x < hi ? exp(f(max(x, lo))) : _T_γ0_MeV(c) * exp(-x)
end

"""
    decoupling_transfer(d::KineticDecoupling, k; nstep = 60)

δ today for wavenumber `k` (1/Mpc) divided by its value for matter that never scattered and
has no thermal motion: multiply the cold-matter transfer function by it. It oscillates and
changes sign. Valid for k > 10⁵/Mpc, scales that entered the horizon before the neutrinos
decoupled. `nstep` is the number of time steps per e-fold and per oscillation.
"""
function decoupling_transfer(d::KineticDecoupling, k::Real; nstep=60, a_end=1.0)
    k >= _K_PLASMA || throw(ArgumentError("k must be at least $(_K_PLASMA) 1/Mpc"))
    t = _decoupling_history(d, k; nstep, a_end)
    _density_today(t, k, true) / _density_today(t, k, false)
end

function _decoupling_history(d::KineticDecoupling, k; nstep, a_end, T_of=_temperature_table(d.cosmo),
    θ_end=600.0)
    c, H = d.cosmo, d.plasma
    h = 1 / nstep
    η_join = exp(H.lnη[2]) * 0.9
    # dlnη/dy: log steps, refined while the plasma oscillates
    pace(η) = 1 / (1 + k * η / 2π / (1 + (k * η / θ_end)^4))
    ℋ_late(lna) = exp(lna) * H_Mpc(c, exp(lna))
    f(η, lna) = (r = η * pace(η); (r, r * (η < η_join ? _plasma(H, η).ℋ : ℋ_late(lna))))
    η = 1e-3 / k * one(H_Mpc(c, 1.0))
    lna = log(_scale_factor(H, η)) * one(η)
    ηs, xs = [η], [lna]
    while lna < log(a_end)
        k1 = f(η, lna); k2 = f(η + h / 2 * k1[1], lna + h / 2 * k1[2])
        k3 = f(η + h / 2 * k2[1], lna + h / 2 * k2[2]); k4 = f(η + h * k3[1], lna + h * k3[2])
        η += h / 6 * (k1[1] + 2k2[1] + 2k3[1] + k4[1])
        lna += h / 6 * (k1[2] + 2k2[2] + 2k3[2] + k4[2])
        push!(ηs, η); push!(xs, lna)
    end
    n = length(ηs)
    dτ = [η * pace(η) for η in ηs]                      # dη/dy
    a, T = exp.(xs), T_of.(xs)
    ℋ = [f(ηs[i], xs[i])[2] / dτ[i] for i in 1:n]

    # plasma potentials, unit ζ, switched off once they have decayed
    last_ = findlast(η -> k * η < 4θ_end && η < η_join, ηs)
    q0 = _plasma(H, ηs[1])
    sol = _finished(solve(ODEProblem(_potential_rhs, SVector((3 + 3q0.w) / (5 + 3q0.w), 0.0),
                (ηs[1], ηs[last_]), (H, k)), Vern9(); reltol=1e-9, abstol=1e-16,
            saveat=ηs[1:last_], maxiters=10^7), "plasma potential")
    Φ, dΦ, u, θ1, δL = (zeros(eltype(sol.u[1]), n) for _ in 1:5)
    for i in 1:last_
        q = _plasma(H, ηs[i])
        off = _damping(H, k, ηs[i]) / (1 + (k * ηs[i] / θ_end)^8)
        p, dp = off .* sol.u[i]
        enthalpy = 1.5 * q.ℋ^2 * (1 + q.w)              # 4πG a²(ρ+P)
        Φ[i], dΦ[i] = p, dp
        u[i] = (dp + q.ℋ * p) / enthalpy
        rest = -(k^2 * p + 3q.ℋ * (dp + q.ℋ * p)) / enthalpy    # δρ/(ρ+P)
        θ1[i] = q.cs2 * rest                            # T₁/T
        δL[i] = rest
    end

    γa = [d.γ(T[i]) * a[i] for i in 1:n]
    rise = [T[i] * ForwardDiff.derivative(d.γ, T[i]) / d.γ(T[i]) for i in 1:n]                  # dlnγ/dlnT
    # g(τ) − g(today) ≤ 0, summed from today: γ/H is 10¹⁵ at the start
    g = -reverse(_cumulative(reverse(γa .* dτ), h))
    # earlier than this the dark matter is locked to the plasma (γ/H > 2000)
    i0 = max(1, something(findfirst(>(-600.0), g), 1))
    # d(a²T_χ)/dτ = 2γa (a²T − a²T_χ); implicit midpoint, a²T_χ = a²T at the start
    Tχ = T .* one(γa[1] * dτ[1])
    for i in i0:n-1
        r = (γa[i] * dτ[i] + γa[i+1] * dτ[i+1]) * h / 2
        A, B = a[i]^2, a[i+1]^2
        src = (A * T[i] + B * T[i+1]) / 2
        Tχ[i+1] = (A * Tχ[i] * (1 - r) + 2r * src) / (1 + r) / B
    end
    gravity = [1.5 * _H0_Mpc(c)^2 * Ω_c(c) / x for x in a]        # 4πG a²ρ_c
    (; h, dτ, a, T, Tχ, ℋ, Φ, dΦ, u, θ1, δL, γa, rise, g, i0, gravity, m=d.m, a_end)
end

function _density_today(t, k, collisions::Bool)
    n = length(t.a)
    i0 = collisions ? t.i0 : 1
    # Z(τ,s) = a e^{g}(s) [F(s) − F(τ)] with F = ∫ e^{−g} dτ/a up to today. e^{−g} falls by
    # hundreds of orders of magnitude, so it must be summed from the late end.
    g = collisions ? t.g : zeros(n)
    γa = collisions ? t.γa : zeros(n)
    # g is linear within a step, which holds however strong the coupling
    R = typeof(k * γa[1] * g[1] * t.dτ[1] * t.Φ[1] * t.Tχ[1] / t.m * t.gravity[1])
    F = zeros(R, n)
    for i in n-1:-1:i0
        x = g[i+1] - g[i]
        F[i] = F[i+1] + t.h * (t.dτ[i] / t.a[i] + t.dτ[i+1] / t.a[i+1]) / 2 * exp(-g[i+1]) *
                        (x < 1e-8 ? 1.0 : expm1(x) / x)
    end
    pre = [t.a[i] * exp(g[i]) for i in 1:n]
    δ = zeros(R, n)
    # its own gravity is negligible until ρ_c reaches 10⁻⁷ of the total
    first_ = something(findfirst(i -> t.gravity[i] > 1e-7 * t.ℋ[i]^2, 1:n), n)
    for j in max(i0, min(first_, n)):n
        acc = dif = last_noise = zero(R)
        for i in j:-1:i0                                  # from τ back to the start
            Z = pre[i] * (F[i] - F[j])
            v² = collisions ? t.Tχ[i] / t.m : 0.0
            noise = collisions ? 2γa[i] * t.T[i] / t.m * Z^2 * t.dτ[i] : 0.0
            i == j || (dif += t.h / 2 * (noise + last_noise))
            last_noise = noise
            E = exp(-k^2 * (Z^2 * v² + dif) / 2)
            E == 0 && break
            w = (i == j || i == i0 ? 0.5 : 1.0) * t.h * t.dτ[i]
            s = (3 - k^2 * Z^2 * v²) * t.dΦ[i] - k^2 * Z * (t.Φ[i] + γa[i] * t.u[i]) + t.gravity[i] * Z * δ[i]
            # the plasma is hotter here, and where it is, it also scatters more often in the local time
            collisions && (s -= k^2 * Z^2 * γa[i] / t.m *
                                (t.T[i] * t.θ1[i] + (t.T[i] - t.Tχ[i]) * (t.rise[i] * t.θ1[i] + t.Φ[i])))
            acc += w * s * E
            i == i0 && (acc += E * (t.δL[i] - k^2 * Z * t.u[i] - k^2 * Z^2 * v² * t.θ1[i] / 2))
        end
        δ[j] = acc
    end
    # the last step runs a little past a_end
    δ[n-1] + (δ[n] - δ[n-1]) * log(t.a_end / t.a[n-1]) / log(t.a[n] / t.a[n-1])
end

"""
    matter_power_spectrum(P::MatterPowerSpectrum, d::KineticDecoupling; kmax, nk = 12)

The spectrum `P` continued to the smallest scales, with the cutoff that decoupling leaves in
it. The solution used beyond the end of `P` has smooth baryons. What is left of their
infall falls roughly as 1/k (the full Boltzmann solution is larger by 33% at k = 1000/Mpc, by
17% at 2000 and by 10% at 3000), so the ratio at the end of `P` is continued with that law. At
k = 3000/Mpc this is 1% high in the amplitude. Compute `P` to k ≳ 1000/Mpc; the perturbation
solver reaches about 3000/Mpc and stops with an error beyond. `nk` is the number of points per decade, refined over the acoustic
oscillations.

Feed the result to [`σ_M`](@ref) and [`halo_mass_function`](@ref).
"""
function matter_power_spectrum(P::MatterPowerSpectrum, d::KineticDecoupling; nk=12,
    k_osc=_aH_radiation(d.cosmo, _decoupling_temperature(d)),
    kmax=min(4free_streaming_k(d.cosmo; m=d.m, T_kd=_decoupling_temperature(d)), 40k_osc))
    kmax > _K_PLASMA || throw(ArgumentError("the cutoff lies below $(_K_PLASMA) 1/Mpc"))
    c = d.cosmo
    k_end = exp(P.logk[end])
    500 < k_end < _K_PLASMA || throw(ArgumentError(
        "P must end between 500 and $(_K_PLASMA) 1/Mpc"))
    ks = [k_end]
    while ks[end] < kmax
        push!(ks, min(ks[end] * exp(log(10) / nk), ks[end] + 0.3k_osc, kmax * (1 + 1e-12)))
    end
    a_end = scale_factor(P.z)
    T_of = _temperature_table(c)
    δ = zeros(length(ks))
    Threads.@threads :greedy for i in reverse(eachindex(ks))
        t = _decoupling_history(d, ks[i]; nstep=60, a_end, T_of)
        δ[i] = _density_today(t, ks[i], true) * Ω_c(c) / Ω_cb(c)
    end
    ratio = P.δm[end] / δ[1]
    for (i, k) in enumerate(ks)
        δ[i] *= 1 + (ratio - 1) * k_end / k
    end
    logk, δm = vcat(P.logk, log.(ks[2:end])), vcat(P.δm, δ[2:end])
    MatterPowerSpectrum(c, P.z, logk, δm, TransferTable(logk, δm))
end

"Temperature (MeV) at which γ = 2H."
_decoupling_temperature(d::KineticDecoupling) = exp(_root(
    x -> (T = exp(x); log(d.γ(T) * _a_of_T(d.cosmo, T) / (2 * _aH_radiation(d.cosmo, T)))),
    (log(1.0), log(d.m))))
