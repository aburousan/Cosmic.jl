"""
Neutrino decoupling with a lepton asymmetry.

Neutrinos ϱ and antineutrinos ϱ̄ (both in the basis in which they turn in the same way) obey

    dϱ/dt = -i[V + J, ϱ] + C,   dϱ̄/dt = i[V - J, ϱ̄] + C̄,
    V = U M² U†/2p - 2√2 G_F p [(E + P)_e,μ/m_W² + (4/3) E_ν/m_Z²],   J = √2 G_F Tcm³ A,   A = ∫(ϱ - ϱ̄) y²dy/2π².

J makes the neutrinos of all momenta turn together, slowly compared with the oscillations themselves. So ϱ is diagonal in the basis
of V + J and ϱ̄ in that of V - J, while A is followed in full,

    dA/dt = -i∫[V, ϱ + ϱ̄] y²dy/2π² + ∫(C - C̄) y²dy/2π² = i[J, ∫(ϱ - ϱ̄) y²dy/2π²] + ∫(C - C̄) y²dy/2π².

The second form holds because ϱ commutes with V + J and ϱ̄ with V - J. The first one is the difference of large numbers: its rounding alone makes
an asymmetry of 10⁻⁹, which is enough to disturb the mixing by the small mass difference. This is
the scheme ATAO-(J ± V) of Froustey & Pitrou (arXiv:2110.11889, section 3.2). The common rotation becomes ever faster. Once
mixing and collisions have done their work, at about 2 MeV, it is averaged as well, and both are diagonal in the basis of V alone.
"""

using LinearAlgebra: tr
using OrdinaryDiffEq: ROCK4, Vern7

struct _AsymmetricProblem{D}
    d::D
    w2::Vector{Float64}             # weights of ∫y² f₀ a dy
    together::Bool                  # J is followed
end

# muons and antimuons, in equilibrium as long as they matter
const _MUONS = ThermalRelic(105.6583755, 4; boson=false)

const _CMat3 = _Mat3{ComplexF64}

"A from its nine numbers, and back."
_hermitian(v) = (o = (complex(v[4], v[7]), complex(v[5], v[8]), complex(v[6], v[9]));
    _CMat3(v[1], conj(o[1]), conj(o[2]), o[1], v[2], conj(o[3]), o[2], o[3], v[3]))
_nine(A) = SVector(real(A[1, 1]), real(A[2, 2]), real(A[3, 3]), real(A[1, 2]), real(A[1, 3]), real(A[2, 3]),
    imag(A[1, 2]), imag(A[1, 3]), imag(A[2, 3]))

function _eigenbasis(H)
    H -= sum(real(H[k, k]) for k in 1:3) / 3 * one(H)
    size_ = maximum(abs, H)
    iszero(size_) && return one(_CMat3)
    _CMat3(eigen(Hermitian(_CMat3((H + H') / 2size_))).vectors)
end

"V without the neutrinos' own part: its part ∝ 1/y and its part ∝ y, MeV."
function _potentials(d, Tcm, T)
    vacuum = d.U * SDiagonal(d.M²) * d.U' / 2Tcm
    e = d.plasma.e(log(T)) * T^4
    vacuum, -2sqrt(2) * _GF * Tcm / _MW^2 * SDiagonal(e, sum(_relic_gas(_MUONS, T)) * T^4, 0.0)
end

"The neutrinos' own part of V, over y, MeV."
_neutrino_potential(g, a, Tcm) = -2sqrt(2) * _GF * Tcm^5 * 4 / 3 / _MZ^2 / 2π^2 * sum(g.w3[i] * (a[1][i] + a[2][i]) for i in eachindex(g.y))

"Both bases and ϱ/f₀, ϱ̄/f₀ in the flavour basis, at every momentum."
function _asymmetric_matrices(p::_AsymmetricProblem, u, Tcm, T)
    d, g = p.d, p.d.grid
    n = length(g.y)
    diagonal(s, i) = (k = 3n * (s - 1) + 3i; SDiagonal(1 + u[k-2], 1 + u[k-1], 1 + u[k]))
    bases = [fill(one(_CMat3), n) for _ in 1:2]
    a = [[_CMat3(Matrix(diagonal(s, i))) for i in 1:n] for s in 1:2]
    d.oscillations || return bases, a
    J = p.together ? sqrt(2) * _GF * Tcm^3 * _hermitian(@view u[6n+1:6n+9]) : zero(_CMat3)
    low, high = _potentials(d, Tcm, T)
    neutrinos = zero(_CMat3)
    for _ in 1:3
        for i in 1:n
            V = low / g.y[i] + g.y[i] * (high + neutrinos)
            # the levels of ϱ̄ are those of V - J, in the order of V when the asymmetry is gone
            bases[1][i], bases[2][i] = _eigenbasis(V + J), _eigenbasis(V - J)
        end
        for s in 1:2, i in 1:n
            a[s][i] = bases[s][i] * diagonal(s, i) * bases[s][i]'
        end
        neutrinos = _neutrino_potential(g, a, Tcm)
    end
    bases, a
end

# u = (ϱ/f₀ - 1 and ϱ̄/f₀ - 1 on the diagonal in their bases, three per momentum; the nine numbers of A; ln z), against ln x
function _asymmetric_rhs!(du, u, p::_AsymmetricProblem, lnx)
    d, g = p.d, p.d.grid
    n = length(g.y)
    x, z = exp(lnx), exp(u[end])
    Tcm = _ME_MEV / x
    T = z * Tcm
    w = _electron_weights(d, lnx, z)
    bases, a = _asymmetric_matrices(p, u, Tcm, T)
    lnT = log(T)
    ρ, P = T^4 * d.plasma.ρ(lnT), T^4 * d.plasma.P(lnT)
    dρ = T^4 * (4 * d.plasma.ρ(lnT) + Interpolations.gradient(d.plasma.ρ, lnT)[1])
    both = a[1] .+ a[2]
    trace(M) = real(M[1, 1] + M[2, 2] + M[3, 3])
    ρν = Tcm^4 / 2π^2 * sum(g.w3[i] * trace(both[i]) for i in 1:n)
    H = sqrt(8π * _GN / 3 * (ρ + ρν))
    C = [Vector{_CMat3}(undef, n) for _ in 1:2]                                     # dϱ/dlnx / f₀
    Threads.@threads :greedy for (s, i) in vec([(s, i) for s in 1:2, i in 1:n])
        local own, other = a[s], a[3-s]                # local: threads share any name that the function uses elsewhere
        local ϱ1 = own[i] * g.f0[i]
        local rate = 4 * _GF^2 * Tcm^5 / ((2π)^3 * g.y[i]^2) / (H * g.f0[i])
        C[s][i] = rate * (_electron_collisions(view(w, :, :, :, i), own, other, ϱ1, d.GL, d.GR) +
                          _self_collisions(d.self[i], own, other, ϱ1))
    end
    # Collisions keep the number of neutrinos minus antineutrinos of each flavour. The quadrature does so up to its own error;
    # the rest is taken out along the change of a thermal spectrum with ξ.
    lost = sum(p.w2[i] * diag(C[1][i] - C[2][i]) for i in 1:n) / 2sum(p.w2[i] * (1 - g.f0[i]) for i in 1:n)
    for s in 1:2, i in 1:n
        C[s][i] -= SDiagonal((3 - 2s) * (1 - g.f0[i]) * lost)
        B = bases[s][i]' * C[s][i] * bases[s][i]
        for k in 1:3
            du[3n*(s-1)+3i-3+k] = real(B[k, k])
        end
    end
    fill!(@view(du[6n+1:6n+9]), 0.0)
    if p.together
        J = sqrt(2) * _GF * Tcm^3 * _hermitian(@view u[6n+1:6n+9])
        excess(x) = sum(p.w2[i] * (x[1][i] - x[2][i]) for i in 1:n) / 2π^2
        present = excess(a)
        du[6n+1:6n+9] .= _nine(im / H * (J * present - present * J) + excess(C))
    end
    Q = Tcm^4 / 2π^2 * sum(g.w3[i] * (trace(C[1][i]) + trace(C[2][i])) for i in 1:n)          # over H
    du[end] = 1 - (3 * (ρ + P) + Q) / dρ
    nothing
end

"""
    asymmetric_neutrino_decoupling(ξ; T_average = 2.2, T_start = 20.0, T_end = 0.01, n = 40, oscillations = true, ...)

Neutrino decoupling as in [`neutrino_decoupling`](@ref), with the lepton asymmetries `ξ = (ξ_e, ξ_μ, ξ_τ)`, the chemical potentials over
the temperature at `T_start` (MeV); one number stands for three equal ones. Mixing and collisions bring the three closer to each other, but
not always all the way, and heat the plasma a little. The result goes into `bbn(qke_history = h)`, which then needs no `ξ_ν`.
[`neutrino_degeneracy`](@ref) gives the asymmetry that is left.

Neutrinos and antineutrinos have their own spectra, and the full collision integrals, oscillations and the potential of the neutrinos
themselves are included, in the scheme of Froustey & Pitrou (arXiv:2110.11889). Below the comoving temperature `T_average` (MeV) the common rotation of all
momenta, too fast by then to matter, is averaged. If mixing starts late, for special combinations such as opposite asymmetries, the result can
depend on `T_average`: compare two values.

It takes some minutes on 16 cores with the default settings, and about a quarter of that with `n = 20, points = 8`, which changes N_eff by 10⁻⁵. Small unequal
asymmetries take longer than large ones.
"""
function asymmetric_neutrino_decoupling(ξ; oscillations=true, sin²θ12=0.318, sin²θ23=0.574, sin²θ13=0.022, Δm²21=7.50e-5, Δm²31=2.55e-3,
    couplings=(0.727, -0.273, 0.233), order=3, T_start=20.0, T_end=0.01, T_average=2.2, n=40, points=16, reltol=1e-6, abstol=1e-8)
    ξ = ξ isa Number ? (ξ, ξ, ξ) : Tuple(ξ)
    length(ξ) == 3 && all(x -> isfinite(x) && abs(x) <= 2, ξ) ||
        throw(ArgumentError("give one ξ or three, (ξ_e, ξ_μ, ξ_τ), none above 2 in size"))
    T_start > T_average > T_end || throw(ArgumentError("T_average must lie between T_start and T_end"))
    g = _DecouplingGrid(n)
    rule = _gauss_rule(points)
    d = _DecouplingProblem(g, _Plasma(T_end / 2, 2T_start; order, thermal=[_MUONS]), _pmns(sin²θ12, sin²θ23, sin²θ13),
        SVector(0.0, Δm²21, Δm²31) .* 1e-12, oscillations,
        SDiagonal(couplings[1], couplings[2], couplings[2]), SDiagonal(couplings[3], couplings[3], couplings[3]),
        rule, [_Collision[] for _ in 1:n], _ElectronWeights(Dict()), Float64[])
    for i in 1:n
        _self_points!(d.self[i], g, i, rule, g.y[end])
    end
    w2 = _moment_weights(g, 2)
    # entropy of plasma and neutrinos over T³: a T = 1 for massless electrons
    entropy(T) = (_ρ_plasma(T; order) + _P_plasma(T; order)) / T^4 + sum(7π^2 / 90 + x^2 / 6 for x in ξ)
    z0 = cbrt(entropy(2000.0) / (entropy(T_start) + sum(_relic_gas(_MUONS, T_start))))
    x0 = _ME_MEV * z0 / T_start
    Tcm0 = _ME_MEV / x0
    fermi(y, x) = (exp(y) + 1) / (exp(y / z0 - x) + 1) - 1
    u0 = zeros(6n + 10)
    A0 = SDiagonal(Tuple(z0^3 * (x + x^3 / π^2) / 6 for x in ξ))
    u0[6n+1:6n+9] .= _nine(_CMat3(Matrix(A0)))
    u0[end] = log(z0)
    for (s, sign) in enumerate((1, -1)), i in 1:n
        flavours = SDiagonal(fermi.(g.y[i], sign .* ξ))
        low, high = _potentials(d, Tcm0, T_start)
        basis = oscillations ? _eigenbasis(low / g.y[i] + g.y[i] * high + sign * sqrt(2) * _GF * Tcm0^3 * A0) : one(_CMat3)
        u0[3n*(s-1)+3i-2:3n*(s-1)+3i] .= real.(diag(basis' * flavours * basis))
    end
    switch = log(_ME_MEV / T_average)
    early, late = _AsymmetricProblem(d, w2, oscillations), _AsymmetricProblem(d, w2, false)
    run(p, u, span, m, method) = _finished(solve(ODEProblem(_asymmetric_rhs!, u, span, p), method; reltol, abstol, maxiters=10^7,
            saveat=range(span...; length=m)), "asymmetric neutrino decoupling")
    # above 5 MeV the collisions are stiff; below, the common rotation sets the step until it is averaged
    middle = log(_ME_MEV / clamp(5.0, T_average, _ME_MEV / x0))
    hot = run(early, u0, (log(x0), middle), 100, ROCK4())
    warm = middle < switch ? run(early, copy(hot.u[end]), (middle, switch), 150, Vern7()) : (t=hot.t[end:end], u=hot.u[end:end])
    first_part = (t=[hot.t; warm.t[2:end]], u=[hot.u; warm.u[2:end]])
    u = copy(first_part.u[end])
    Tcm = T_average
    _, a = _asymmetric_matrices(early, u, Tcm, exp(u[end]) * Tcm)
    low, high = _potentials(d, Tcm, exp(u[end]) * Tcm)
    if oscillations
        own = _neutrino_potential(g, a, Tcm)
        for s in 1:2, i in 1:n
            basis = _eigenbasis(low / g.y[i] + g.y[i] * (high + own))
            u[3n*(s-1)+3i-2:3n*(s-1)+3i] .= real.(diag(basis' * a[s][i] * basis)) .- 1
        end
    end
    second_part = run(late, u, (switch, log(_ME_MEV / T_end)), 200, ROCK4())
    ts = [first_part.t; second_part.t[2:end]]
    us = [first_part.u; second_part.u[2:end]]
    problems = [fill(early, length(first_part.t)); fill(late, length(second_part.t) - 1)]

    x, z, nt = exp.(ts), [exp(u[end]) for u in us], length(ts)
    halves = [zeros(ComplexF64, nt, n, 3, 3) for _ in 1:2]
    matter, N_eff = zeros(nt, n, 3), zeros(nt)
    for (j, u) in enumerate(us)
        _, a = _asymmetric_matrices(problems[j], u, _ME_MEV / x[j], z[j] * _ME_MEV / x[j])
        for s in 1:2, i in 1:n
            halves[s][j, i, :, :] .= g.f0[i] .* a[s][i]
            # mass states, in the order of the mixing matrix: the mean of neutrinos and antineutrinos, which is what gravity sees
            matter[j, i, :] .+= g.f0[i] / 2 .* real.(diag(d.U' * a[s][i] * d.U))
        end
        energy = sum(g.w3[i] * real(tr(a[s][i])) for i in 1:n, s in 1:2) / 2π^2
        N_eff[j] = energy / (π^2 / 15 * z[j]^4) / (7 / 8 * (4 / 11)^(4 / 3))
    end
    FlavorDensityHistory(x, g.y, z, ones(nt), halves[1], matter, N_eff, g.w3 ./ g.f0, "Cosmic.asymmetric_neutrino_decoupling", nothing, halves[2])
end

"Temperature (MeV) and ξ of the thermal spectra that have the number difference and the energy of the neutrinos and antineutrinos of one flavour."
function _thermal_match(h::FlavorDensityHistory, flavor, Tγ)
    x = qke_scale_variable(h, Tγ)
    i0, i1, t = _qke_bracket(h.x, clamp(x, first(h.x), last(h.x)), "x")
    g = _DecouplingGrid(length(h.y))
    w2 = _moment_weights(g, 2) ./ g.f0
    moment(ϱ, w) = sum(w[i] * ((1 - t) * real(ϱ[i0, i, flavor, flavor]) + t * real(ϱ[i1, i, flavor, flavor])) for i in eachindex(w))
    number = moment(h.rho, w2) - moment(h.antineutrinos, w2)
    energy = moment(h.rho, h.momentum_weights) + moment(h.antineutrinos, h.momentum_weights)
    # with r = T a:  r³(π²ξ + ξ³)/3 = number,  r⁴(7π⁴/60 + π²ξ²/2 + ξ⁴/4) = energy
    r, ξ = (energy * 60 / 7π^4)^(1 / 4), 0.0
    for _ in 1:60
        q = 3number / r^3 / π^3
        ξ = π * 2 / sqrt(3) * sinh(asinh(3sqrt(3) / 2 * q) / 3)
        new = (energy / (7π^4 / 60 + π^2 * ξ^2 / 2 + ξ^4 / 4))^(1 / 4)
        done = abs(new - r) < 1e-14 * r
        r = new
        done && break
    end
    r * _ME_MEV / x, ξ
end

"""
    neutrino_degeneracy(h, Tγ)

(ξ_e, ξ_μ, ξ_τ) at the photon temperature `Tγ` (MeV) in a history of [`asymmetric_neutrino_decoupling`](@ref): chemical potential over temperature of the
thermal spectra that have the same energy and the same excess of neutrinos over antineutrinos.
"""
neutrino_degeneracy(h::FlavorDensityHistory, Tγ) =
    h.antineutrinos === nothing ? (0.0, 0.0, 0.0) : ntuple(f -> _thermal_match(h, f, Tγ)[2], 3)

"ξ when the neutrons freeze out, for the small correction of the weak rates by the heat bath."
_freeze_out_degeneracy(h, flavor) = round(_thermal_match(h, flavor, 0.8)[2]; sigdigits=4)

function _asymmetric_weak_rate(Tγ, h, τn; direction, thermal, flavor)
    Tν, ξ = _thermal_match(h, flavor, Tγ)
    x, own = _qke_flavor_spectrum(h, flavor, Tγ)
    _, anti = _qke_flavor_spectrum(h, flavor, Tγ, h.antineutrinos)
    # n → p absorbs neutrinos and emits antineutrinos, p → n the other way round
    distortion(Eν) = (Eν >= 0) == (direction == 1) ? _spectral_distortion(h.y, own, x, abs(Eν), Tν, ξ) :
                     _spectral_distortion(h.y, anti, x, abs(Eν), Tν, -ξ)
    weak_rate(Tγ, Tν, τn; direction, thermal, ξ_ν=ξ, distortion, ξ_thermal=_freeze_out_degeneracy(h, flavor))
end
