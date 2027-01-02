"""
Neutrino decoupling, momentum by momentum and with flavour oscillations.

The neutrinos are described by a matrix ϱ(x, y) in flavour space, real because there is no CP violation
and no lepton asymmetry, with x = mₑa and y = pa (a·T = 1 at high temperature). It obeys

    dϱ/dt = -i[H, ϱ] + I[ϱ],   H = U M² Uᵀ/2p - 2√2 G_F p [(E_e + P_e)/m_W² + (4/3) E_ν/m_Z²].

The oscillations are a million times faster than everything else. In the basis in which H is diagonal the
off-diagonal elements therefore average to zero and only the diagonal of the collision term is left:
the "adiabatic transfer of averaged oscillations" of Froustey, Pitrou & Volpe (arXiv:2008.01074), who find
N_eff to agree with the full equation to 10⁻⁶.

The collision term contains all two-body processes among neutrinos, electrons and positrons with the full
matrix structure and Pauli blocking (their eqs. 2.22-2.25 among neutrinos, appendix A of Bennett et al.,
arXiv:2012.02726, for all of them). The momentum integrals are reduced here to

    I = 4 G_F²/((2π)³ y₁²) ∫dy₂ (y₂/ε₂) ∫dε₃ F(ϱ₁, …, ϱ₄) ∫dQ K(Q),

with Q the size of the momentum that two of the particles have together, or exchange. The matrix element K is
a polynomial of degree four in Q, integrated exactly by three Gauss points. The limits of Q have kinks where
all momenta are along one line. Their positions are known, and the outer integrals are split there.
"""

using LinearAlgebra: diag
using StaticArrays: SMatrix, SVector, SDiagonal

const _Mat3{T} = SMatrix{3,3,T,9}
const _GF = 1.1663787e-11               # MeV⁻²
const _GN = 6.70883e-45                 # MeV⁻²
const _HBAR_MEV_S = 6.582119569e-22
const _MZ = 91.1876e3                   # MeV
const _MW = 80.379e3                    # MeV

"Mixing matrix R₂₃R₁₃R₁₂ from the three sin²θ."
function _pmns(s12², s23², s13²)
    s12, s23, s13 = sqrt.((s12², s23², s13²))
    c12, c23, c13 = sqrt.(1 .- (s12², s23², s13²))
    _Mat3{Float64}(c12 * c13, -s12 * c23 - c12 * s23 * s13, s12 * s23 - c12 * c23 * s13,
        s12 * c13, c12 * c23 - s12 * s23 * s13, -c12 * s23 - s12 * c23 * s13,
        s13, s23 * c13, c23 * c13)
end

"∫dQ (A - Q²)(B - Q²)/4 over the momenta Q shared by the pairs (a, b) and (c, d); `mass` gives ∫dQ (A - Q²)/2."
@inline function _exchange(A, B, a, b, c, d)
    lo, hi = max(abs(a - b), abs(c - d)), min(a + b, c + d)
    hi > lo || return zero(lo), zero(lo)
    h, m = (hi - lo) / 2, (hi + lo) / 2
    r = h * sqrt(3 / 5)
    q1, q2, q3 = (m - r)^2, m^2, (m + r)^2
    h / 36 * (5 * (A - q1) * (B - q1) + 8 * (A - q2) * (B - q2) + 5 * (A - q3) * (B - q3)),
    h / 18 * (5 * (A - q1) + 8 * (A - q2) + 5 * (A - q3))
end

"Momentum nodes, dense where the spectrum bends, and the integration weights of ∫y³ f₀ a dy."
struct _DecouplingGrid
    y::Vector{Float64}
    f0::Vector{Float64}
    w3::Vector{Float64}
    scale::Float64
    step::Float64
end

const _STENCIL = 6
function _DecouplingGrid(n; ymax=30.0, scale=3.0)
    step = asinh(ymax / scale) / n
    y = [scale * sinh(step * i) for i in 1:n]
    g = _DecouplingGrid(y, 1 ./ (exp.(y) .+ 1), zeros(n), scale, step)
    g.w3 .= _moment_weights(g, 3)
    g
end

"Integration weights of ∫yᵖ f₀ a dy."
function _moment_weights(g::_DecouplingGrid, p)
    out = zeros(length(g.y))
    for (zi, wi) in zip(_gauss_rule(400)...)
        q = 25 * (zi + 1)
        first_, c = _stencil(g, q)
        for m in 1:_STENCIL
            out[first_+m-1] += 25 * wi * q^p / (exp(q) + 1) * c[m]
        end
    end
    out
end

"First node and Lagrange weights that interpolate a = ϱ/f₀ at `y`; constant beyond the last node."
@inline function _stencil(g::_DecouplingGrid, y)
    n = length(g.y)
    s = asinh(min(y, g.y[n]) / g.scale) / g.step
    first_ = clamp(floor(Int, s) - _STENCIL ÷ 2 + 1, 1, n - _STENCIL + 1)
    u = s - first_
    first_, ntuple(Val(_STENCIL)) do m
        p = 1.0
        for k in 1:_STENCIL
            k == m || (p *= (u - (k - 1)) / (m - k))
        end
        p
    end
end

"One point of the double integral: weights of the kernels and where to read ϱ₂, ϱ₃, ϱ₄."
struct _Collision
    k1::Float64
    k2::Float64
    e::NTuple{3,Float64}                            # ε₂, ε₃, ε₄ (or y for neutrinos)
    at::NTuple{3,Int}
    c::NTuple{3,NTuple{_STENCIL,Float64}}
end

# Gauss points on the intervals between `edges`. The substitution s²(3-2s) absorbs square roots at the ends.
function _each_node(f, edges, z, w)
    for i in 1:length(edges)-1
        a, b = edges[i], edges[i+1]
        b - a > 1e-12 || continue
        for (zi, wi) in zip(z, w)
            s = (zi + 1) / 2
            f(a + (b - a) * s^2 * (3 - 2s), wi / 2 * (b - a) * 6s * (1 - s))
        end
    end
end
_edges(lo, hi, inner...) = sort!([lo; hi; [clamp(x, lo, hi) for x in inner]])

"ν(1) + e±(2) → ν(3) + e±(4)."
function _scattering_points!(out, g, i, x, (z, w), ymax)
    y1 = g.y[i]
    _each_node(_edges(0.0, ymax, y1, y1 / 2 + x, 8.0, 18.0), z, w) do y2, w2
        ε2 = sqrt(y2^2 + x^2)
        E = y1 + ε2
        inner = (y1 * (ε2 - y2) / (2y1 + ε2 + y2), y1, y1 * (ε2 + y2) / (2y1 + ε2 - y2))
        _each_node(_edges(0.0, E - x, inner...), z, w) do y3, w3
            ε4 = E - y3
            y4 = sqrt(max(ε4^2 - x^2, 0.0))
            s2, _ = _exchange(E^2 - x^2, E^2 - x^2, y1, y2, y3, y4)
            # u channel: p₁·p₄ = p₂·p₃ = (Q² - (y₁-ε₄)² + x²)/2
            A = (y1 - ε4)^2 - x^2
            u2, _ = _exchange(A, A, y1, y4, y2, y3)
            B = (y1 - y3)^2
            _, t1 = _exchange(B, B, y1, y3, y2, y4)     # -p₁·p₃
            s2 + u2 > 0 || return
            weight = w2 * w3 * y2 / ε2
            a3, c3 = _stencil(g, y3)
            push!(out, _Collision(weight * (s2 + u2), weight * x^2 * t1, (ε2, y3, ε4), (1, a3, 1), (c3, c3, c3)))
        end
    end
end

"ν(1) + ν̄(2) → e⁻(3) + e⁺(4)."
function _annihilation_points!(out, g, i, x, (z, w), ymax)
    y1 = g.y[i]
    lo = x^2 / y1
    lo < 2ymax || return
    _each_node(_edges(lo, 2ymax, y1, 2lo, 8.0, 18.0), z, w) do y2, w2
        E = y1 + y2
        E > 2x || return
        v, d = E * sqrt(max(1 - x^2 / (y1 * y2), 0.0)), abs(y1 - y2)
        energy(p) = sqrt(p^2 + x^2)
        _each_node(_edges(x, E - x, energy(abs(v - d) / 2), energy((v + d) / 2),
            E - energy(abs(v - d) / 2), E - energy((v + d) / 2)), z, w) do ε3, w3
            ε4 = E - ε3
            y3, y4 = sqrt(max(ε3^2 - x^2, 0.0)), sqrt(max(ε4^2 - x^2, 0.0))
            A = (y1 - ε3)^2 - x^2
            t2, _ = _exchange(A, A, y1, y3, y2, y4)
            _, s1 = _exchange(E^2, E^2, y1, y2, y3, y4)
            t2 > 0 || return
            a2, c2 = _stencil(g, y2)
            push!(out, _Collision(w2 * w3 * t2, w2 * w3 * x^2 * s1 / 2, (y2, ε3, ε4), (a2, 1, 1), (c2, c2, c2)))
        end
    end
end

"All processes among neutrinos and antineutrinos."
function _self_points!(out, g, i, (z, w), ymax)
    y1 = g.y[i]
    _each_node(_edges(0.0, ymax, y1, 8.0, 18.0), z, w) do y2, w2
        E = y1 + y2
        _each_node(_edges(0.0, E, y1, y2), z, w) do y3, w3
            y4 = E - y3
            s2, _ = _exchange(E^2, E^2, y1, y2, y3, y4)
            A = (y1 - y4)^2
            u2, _ = _exchange(A, A, y1, y4, y2, y3)
            (a2, c2), (a3, c3), (a4, c4) = _stencil(g, y2), _stencil(g, y3), _stencil(g, y4)
            push!(out, _Collision(w2 * w3 * s2, w2 * w3 * u2, (y2, y3, y4), (a2, a3, a4), (c2, c3, c4)))
        end
    end
end

@inline function _read(a::Vector{<:_Mat3}, first_, c, y)
    @inbounds s = c[1] * a[first_]
    @inbounds for m in 2:_STENCIL
        s += c[m] * a[first_+m-1]
    end
    s / (exp(y) + 1)
end
@inline _twice_symmetric(A) = A + A'
@inline _with_trace(A) = A + sum(A[k, k] for k in 1:3) * one(A)

"""
Sum of G_F-independent collision terms at node `i` from electrons at the temperature z/a, without 4/((2π)³y₁²). `a` are the spectra
of the particles themselves and `b` those of their antiparticles. Electrons and positrons are equally many.
"""
function _electron_collisions(scattering, annihilation, a, b, ϱ1, z, GL, GR)
    I1 = one(ϱ1)
    total = zero(ϱ1) * z
    fe(ε) = 1 / (exp(ε / z) + 1)
    for p in scattering
        f2, f4 = fe(p.e[1]), fe(p.e[3])
        ϱ3 = _read(a, p.at[2], p.c[2], p.e[2])
        gain, loss = f4 * (1 - f2), f2 * (1 - f4)
        # G ϱ₃ G' (1 - ϱ₁) f₄(1-f₂) - ϱ₁ G'(1 - ϱ₃) G f₂(1-f₄)
        term(A, B) = gain * (A * ϱ3 * B * (I1 - ϱ1)) - loss * (ϱ1 * B * (I1 - ϱ3) * A)
        total += p.k1 * (term(GL, GL) + term(GR, GR)) + p.k2 * (term(GR, GL) + term(GL, GR))
    end
    for p in annihilation
        f3, f4 = fe(p.e[2]), fe(p.e[3])
        ϱ2 = _read(b, p.at[1], p.c[1], p.e[1])
        gain, loss = f3 * f4, (1 - f3) * (1 - f4)
        term(A, B) = gain * (A * (I1 - ϱ2) * B * (I1 - ϱ1)) - loss * (A * ϱ2 * B * ϱ1)
        total += p.k1 * (term(GL, GL) + term(GR, GR)) + p.k2 * (term(GR, GL) + term(GL, GR))
    end
    _twice_symmetric(total)
end

function _self_collisions(points, a, b, ϱ1)
    I1 = one(ϱ1)
    total = zero(ϱ1)
    n1 = I1 - ϱ1
    for p in points
        ϱ2, ϱ3, ϱ4 = (_read(a, p.at[k], p.c[k], p.e[k]) for k in 1:3)
        ϱb2, ϱb4 = a === b ? (ϱ2, ϱ4) : (_read(b, p.at[1], p.c[1], p.e[1]), _read(b, p.at[3], p.c[3], p.e[3]))
        n2, n3, n4, nb2, nb4 = I1 - ϱ2, I1 - ϱ3, I1 - ϱ4, I1 - ϱb2, I1 - ϱb4
        total += p.k1 * (n1 * ϱ3 * _with_trace(n2 * ϱ4) - ϱ1 * n3 * _with_trace(ϱ2 * n4))
        total += p.k2 * (n1 * nb2 * _with_trace(ϱb4 * ϱ3) - ϱ1 * ϱb2 * _with_trace(nb4 * n3) +
                         n1 * ϱ3 * _with_trace(ϱb4 * nb2) - ϱ1 * n3 * _with_trace(nb4 * ϱb2))
    end
    _twice_symmetric(total) / 4
end

# --- the evolution ---------------------------------------------------------------------------

"Everything about the plasma, with the relics in equilibrium, as splines in ln T: ρ/T⁴, P/T⁴ and (ρ + P)/T⁴ of the electrons and positrons."
struct _Plasma{S}
    ρ::S
    P::S
    e::S
end
function _Plasma(Tmin, Tmax; order, n=300, thermal=ThermalRelic[])
    lnT = range(log(Tmin), log(Tmax); length=n)
    columns = zeros(3, n)
    Threads.@threads for i in 1:n
        T = exp(lnT[i])
        columns[:, i] .= (_ρ_plasma(T; order), _P_plasma(T; order), _ρ_epm(T) + _P_epm(T)) ./ T^4
        for r in thermal
            columns[1:2, i] .+= _relic_gas(r, T)
        end
    end
    _Plasma((_smooth_table(lnT, columns[k, :]) for k in 1:3)...)
end

struct _DecouplingProblem{P,Q}
    grid::_DecouplingGrid
    plasma::P
    U::_Mat3{Float64}                 # vacuum mixing
    M²::SVector{3,Float64}            # MeV²
    oscillations::Bool
    GL::SDiagonal{3,Float64}
    GR::SDiagonal{3,Float64}
    rule::Q
    self::Vector{Vector{_Collision}}
    scattering::Vector{Vector{_Collision}}
    annihilation::Vector{Vector{_Collision}}
    at::Base.RefValue{Float64}        # the x of the electron points
    Γ::Vector{Float64}                # decay rates of the relics out of equilibrium, MeV
end

"ϱ/f₀ in the flavour basis from the averaged occupations, and the basis itself, at every momentum."
function _flavour_matrices(d::_DecouplingProblem, u, x, T)
    g, n = d.grid, length(d.grid.y)
    diagonal(i) = SDiagonal(1 + u[3i-2], 1 + u[3i-1], 1 + u[3i])
    basis = fill(one(_Mat3{Float64}), n)
    if d.oscillations
        Tcm = _ME_MEV / x
        vacuum = d.U * SDiagonal(d.M²) * d.U'
        electrons = SDiagonal(d.plasma.e(log(T)) * T^4 / _MW^2, 0.0, 0.0)
        neutrinos = zero(_Mat3{Float64})
        # the neutrinos' own potential depends on the basis, weakly
        for _ in 1:3
            for i in 1:n
                p = g.y[i] * Tcm
                H = vacuum / 2p - 2sqrt(2) * _GF * p * (electrons + neutrinos)
                basis[i] = _Mat3{Float64}(eigen(Symmetric((H + H') / 2)).vectors)
            end
            E = sum(g.w3[i] * (basis[i] * _value.(diagonal(i)) * basis[i]') for i in 1:n) * Tcm^4 / π^2
            neutrinos = 4 / 3 * E / _MZ^2
        end
    end
    basis, [_Mat3{eltype(u)}(basis[i] * diagonal(i) * basis[i]') for i in 1:n]
end

function _electron_points!(d::_DecouplingProblem, x)
    d.at[] == x && return
    Threads.@threads :greedy for i in eachindex(d.grid.y)
        ymax = max(d.grid.y[end], 30.0)
        _scattering_points!(empty!(d.scattering[i]), d.grid, i, x, d.rule, ymax)
        _annihilation_points!(empty!(d.annihilation[i]), d.grid, i, x, d.rule, ymax)
    end
    d.at[] = x
end

# u = (ϱ/f₀ - 1 on the diagonal in the oscillation basis, three per momentum; ln z; ρ_X x³ of each decaying
# relic, MeV⁴), against ln x
function _decoupling_rhs!(du, u, d::_DecouplingProblem, lnx)
    x, g, n = exp(lnx), d.grid, length(d.grid.y)
    z = exp(u[3n+1])
    Tcm = _ME_MEV / x
    T = z * Tcm
    _electron_points!(d, x)
    basis, a = _flavour_matrices(d, u, x, _value(T))
    lnT = log(T)
    ρ, P = T^4 * d.plasma.ρ(lnT), T^4 * d.plasma.P(lnT)
    dρ = T^4 * (4 * d.plasma.ρ(lnT) + Interpolations.gradient(d.plasma.ρ, lnT)[1])        # dρ/dlnT
    ρν = Tcm^4 / π^2 * sum(g.w3[i] * sum(a[i][k, k] for k in 1:3) for i in 1:n)
    ρX = @view(u[3n+2:end]) ./ x^3
    H = sqrt(8π * _GN / 3 * (ρ + ρν + sum(ρX)))
    Threads.@threads :greedy for i in 1:n
        ϱ1 = a[i] * g.f0[i]
        C = _electron_collisions(d.scattering[i], d.annihilation[i], a, a, ϱ1, z, d.GL, d.GR) +
            _self_collisions(d.self[i], a, a, ϱ1)
        rate = 4 * _GF^2 * Tcm^5 / ((2π)^3 * g.y[i]^2) / (H * g.f0[i])
        B = basis[i]' * C * basis[i]
        for k in 1:3
            du[3i-3+k] = rate * B[k, k]
        end
    end
    Q = Tcm^4 / π^2 * sum(g.w3[i] * (du[3i-2] + du[3i-1] + du[3i]) for i in 1:n)          # over H
    heat = sum(d.Γ .* ρX) / H
    du[3n+1] = 1 - (3 * (ρ + P) + Q - heat) / dρ
    du[3n+2:end] .= .-d.Γ ./ H .* @view(u[3n+2:end])
    nothing
end

"""
    neutrino_decoupling(; oscillations = true, sin²θ12 = 0.318, sin²θ23 = 0.574, sin²θ13 = 0.022,
        Δm²21 = 7.50e-5, Δm²31 = 2.55e-3, couplings = (0.727, -0.273, 0.233), order = 3, T_start = 20.0, T_end = 0.01, n = 40, relics = ())

Neutrino decoupling with the full momentum-dependent collision integrals and flavour oscillations, as a
[`FlavorDensityHistory`](@ref). Nothing is fitted or read from a table. `qke_neff` of the result
is N_eff, and `bbn(qke_history = …)` uses the spectra.

The mass differences are in eV²; the inverted ordering has Δm²31 < 0. `couplings` are those of electrons to ν_e
(left-handed), to ν_μ and ν_τ (left-handed), and to all of them (right-handed), at zero momentum transfer. The
defaults are the values of Bennett et al. (their table 1). `order` is that of the QED pressure, see
[`qed_pressure`](@ref). `n` is the number of momenta. `T_start` and `T_end` are in MeV; the first is a temperature of the
plasma, the second the comoving one that falls as 1/a, and the plasma ends 1.4 times hotter. QED corrections to the weak rates themselves are not
included; Froustey et al. quote an estimate of -0.001 in N_eff for them.

[`asymmetric_neutrino_decoupling`](@ref) does the same with a lepton asymmetry.

`relics` are new particles that heat the electrons and photons, each a [`ThermalRelic`](@ref) or a
[`DecayingRelic`](@ref). They lower N_eff, and `bbn(qke_history = …)` includes their energy density and the dilution of the
baryons. T_start must be high enough for the neutrinos to be in equilibrium, and the relics must be gone at T_end.

It takes about a minute on many cores; [`standard_qke_history`](@ref) holds the result for the default parameters.
"""
function neutrino_decoupling(; oscillations=true, sin²θ12=0.318, sin²θ23=0.574, sin²θ13=0.022,
    Δm²21=7.50e-5, Δm²31=2.55e-3, couplings=(0.727, -0.273, 0.233), order=3, T_start=20.0, T_end=0.01, n=40, points=16,
    reltol=1e-7, abstol=1e-9, relics=())
    thermal = ThermalRelic[r for r in relics if r isa ThermalRelic]
    decaying = DecayingRelic[r for r in relics if r isa DecayingRelic]
    length(thermal) + length(decaying) == length(relics) ||
        throw(ArgumentError("relics must be ThermalRelic or DecayingRelic"))
    for r in thermal
        r.m > 25T_end || throw(ArgumentError("a relic of $(r.m) MeV is still there at T_end = $T_end MeV"))
    end
    g = _DecouplingGrid(n)
    empty_ = () -> [_Collision[] for _ in 1:n]
    rule = _gauss_rule(points)
    d = _DecouplingProblem(g, _Plasma(T_end / 2, 2T_start; order, thermal), _pmns(sin²θ12, sin²θ23, sin²θ13),
        SVector(0.0, Δm²21, Δm²31) .* 1e-12, oscillations,
        SDiagonal(couplings[1], couplings[2], couplings[2]), SDiagonal(couplings[3], couplings[3], couplings[3]),
        rule, empty_(), empty_(), empty_(), Ref(NaN), [_HBAR_MEV_S / r.τ for r in decaying])
    for i in 1:n
        _self_points!(d.self[i], g, i, rule, g.y[end])
    end
    # a T = 1 for massless electrons when the relics in equilibrium are gone; until T_start the entropy
    # a³(ρ + P)/T is conserved
    entropy(T) = (_ρ_plasma(T; order) + _P_plasma(T; order)) / T^4 + 3 * 7π^2 / 90
    entropy_start = entropy(T_start) + sum(r -> sum(_relic_gas(r, T_start)), thermal; init=0.0)
    z0 = cbrt(entropy(2000.0) / entropy_start)
    u0 = zeros(3n + 1 + length(decaying))
    for i in 1:n
        # (e^y + 1)/(e^{y/z} + 1) - 1
        u0[3i-2:3i] .= expm1(g.y[i] * (1 - 1 / z0)) / (1 + exp(-g.y[i] / z0))
    end
    u0[3n+1] = log(z0)
    x0 = _ME_MEV * z0 / T_start
    ρ0 = T_start^4 * (d.plasma.ρ(log(T_start)) + 3 * 7π^2 / 120)
    ρX0 = [r.mY * entropy_start * T_start^3 for r in decaying]
    t0 = 1 / 2sqrt(8π * _GN / 3 * (ρ0 + sum(ρX0)))                       # 1/2H, 1/MeV
    u0[3n+2:end] .= ρX0 .* x0^3 .* exp.(-d.Γ .* t0)
    function jac!(J, u, d, t)
        # four derivatives at a time: larger blocks of 3×3 products take the compiler very long
        rhs = (du, v) -> _decoupling_rhs!(du, v, d, t)
        ForwardDiff.jacobian!(J, rhs, similar(u), u, ForwardDiff.JacobianConfig(rhs, u, u, ForwardDiff.Chunk{4}()))
    end
    f = ODEFunction(_decoupling_rhs!; jac=jac!)
    span = log.((x0, _ME_MEV / T_end))
    sol = _finished(solve(ODEProblem(f, u0, span, d), KenCarp4(); reltol, abstol,
            saveat=range(span...; length=250)), "neutrino decoupling")

    x, z = exp.(sol.t), [exp(u[3n+1]) for u in sol.u]
    nt = length(x)
    # the levels of H are ordered by mass when the plasma is gone
    state = sortperm(d.M²)
    rho, matter = zeros(ComplexF64, nt, n, 3, 3), zeros(nt, n, 3)
    N_eff = zeros(nt)
    for (j, u) in enumerate(sol.u)
        _, a = _flavour_matrices(d, u, x[j], z[j] * _ME_MEV / x[j])
        for i in 1:n
            rho[j, i, :, :] .= g.f0[i] .* a[i]
            # without oscillations until today the mass states hold the projections of the flavours
            matter[j, i, state] .= g.f0[i] .* (d.oscillations ? 1 .+ u[3i-2:3i] : diag(d.U' * a[i] * d.U)[state])
        end
        energy = sum(g.w3[i] * sum(a[i][k, k] for k in 1:3) for i in 1:n) / π^2
        N_eff[j] = energy / (π^2 / 15 * z[j]^4) / (7 / 8 * (4 / 11)^(4 / 3))
    end
    isempty(relics) &&
        return FlavorDensityHistory(x, g.y, z, ones(nt), rho, matter, N_eff, g.w3 ./ g.f0, "Cosmic.neutrino_decoupling")
    Tγ = _ME_MEV .* z ./ x
    ρX = [sum(r -> _relic_gas(r, Tγ[j])[1], thermal; init=0.0) * Tγ[j]^4 + sum(sol.u[j][3n+2:end]) / x[j]^3 for j in 1:nt]
    ρX[end] < 1e-6 * Tγ[end]^4 || throw(ArgumentError("a relic is still there at T_end = $T_end MeV: lower T_end"))
    FlavorDensityHistory(x, g.y, z, ones(nt), rho, matter, N_eff, g.w3 ./ g.f0, "Cosmic.neutrino_decoupling", ρX)
end

# --- the shipped solution ------------------------------------------------------------------------

const _STANDARD_QKE_FILE = joinpath(@__DIR__, "..", "data", "neutrino_qke", "standard.dat")

"Solve with the default parameters and write the history that the package ships."
function generate_standard_qke(; file=_STANDARD_QKE_FILE, kwargs...)
    h = neutrino_decoupling(; reltol=1e-9, abstol=1e-11, points=24, kwargs...)
    f0 = _qke_fd0.(h.y)
    open(file, "w") do io
        println(io, "# Neutrino decoupling in the Standard Model, from Cosmic.generate_standard_qke().")
        println(io, "# Line 1: 0 0 0, the momenta y. Line 2: 0 0 0, the weights of the integral of y^3 f dy. Then, for every x:")
        println(io, "# x  z  N_eff  and, for every y, rho/f0 - 1: ee, mumu, tautau, emu, etau, mutau, and nu1, nu2, nu3")
        spread(v) = join(vec([string(v[i], " 0"^8) for i in eachindex(v)]), " ")
        println(io, "0 0 0 ", spread(h.y))
        println(io, "0 0 0 ", spread(h.momentum_weights))
        for j in eachindex(h.x)
            print(io, h.x[j], " ", h.z[j], " ", h.neff[j])
            for i in eachindex(h.y)
                r = real.(h.rho[j, i, :, :]) ./ f0[i]
                values = (r[1, 1] - 1, r[2, 2] - 1, r[3, 3] - 1, r[1, 2], r[1, 3], r[2, 3],
                    (h.mass_occupation[j, i, :] ./ f0[i] .- 1)...)
                foreach(v -> print(io, " ", round(v; digits=10)), values)
            end
            println(io)
        end
    end
    h
end

function _read_standard_qke(file)
    t = Matrix{Float64}(readdlm(file; comments=true, comment_char='#'))
    n = (size(t, 2) - 3) ÷ 9
    column(i, c) = 3 + 9 * (i - 1) + c
    y, weights = t[1, column.(1:n, 1)], t[2, column.(1:n, 1)]
    t = t[3:end, :]
    f0 = _qke_fd0.(y)
    rho, mass = zeros(ComplexF64, size(t, 1), n, 3, 3), zeros(size(t, 1), n, 3)
    for i in 1:n
        for (c, (a, b)) in enumerate(((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3)))
            rho[:, i, a, b] .= rho[:, i, b, a] .= f0[i] .* ((a == b) .+ t[:, column(i, c)])
        end
        for a in 1:3
            mass[:, i, a] .= f0[i] .* (1 .+ t[:, column(i, 6 + a)])
        end
    end
    FlavorDensityHistory(t[:, 1], y, t[:, 2], ones(size(t, 1)), rho, mass, t[:, 3], weights, "Cosmic.neutrino_decoupling")
end

include_dependency(_STANDARD_QKE_FILE)
const _STANDARD_QKE = _read_standard_qke(_STANDARD_QKE_FILE)
