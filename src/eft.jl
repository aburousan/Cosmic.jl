"""
Effective Field Theory of Large-Scale Structure — 1-loop matter power spectrum.

Unlike halofit/HMcode this is not a fit: it is standard perturbation theory. The
non-linear density is expanded order by order in the linear field (eq 25-27 of
Ivanov 2022, arXiv:2212.08488), and the power spectrum to one loop is

    P_1loop(k) = P_lin(k) + P₂₂(k) + P₁₃(k)                                (eq 30)

with the two loop integrals built from the SPT mode-coupling kernels F₂, F₃:

    P₂₂(k) = 2 ∫ d³q/(2π)³ [F₂(q, k-q)]² P_lin(q) P_lin(|k-q|)             (eq 32)
    P₁₃(k) = 6 P_lin(k) ∫ d³q/(2π)³ F₃(k, q, -q) P_lin(q)

After the azimuthal angle is done analytically these reduce to the standard
Makino-Sasaki-Suto / Scoccimarro closed-form kernels — a 2-D integral for P₂₂ and
a 1-D integral for P₁₃, evaluated here directly by quadrature over the linear
spectrum. (FFTLog would be faster; direct quadrature is transparent and easy to
cross-check against published loop integrals, which is the point at this stage.)

Perturbation theory alone is UV-sensitive: P₁₃ pulls in short-scale modes it has
no business describing. EFT cures this with a counterterm — the effective sound
speed / viscosity c_s² — that absorbs the UV dependence:

    P_EFT(k) = P_lin(k) + P₂₂(k) + P₁₃(k) - 2 c_s² k² P_lin(k)             (eq ~45)

`c_s²` is a free parameter (fit to data, not predicted); it is exposed, never
hardcoded. Long wavelengths move the BAO wiggle around and smear it, which is resummed (eqs 109-110).
Valid for k ≲ 0.3 h/Mpc — mildly non-linear / BAO scales (DESI, Euclid).

The kernels are those of an Einstein–de Sitter universe with the growth of ΛCDM, good to a few 10⁻³, for one fluid: massive
neutrinos enter through the linear spectrum only, and modified gravity changes the kernels. Shot noise and the
stochastic term ∝ k⁴ are not included.
"""

using QuadGK: quadgk

# --- SPT one-loop kernels (closed forms after the azimuthal integral) --------

"""
P₁₃ angular kernel: the ∫dΩ_q of 6 F₃(k,q,-q) reduces to this rational-plus-log
function of r = q/k (Makino, Sasaki & Suto 1992). Returns the bracket such that
P₁₃(k) = (k³/4π²) P_lin(k) ∫₀^∞ dr P_lin(kr) · f₁₃(r).
"""
function _f13(r)
    if abs(r - 1) < 1e-5
        # r→1: (r²-1)³ kills the log divergence, so the log term → 0; the rest is a polynomial in 1/r² and r²
        return (-88 + 8 * (r - 1)) / 252
    elseif r < 5e-3
        # r→0: the 1/r² of the log term cancels the explicit 12/r²; leading -168.
        return (-168 + (928 / 5) * r^2) / 252
    elseif r > 10
        # r→∞: the polynomial and the logarithm cancel through O(r⁴), so the direct
        # form loses four powers of r to roundoff (at r = 1e4 it returns +468
        # instead of -0.387). Expanding 2·atanh(1/r) in s = 1/r² and cancelling the
        # leading powers by hand leaves this convergent series, exact to roundoff.
        s = 1 / r^2
        acc = -158 + 12s
        sn = 1.0
        for n in 2:12
            c = 7 / (2n + 1) - 19 / (2n - 1) + 15 / (2n - 3)
            n >= 3 && (c -= 1 / (2n - 5))
            n >= 4 && (c -= 2 / (2n - 7))
            acc += 6c * sn
            sn *= s
        end
        return acc / 252
    end
    logterm = (3 / r^3) * (r^2 - 1)^3 * (7r^2 + 2) * log(abs((1 + r) / (1 - r)))
    (12 / r^2 - 158 + 100r^2 - 42r^4 + logterm) / 252
end

"""
[F₂(q, k-q)]² with q = kr and x = q̂·k̂ (Ivanov eq 28, the exact symmetric SPT
kernel). With q₁=q, q₂=k-q, D=|k-q|²/k²=1+r²-2rx:
    μ₁₂ = q̂₁·q̂₂ = (x - r)/√D,   q₁/q₂ = r/√D,   q₂/q₁ = √D/r
    F₂ = 5/7 + (1/2) μ₁₂ (q₁/q₂ + q₂/q₁) + (2/7) μ₁₂²
Returns [F₂]² so that
    P₂₂(k) = (k³/2π²) ∫₀^∞ r² dr ∫_{-1}^1 dx [F₂]² P_lin(kr) P_lin(k√D).
"""
function _f22sq(r, x)
    D = 1 + r^2 - 2r * x
    D < 1e-12 && return 0.0
    μ = (x - r) / sqrt(D)
    q1q2 = r / sqrt(D)            # q₁/q₂
    q2q1 = sqrt(D) / r            # q₂/q₁
    F2 = 5 / 7 + 0.5 * μ * (q1q2 + q2q1) + (2 / 7) * μ^2
    F2^2
end

# --- loop integrals ----------------------------------------------------------

"""
    p13(P, k; rtol = 1e-6)

The P₁₃ one-loop integral (Mpc³) at wavenumber `k` (1/Mpc), built from the linear
[`MatterPowerSpectrum`](@ref) `P` over its range of k. Negative, as it should be at high k. Modes above the
end of `P` are missing. Their contribution is ∝ k²P(k), the form of the counterterm.
"""
function p13(P::MatterPowerSpectrum, k; rtol=1e-6)
    lo, hi = first(P.logk), last(P.logk)
    integrand(x) = (q = exp(x); power(P, q) * _f13(q / k) * q / k)
    # the logarithm of f₁₃ varies sharply at q = k
    k^3 / (4π^2) * power(P, k) * quadgk(integrand, _loop_segments(lo, hi, log(k))...; rtol)[1]
end

"""
    p22(P, k; rtol = 1e-5)

The P₂₂ one-loop integral (Mpc³) at `k` (1/Mpc). Positive.
"""
function p22(P::MatterPowerSpectrum, k; rtol=1e-5)
    lo, hi = first(P.logk), last(P.logk)
    # q = kr and p = |k - q| = ky, with x = (1+r²-y²)/2r and dx = -(y/r)dy. In y the turnover of the second
    # spectrum stays at one place. The integrand is symmetric in q and p, so p ≤ q is half of it, and
    # q ≥ k/2 there.
    outer(u) = begin
        r = exp(u) / k
        a, b = max(log(k * abs(1 - r)), lo), min(log(k * min(1 + r, r)), hi)
        a < b || return zero(power(P, k))
        inner(v) = (y = exp(v) / k; _f22sq(r, (1 + r^2 - y^2) / 2r) * power(P, exp(v)) * y^2)
        r^2 * power(P, exp(u)) * quadgk(inner, range(a, b; length=2 + floor(Int, (b - a) / 3))...; rtol)[1]
    end
    k^3 / π^2 * quadgk(outer, _loop_segments(max(lo, log(k / 2)), hi, log(k))...; rtol)[1]
end

"Integration limits in ln q with a break at `x`, where the integrands are not smooth."
_loop_segments(lo, hi, x) = lo < x < hi ? (lo, x, hi) : (lo, hi)

# --- IR resummation ----------------------------------------------------------

"""
    _bao_damping(Ps, rd)

Σ² = (1/6π²)∫₀^{k_S} dq P_s(q)[1 - j₀(q r_d) + 2 j₂(q r_d)] in Mpc² (Ivanov eq 109), with the smooth spectrum and
k_S = 0.2 h/Mpc.
"""
function _bao_damping(Ps::MatterPowerSpectrum, rd)
    ks = 0.2 * _value(Ps.cosmo.h)
    kmin = exp(first(Ps.logk))
    j0(x) = x < 1e-4 ? 1 - x^2 / 6 : sin(x) / x
    j2(x) = x < 1e-2 ? x^2 / 15 : (3 / x^2 - 1) * sin(x) / x - 3 * cos(x) / x^2
    quadgk(q -> power(Ps, q) * (1 - j0(q * rd) + 2 * j2(q * rd)), kmin, ks; rtol=1e-6)[1] / (6π^2)
end

"`P` times a factor at each of its nodes."
function _rescaled(P::MatterPowerSpectrum, factor)
    δ = P.δm .* sqrt.(factor)
    MatterPowerSpectrum(P.cosmo, P.z, P.logk, δ, TransferTable(P.logk, δ))
end

"""
P_s/P at the nodes of `P`. The smooth spectrum is that of Eisenstein & Hu without wiggles times the ratio of `P` to it,
smoothed in ln k with a Gaussian of width 0.25. A straight line is fitted under the Gaussian, so that the
ends of the grid are not biased.
"""
function _smooth_over_linear(P::MatterPowerSpectrum; width=0.25)
    c, lo, hi = P.cosmo, first(P.logk), last(P.logk)
    ratio(x) = (k = exp(x); log(power(P, k) / (k^c.n_s * _eh_nowiggle(c, k)^2)))
    u = range(lo, hi; length=max(2, ceil(Int, 25 * (hi - lo) / width)))
    y = ratio.(u)
    map(P.logk) do x
        w = [exp(-((v - x) / width)^2 / 2) for v in u]
        m0, m1, m2 = sum(w), sum(w .* (u .- x)), sum(w .* (u .- x) .^ 2)
        exp((m2 * sum(w .* y) - m1 * sum(w .* (u .- x) .* y)) / (m0 * m2 - m1^2) - ratio(x))
    end
end

# --- the model ---------------------------------------------------------------

struct EFTSpectrum{P<:MatterPowerSpectrum,S,T<:Real}
    lin::P             # input of the loops: P_s + e^{-k²Σ²}P_w, or the linear spectrum itself
    smooth::S          # P_s, or nothing without resummation
    cs2::T             # counterterm c_s² [Mpc²]
    Σ2::T              # BAO damping [Mpc²]
end

"""
    eft_power(P; cs2 = 0.0, ir_resum = true, rd = 100/h)

Build the 1-loop EFT spectrum on a linear [`MatterPowerSpectrum`](@ref). `cs2` is
the effective sound-speed counterterm in Mpc² (a free parameter — fit it to data;
0 gives pure 1-loop SPT). `ir_resum` applies the resummation of the BAO wiggle, with the sound horizon
`rd` in Mpc ([`r_drag`](@ref)); it needs the spectrum from k = 0.005 to 0.2h/Mpc. Evaluate with [`power`](@ref).
"""
function eft_power(P::MatterPowerSpectrum; cs2=0.0, ir_resum=true, rd=100.0 / P.cosmo.h)
    ir_resum || return EFTSpectrum(P, nothing, promote(cs2, 0.0)...)
    lo, hi = exp(first(P.logk)), exp(last(P.logk))
    lo <= 0.005 && hi >= 0.2 * P.cosmo.h || throw(ArgumentError(
        "the damping of the BAO is an integral from k = 0.005 to 0.2h/Mpc, and the spectrum covers $lo to $hi: widen it, or pass ir_resum = false"))
    s = _smooth_over_linear(P)
    Ps = _rescaled(P, s)
    Σ2 = _bao_damping(Ps, rd)
    resummed = _rescaled(P, @. s + exp(-exp(2P.logk) * Σ2) * (1 - s))
    EFTSpectrum(resummed, Ps, promote(cs2, Σ2)...)
end

"""
    power(eft, k)

1-loop EFT matter power spectrum P(k) in Mpc³ at `k` (1/Mpc). With L = P_s + e^{-k²Σ²}P_w,

    P = L + k²Σ² e^{-k²Σ²}P_w + P₂₂[L] + P₁₃[L] - 2c_s²k² L

(Ivanov eq 110). The second term takes back the part of the damping that the loops contain already.
"""
function power(eft::EFTSpectrum, k)
    L = power(eft.lin, k)
    wiggle = eft.smooth === nothing ? zero(L) : L - power(eft.smooth, k)
    L + k^2 * eft.Σ2 * wiggle + p22(eft.lin, k) + p13(eft.lin, k) - 2 * eft.cs2 * k^2 * L
end
