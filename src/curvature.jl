"""
Exact constant-curvature geometry used by the perturbation and transfer layers.

We use the CLASS/Hu--Seljak--White--Zaldarriaga convention

    K = -Omega_k H0^2,

so K>0 is a closed three-sphere and K<0 an open three-hyperboloid.  The
hyperspherical Bessel functions below solve the radial Laplacian eigenproblem
itself.  In particular, this file intentionally has no large-nu replacement by
ordinary spherical Bessel functions: weak curvature is recovered only as the
continuous K -> 0 limit of the curved equations.
"""

@inline spatial_curvature_K(c::Cosmology) =
    -Ω_k(c) * Constants.H0_in_invMpc(c.h)^2

"""
    _curvature_streaming(K, k, ell, m=0)

The free-streaming coefficient `sqrt(q^2 - K*ell^2)/k` of the optimal hierarchy
(arXiv:2005.12119 eq. 20), whose recursion coefficients are the m-independent
`0-kappa_j^0`.  The eigenvalue relation is m-dependent, however:

    q^2 = k^2 + (1 + |m|) K,

so the harmonic wavenumber `k` handed in by the scalar (m=0), vector (m=1) and
tensor (m=2) drivers refers to a different `q` in each case.  Passing `m` is
what keeps that conversion exact; hard-coding the scalar relation costs 2K for
tensors, which is a double-digit error on the coefficient at the smallest q.
"""
@inline function _curvature_streaming(K, k, ell, m::Integer=0)
    r = 1 + K * ((1 + abs(m)) - ell^2) / k^2
    # Closed eigenmodes have a finite angular tower.  Roundoff at its endpoint
    # can move r slightly off zero; a genuinely negative value means that
    # this multipole does not exist for the selected eigenmode.
    r > 1e-12 ? sqrt(r) : zero(r)
end

"""
sin(√K x)/√K and cos(√K x), for negative `K` with hyperbolic functions. Near `K = 0` both are power
series in K x², which carry derivatives with respect to curvature through flat space.
"""
@inline _sinK(K, x) = (y = K * x^2; abs(_value(y)) < 1e-2 ? x * evalpoly(-y, _SINK) :
    K > 0 ? (s = sqrt(K); sin(s * x) / s) : (s = sqrt(-K); sinh(s * x) / s))
@inline _cosK(K, x) = (y = K * x^2; abs(_value(y)) < 1e-2 ? evalpoly(-y, _COSK) :
    K > 0 ? cos(sqrt(K) * x) : cosh(sqrt(-K) * x))
@inline _cotK(K, x) = _cosK(K, x) / _sinK(K, x)
"The smallest x with `_sinK(K, x) = s`."
@inline _asinK(K, s) = (y = K * s^2; abs(_value(y)) < 1e-2 ? s * evalpoly(y, _ASINK) :
    K > 0 ? (r = sqrt(K); asin(r * s) / r) : (r = sqrt(-K); asinh(r * s) / r))
const _SINK = ntuple(n -> 1 / factorial(2n - 1), 8)
const _COSK = ntuple(n -> 1 / factorial(2n - 2), 8)
const _ASINK = ntuple(n -> binomial(2n - 2, n - 1) / 4.0^(n - 1) / (2n - 1), 9)

@inline _curvature_cot_closure(K, k, eta) = iszero(K) ? inv(k * eta) : _cotK(K, eta) / k

"√(q² - Kℓ²), zero at the end of the tower of a closed mode."
@inline _mode_root(K, q, ell) = (r = q^2 - K * ell^2; r > 1e-12 * q^2 ? sqrt(r) : zero(r))

"Whether space is closed. The value decides: a zero that carries a derivative also compares as positive."
@inline _closed(K) = _value(K) > 0

"Number β = q/√K of a closed mode."
@inline _mode_number(K, q) = _value(q) / sqrt(_value(K))

"""
    _hyperspherical_bessels(K, q, lmax, r)

Return `(Phi, dPhi, d2Phi)` for all `0:lmax` at the distance `r`, where

    Phi'' + 2 cot_K(r) Phi' + [q^2 - K - ell(ell+1)/sin_K(r)^2] Phi = 0.

`K`, `q` and `r` may be in any common unit of length. Below the turning point we use
Miller's stable backward recurrence, normalized by the analytic monopole or dipole.  Above it we use
the forward recurrence.  In a closed model beta = q/sqrt(K) is an integer and the tower
terminates at ell=beta-1 exactly.
"""
function _hyperspherical_bessels(K::Real, q::Real, lmax::Int, r::Real)
    q > 0 || throw(ArgumentError("the hyperspherical wavenumber must be positive"))
    lmax >= 0 || throw(ArgumentError("lmax must be nonnegative"))
    x, b, _ = promote(float(r), float(q), float(K))
    Phi = zeros(typeof(x), lmax + 1)
    # Closed eigenmodes terminate at ell=beta-1.  Zero initialisation makes
    # that exact termination explicit for the derivative arrays as well.
    dPhi, d2Phi = zero(Phi), zero(Phi)

    closed = _closed(K)
    beta = closed ? _mode_number(K, q) : 0.0
    if closed
        abs(beta - round(beta)) <= 2e-10 * max(beta, 1) && round(beta) >= 1 || throw(ArgumentError(
            "closed hyperspherical modes require integer beta; got beta=$beta"))
        # every mode is even or odd about the equator, and the recurrences are for the near side
        across = π / sqrt(K) - x
        if across < x
            across >= -1e-12 * x || throw(ArgumentError("the distance $r is beyond the antipode of a closed space"))
            Phi, dPhi, d2Phi = _hyperspherical_bessels(K, q, lmax, max(across, zero(across)))
            for ell in 0:lmax
                sign = iseven(round(Int, beta) - 1 - ell) ? 1 : -1
                Phi[ell+1] *= sign
                dPhi[ell+1] *= -sign
                d2Phi[ell+1] *= sign
            end
            return Phi, dPhi, d2Phi
        end
    end

    # Frobenius solution at the regular origin.  Recurrences determine a tiny
    # Phi_l by cancellation when beta*chi << 1; the spin-2 projectors then divide
    # by sin_K(chi)^2 and magnify that roundoff catastrophically.
    # Phi_l = u/sin_K(x) with u'' = (l(l+1)/sin_K² - b²) u; the series of u and of x/sin_K up to x⁶.
    if abs(b * x) < 0.1 && abs(K) * x^2 < 0.01
        # the leading term x^ℓ Π √(b²-Kj²)/(2j+1) and the same divided by x and x², products that hold at x = 0
        lead, lead1, lead2 = one(x), zero(x), zero(x)
        for ell in 0:lmax
            if ell > 0
                f = _mode_root(K, b, ell) / (2ell + 1)
                lead2, lead1, lead = lead1 * f, lead * f, lead * f * x
            end
            L = ell * (ell + 1)
            s = b^2 - L * K / 3
            c2 = -s / (2 * (2ell + 3))
            c4 = (L * K^2 / 15 - s * c2) / (4 * (2ell + 5))
            c6 = (2L * K^3 / 189 + L * K^2 / 15 * c2 - s * c4) / (6 * (2ell + 7))
            a2 = c2 + K / 6
            a4 = (c4 + c2 * K / 6 + 7K^2 / 360) * x^2
            a6 = (c6 + c4 * K / 6 + 7K^2 / 360 * c2 + 31K^3 / 15120) * x^4
            Phi[ell+1] = lead * (1 + (a2 + a4 + a6) * x^2)
            dPhi[ell+1] = ell * lead1 + lead * x * (a2 * (ell + 2) + a4 * (ell + 4) + a6 * (ell + 6))
            d2Phi[ell+1] = ell * (ell - 1) * lead2 + lead * (a2 * (ell + 2) * (ell + 1) + a4 * (ell + 4) * (ell + 3) +
                                                             a6 * (ell + 6) * (ell + 5))
        end
        return Phi, dPhi, d2Phi
    end

    if iszero(K)
        for ell in 0:lmax
            z = b * x
            Phi[ell+1] = sphericalbesselj(ell, z)
            dPhi[ell+1] = b * (ell * Phi[ell+1] / z - sphericalbesselj(ell + 1, z))
            d2Phi[ell+1] = -2dPhi[ell+1] / x - (b^2 - ell * (ell + 1) / x^2) * Phi[ell+1]
        end
        return Phi, dPhi, d2Phi
    end

    sinx = _sinK(K, x)
    cotx = _cotK(K, x)
    # sinc(y)=sin(pi*y)/(pi*y), hence this ratio is stable at the origin.
    phi0 = (x / sinx) * sinc(b * x / pi)
    max_nonzero = closed ? min(lmax, max(round(Int, beta) - 1, 0)) : lmax

    # phi0·b/tan(bx) = cos(bx)/sin_K(x). Written with the tangent it is 0·∞ at
    # the nodes of the monopole, where it returned a whole tower of zeros.
    phi1 = max_nonzero >= 1 ? (cotx * phi0 - cos(b * x) / sinx) / _mode_root(K, b, 1) : zero(phi0)

    # The l-recurrence changes stability at beta*sin_K(chi) ~ sqrt(l(l+1)).
    forward = b * abs(sinx) > sqrt((max_nonzero + 1) * (max_nonzero + 2.0))
    if forward
        Phi[1] = phi0
        if max_nonzero >= 1
            Phi[2] = phi1
            for ell in 2:max_nonzero
                Phi[ell+1] = ((2ell - 1) * cotx * Phi[ell] -
                    _mode_root(K, b, ell - 1) * Phi[ell-1]) /
                    _mode_root(K, b, ell)
            end
        end
    else
        # Miller recurrence, started far enough above the turning point that the arbitrary
        # start has decayed by more than 1e-16; in the closed case at most at Phi_beta=0,
        # which is an exact boundary. For the factor cos_K² see `_radial_reach`.
        top = max_nonzero + 25 + ceil(Int, 12cbrt((max_nonzero + 1) * max(1, _value(_cosK(K, x))^2)))
        closed && (top = max(min(round(Int, beta) - 1, top), max_nonzero))
        work = zeros(typeof(x), top + 2) # indices ell+1, with an extra Phi_(top+1)
        work[top+1] = 1.0
        for ell in top:-1:1
            work[ell] = ((2ell + 1) * cotx * work[ell+1] -
                _mode_root(K, b, ell + 1) * work[ell+2]) /
                _mode_root(K, b, ell)
            # Ratios, not the arbitrary Miller normalization, carry physics.
            # Keep the recursion away from overflow without changing them.
            if abs(work[ell]) > 1e150
                view(work, ell:length(work)) .*= 1e-150
            end
        end
        # by the larger of the two lowest functions, which have no node in common
        scale = abs(phi1) > abs(phi0) ? phi1 / work[2] : phi0 / work[1]
        for ell in 0:max_nonzero
            Phi[ell+1] = scale * work[ell+1]
        end
    end

    # Use the lowering identity for derivatives.  Unlike the equivalent
    # raising identity it does not require an unreturned Phi_(lmax+1), and it
    # remains valid at the finite endpoint of a closed eigenmode.
    dPhi[1] = abs(b * x) < 1e-3 && abs(K) * x^2 < 1e-6 ? -(b^2 - K) * x / 3 :
        cos(b * x) / sinx - cotx * Phi[1]
    for ell in 1:max_nonzero
        dPhi[ell+1] = _mode_root(K, b, ell) * Phi[ell] -
            (ell + 1) * cotx * Phi[ell+1]
    end
    for ell in 0:max_nonzero
        d2Phi[ell+1] = -2cotx * dPhi[ell+1] +
            (ell * (ell + 1) / sinx^2 - b^2 + K) * Phi[ell+1]
    end
    Phi, dPhi, d2Phi
end

const _SWEEP_X = 30

"""
The multipole where Φ_ℓ(χ) has dropped to about 1e-7 of its peak. Above the turning point ℓₜ = q S_K(χ) the solution
of the recurrence behaves as exp(±∫μdℓ) with μ² = 2(ℓ - ℓₜ) / (ℓₜ cos_K²χ): the fall is steeper in closed space and slower
in open space than in flat space.
"""
@inline _radial_reach(K, q, χ) = (x = _value(q * _sinK(K, χ)); x + 5.6cbrt(x * _value(_cosK(K, χ))^2) + 2)

"""
    _sweep_radials!(f, K, q, ℓs, χs)

Hyperspherical Bessel functions of one mode at all distances `χs`, by one upward recurrence
in ℓ. At every ℓ in `ℓs` (increasing) it calls `f(i, ℓ, r_ℓ, nodes, Φ, Φ₋)`, where `Φ` and
`Φ₋` hold Φ_ℓ and Φ_{ℓ-1} at the positions `nodes`.

Upward recurrence is stable while ℓ < q S_K(χ) and then loses precision as fast as Φ_ℓ decays.
A distance therefore leaves the sweep at its [`_radial_reach`](@ref). Distances with
q S_K(χ) < $(_SWEEP_X) use [`_hyperspherical_bessels`](@ref), which is accurate at the origin.
"""
function _sweep_radials!(f::F, K, q, ℓs, χs) where {F}
    R = typeof(q * χs[1] * K)
    S = [_sinK(K, χ) for χ in χs]
    order = sortperm(S; by=_value, rev=true)
    n = length(order)
    n_up = count(i -> _value(q * S[i]) >= _SWEEP_X, order)
    ℓ_top = min(last(ℓs), _closed(K) ? round(Int, _mode_number(K, q)) - 1 : last(ℓs))
    reach = [min(_radial_reach(K, q, χs[i]), ℓ_top) for i in order]        # decreasing

    cot = [_cotK(K, χs[i]) for i in order]
    Φ, Φ₋ = zeros(R, n), zeros(R, n)
    ℓ_near = n_up < n ? ceil(Int, maximum(view(reach, n_up+1:n))) : 0
    near = zeros(R, ℓ_near + 1, n - n_up)
    for m in n_up+1:n
        near[:, m-n_up] .= first(_hyperspherical_bessels(K, q, ℓ_near, χs[order[m]]))
    end
    for m in 1:n
        x = q * χs[order[m]]
        Φ[m] = m > n_up ? near[1, m-n_up] : sin(x) / (q * S[order[m]])
        Φ₋[m] = cos(x) / S[order[m]]        # makes both recurrences below hold from ℓ = 0
    end
    m, next, r_old = n, 1, one(R)
    ℓs[1] == 0 && (f(next, 0, r_old, view(order, 1:n), Φ, Φ₋); next += 1)
    for ℓ in 1:ℓ_top
        next > length(ℓs) && break
        while m > 0 && reach[m] < ℓ
            m -= 1
        end
        m == 0 && break
        r = _mode_root(K, q, ℓ)
        a = 1 / r
        @inbounds @simd ivdep for i in 1:min(m, n_up)
            new = a * ((2ℓ - 1) * cot[i] * Φ[i] - r_old * Φ₋[i])
            Φ₋[i] = Φ[i]
            Φ[i] = new
        end
        if ℓ <= ℓ_near
            for i in n_up+1:m
                Φ₋[i] = Φ[i]
                Φ[i] = near[ℓ+1, i-n_up]
            end
        end
        ℓs[next] == ℓ && (f(next, ℓ, r, view(order, 1:m), Φ, Φ₋); next += 1)
        r_old = r
    end
    nothing
end
