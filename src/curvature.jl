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

@inline function _curvature_cot_closure(K, k, eta)
    if iszero(K)
        return inv(k * eta)
    end
    rootK = sqrt(abs(K))
    chi = rootK * eta
    K > 0 ? rootK / (k * tan(chi)) : rootK / (k * tanh(chi))
end

"""
The curvature `K` with a check: a derivative with respect to curvature cannot be carried
through the equations of flat space.
"""
function _checked_curvature(c::Cosmology)
    K = spatial_curvature_K(c)
    iszero(_value(K)) && !iszero(K) && throw(ArgumentError(
        "perturbations cannot be differentiated with respect to Ω_k at Ω_k = 0; use a small non-zero Ω_k"))
    K
end

@inline _sinK(sgnK, x) = sgnK == 1 ? sin(x) : sgnK == -1 ? sinh(x) : x
@inline _cosK(sgnK, x) = sgnK == 1 ? cos(x) : sgnK == -1 ? cosh(x) : 1.0
@inline _cotK(sgnK, x) = _cosK(sgnK, x) / _sinK(sgnK, x)
@inline _mode_root(sgnK, beta, ell) = (r = beta^2 - sgnK * ell^2; r > 1e-12 * beta^2 ? sqrt(r) : zero(r))

"""
    _hyperspherical_bessels(sgnK, beta, lmax, chi)

Return `(Phi, dPhi, d2Phi)` for all `0:lmax`, where derivatives are with
respect to the dimensionless radial coordinate `chi=sqrt(abs(K))*r` and

    Phi'' + 2 cot_K(chi) Phi'
         + [beta^2 - sgnK - ell(ell+1)/sin_K(chi)^2] Phi = 0.

`beta=q/sqrt(abs(K))`.  Below the turning point we use Miller's stable backward
recurrence, normalized by the analytic monopole.  Above it we use the forward
recurrence.  In a closed model beta is an integer and the tower terminates at
ell=beta-1 exactly.
"""
function _hyperspherical_bessels(sgnK::Int, beta::Real, lmax::Int, chi::Real)
    sgnK in (-1, 0, 1) || throw(ArgumentError("sgnK must be -1, 0, or 1"))
    beta > 0 || throw(ArgumentError("hyperspherical beta must be positive"))
    lmax >= 0 || throw(ArgumentError("lmax must be nonnegative"))
    x, b = promote(float(chi), float(beta))
    Phi = zeros(typeof(x), lmax + 1)
    # Closed eigenmodes terminate at ell=beta-1.  Zero initialisation makes
    # that exact termination explicit for the derivative arrays as well.
    dPhi, d2Phi = zero(Phi), zero(Phi)

    if sgnK == 0
        for ell in 0:lmax
            z = b * x
            Phi[ell+1] = sphericalbesselj(ell, z)
            if z == 0
                dPhi[ell+1] = ell == 1 ? b / 3 : 0.0
                d2Phi[ell+1] = ell == 0 ? -b^2 / 3 : ell == 2 ? 2b^2 / 15 : 0.0
            else
                dPhi[ell+1] = b * (ell * sphericalbesselj(ell, z) / z -
                                          sphericalbesselj(ell + 1, z))
                d2Phi[ell+1] = -2dPhi[ell+1] / x -
                    (b^2 - ell * (ell + 1) / x^2) * Phi[ell+1]
            end
        end
        return Phi, dPhi, d2Phi
    end

    if x == 0
        Phi[1] = 1.0
        lmax >= 1 && (dPhi[2] = _mode_root(sgnK, b, 1) / 3)
        d2Phi[1] = -(b^2 - sgnK) / 3
        lmax >= 2 && (d2Phi[3] = 2 * _mode_root(sgnK, b, 1) *
            _mode_root(sgnK, b, 2) / 15)
        return Phi, dPhi, d2Phi
    end

    # Frobenius solution at the regular origin.  Recurrences determine a tiny
    # Phi_l by cancellation when beta*chi << 1; the spin-2 projectors then divide
    # by sin_K(chi)^2 and magnify that roundoff catastrophically.  Keeping the
    # first curvature-dependent correction gives relative error O((beta*chi)^4)
    # and joins smoothly onto the recurrence well before the turning point.
    if abs(b * x) < 0.1
        lead = one(x)               # leading term, a product so that x^ell cannot underflow alone
        for ell in 0:lmax
            ell > 0 && (lead *= _mode_root(sgnK, b, ell) * x / (2ell + 1))
            a2 = -(b^2 - sgnK * (ell^2 + 3ell + 3) / 3) / (2 * (2ell + 3)) * x^2
            Phi[ell+1] = lead * (1 + a2)
            dPhi[ell+1] = lead / x * (ell + a2 * (ell + 2))
            d2Phi[ell+1] = lead / x^2 * (ell * (ell - 1) + a2 * (ell + 2) * (ell + 1))
        end
        return Phi, dPhi, d2Phi
    end

    sinx = _sinK(sgnK, x)
    cotx = _cotK(sgnK, x)
    # sinc(y)=sin(pi*y)/(pi*y), hence this ratio is stable at the origin.
    phi0 = (x / sinx) * sinc(b * x / pi)
    max_nonzero = sgnK == 1 ? min(lmax, max(round(Int, b) - 1, 0)) : lmax
    if sgnK == 1
        abs(b - round(b)) <= 2e-10 * max(b, 1) || throw(ArgumentError(
            "closed hyperspherical modes require integer beta; got beta=$b"))
    end

    # The l-recurrence changes stability at beta*sin_K(chi) ~ sqrt(l(l+1)).
    forward = b * abs(sinx) > sqrt((max_nonzero + 1) * (max_nonzero + 2.0))
    if forward
        Phi[1] = phi0
        if max_nonzero >= 1
            # phi0·b/tan(bx) = cos(bx)/sin_K(x). Written with the tangent it is 0·∞ at
            # the nodes of the monopole, where it returned a whole tower of zeros.
            Phi[2] = (cotx * phi0 - cos(b * x) / sinx) / _mode_root(sgnK, b, 1)
            for ell in 2:max_nonzero
                Phi[ell+1] = ((2ell - 1) * cotx * Phi[ell] -
                    _mode_root(sgnK, b, ell - 1) * Phi[ell-1]) /
                    _mode_root(sgnK, b, ell)
            end
        end
    else
        # Miller recurrence, started far enough above the turning point that the arbitrary
        # start has decayed by more than 1e-16; in the closed case at most at Phi_beta=0,
        # which is an exact boundary.
        top = max_nonzero + 25 + ceil(Int, 12cbrt(max_nonzero + 1))
        sgnK == 1 && (top = max(min(round(Int, b) - 1, top), max_nonzero))
        work = zeros(typeof(x), top + 2) # indices ell+1, with an extra Phi_(top+1)
        work[top+1] = 1.0
        for ell in top:-1:1
            work[ell] = ((2ell + 1) * cotx * work[ell+1] -
                _mode_root(sgnK, b, ell + 1) * work[ell+2]) /
                _mode_root(sgnK, b, ell)
            # Ratios, not the arbitrary Miller normalization, carry physics.
            # Keep the recursion away from overflow without changing them.
            if abs(work[ell]) > 1e150
                view(work, ell:length(work)) .*= 1e-150
            end
        end
        scale = phi0 / work[1]
        for ell in 0:max_nonzero
            Phi[ell+1] = scale * work[ell+1]
        end
    end

    # Use the lowering identity for derivatives.  Unlike the equivalent
    # raising identity it does not require an unreturned Phi_(lmax+1), and it
    # remains valid at the finite endpoint of a closed eigenmode.
    dPhi[1] = abs(b * x) < 1e-3 ? -(b^2 - sgnK) * x / 3 :
        cos(b * x) / sinx - cotx * Phi[1]
    for ell in 1:max_nonzero
        dPhi[ell+1] = _mode_root(sgnK, b, ell) * Phi[ell] -
            (ell + 1) * cotx * Phi[ell+1]
    end
    for ell in 0:max_nonzero
        d2Phi[ell+1] = -2cotx * dPhi[ell+1] +
            (ell * (ell + 1) / sinx^2 - b^2 + sgnK) * Phi[ell+1]
    end
    Phi, dPhi, d2Phi
end

const _SWEEP_X = 30

"""
    _sweep_radials!(f, K, q, ℓs, χs)

Hyperspherical Bessel functions of one mode at all distances `χs`, by one upward recurrence
in ℓ. At every ℓ in `ℓs` (increasing) it calls `f(i, ℓ, r_ℓ, nodes, Φ, Φ₋)`, where `Φ` and
`Φ₋` hold Φ_ℓ and Φ_{ℓ-1} at the positions `nodes`.

Upward recurrence is stable while ℓ < β S_K(χ) and then loses precision as fast as Φ_ℓ decays.
A distance therefore leaves the sweep where Φ_ℓ has dropped to 1e-6 of its peak. Distances with
β S_K(χ) < $(_SWEEP_X) use [`_hyperspherical_bessels`](@ref), which is accurate at the origin.
"""
function _sweep_radials!(f::F, K, q, ℓs, χs) where {F}
    sgn, rootK = K > 0 ? 1 : -1, sqrt(abs(K))
    β = q / rootK
    R = typeof(β * χs[1])
    S = [_sinK(sgn, rootK * χ) for χ in χs]
    order = sortperm(S; by=_value, rev=true)
    reach = [(x = _value(β * S[i]); x + 5.6cbrt(x) + 2) for i in order]    # decreasing
    n = length(order)
    n_up = count(i -> _value(β * S[i]) >= _SWEEP_X, order)
    ℓ_top = min(last(ℓs), sgn == 1 ? round(Int, _value(β)) - 1 : last(ℓs))

    cot = [_cotK(sgn, rootK * χs[i]) for i in order]
    Φ, Φ₋ = zeros(R, n), zeros(R, n)
    ℓ_near = min(ℓ_top, ceil(Int, _SWEEP_X + 5.6cbrt(_SWEEP_X) + 2))
    near = zeros(R, ℓ_near + 1, n - n_up)
    for m in n_up+1:n
        near[:, m-n_up] .= first(_hyperspherical_bessels(sgn, β, ℓ_near, rootK * χs[order[m]]))
    end
    for m in 1:n
        x = β * rootK * χs[order[m]]
        Φ[m] = m > n_up ? near[1, m-n_up] : sin(x) / (β * S[order[m]])
        Φ₋[m] = cos(x) / S[order[m]]        # makes both recurrences below hold from ℓ = 0
    end
    m, next, r_old = n, 1, one(β)
    ℓs[1] == 0 && (f(next, 0, r_old, view(order, 1:n), Φ, Φ₋); next += 1)
    for ℓ in 1:ℓ_top
        next > length(ℓs) && break
        while m > 0 && reach[m] < ℓ
            m -= 1
        end
        m == 0 && break
        r = _mode_root(sgn, β, ℓ)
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
