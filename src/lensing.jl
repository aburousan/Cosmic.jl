"""
CMB lensing: the lensing-potential power spectrum and the lensed TT/TE/EE/BB.

Gravitational lensing remaps the CMB by the deflection field ∇ψ, where the
lensing potential is a weighted line-of-sight integral of the Weyl potential,

    ψ(n̂) = -∫ dχ  W(χ) · (φ + ψ)(χ n̂, η₀ - χ)

The default weight is the single-source-distance kernel
f_K(χ*-χ)/(f_K(χ)f_K(χ*)) with χ* at the visibility peak -- the convention
every published C_ℓ^φφ uses, and the correct one at leading order: nearly all
observed anisotropy was imprinted at recombination, so that is where the
deflection acts, even for the few percent of photons that later re-scatter at
reionization (their incident anisotropy was already lensed along the full
path before the re-scattering).

`kernel = :visibility` instead averages the geometric weight over the
visibility function,

    W(χ) = ∫ dχ_s g(χ_s) f_K(χ_s-χ)/(f_K(χ_s)f_K(χ))
         = cot_K(χ)·G₀(χ) - G₁(χ),      G₀ = ∫_{χ_s>χ} g,  G₁ = ∫_{χ_s>χ} g·cot_K(χ_s)

via two cumulative integrals of g. It is kept as a diagnostic, not a default:
it treats re-scattered photons as *new* sources lensed only along their short
path, which drops the anisotropy they inherited -- measured against CLASS it
shifts C_ℓ^φφ by 3-7%, far above the genuine width-of-last-scattering
correction (~0.1%), so it is not the better answer for the lensed two-point
function. Distance-resolved lensing beyond the single-remap picture is beyond
the correlation-function method itself.

The lensed spectra use the full-sky correlation-function method of Challinor &
Lewis (2005), the same algorithm as CLASS's lensing.c: the lensed correlation
functions ξ, ξX, ξ± are assembled at Gauss-Legendre nodes in the separation
angle from the unlensed C_ℓ, C_ℓ^φφ and the deflection correlations σ²(β),
C_gl,2(β), non-perturbatively in σ² and to second order in C_gl,2, then
transformed back with Wigner d-matrices. It is not an expansion in C_ℓ^φφ ·ℓ²
-- the exponential exp(-ℓ(ℓ+1)σ²/4) is kept whole, which is what makes the
damping-tail smoothing and the lensed BB come out right.
"""

using LinearAlgebra: Tridiagonal
using QuadGK: gauss

"""
Redshift at which the visibility function g = κ̇e^{-τ} peaks. This is the visibility per unit
conformal time, as in CAMB and CLASS; [`visibility`](@ref) is per unit redshift and peaks at
a redshift lower by 10.
"""
function _visibility_peak(rec::RecombinationSolution)
    g(l) = log(visibility(rec, exp(l)) * H(rec.cosmo, exp(l)))
    lz = range(log(500.0), log(2000.0); length=200)
    i = argmax(g.(lz))
    slope(l) = ForwardDiff.derivative(g, l)
    exp(_root(slope, (lz[i-1], lz[i+1])))
end

"""
    _lensing_kernel(c, bg, rec; kernel = :lastscatter, nη = 6000, a_min = 1e-5)

The lensing weight W as a function of conformal time. `:lastscatter` is
the standard single-source-distance kernel at χ* = η₀ - η_rec (visibility
peak, Heaviside cut) -- the default and the published-C_ℓ^φφ convention.
`:visibility` averages the source distance over the visibility function; see
the module docstring for why that is a diagnostic, not an improvement.
"""
function _lensing_kernel(c::Cosmology, bg::BackgroundCache, rec::RecombinationSolution;
    kernel::Symbol=:lastscatter, nη=6000, a_min=1e-5)

    K = spatial_curvature_K(c)
    η0 = bg.η(0.0)
    if kernel === :lastscatter
        χ_star = η0 - bg.η(-log(1 + _visibility_peak(rec)))
        fχs = _sinK(K, χ_star)
        return η -> begin
            χ = η0 - η
            0 < χ < χ_star ? _sinK(K, χ_star - χ) / (_sinK(K, χ) * fχs) : zero(χ / χ_star^2)
        end
    end

    xs = range(log(a_min), 0.0; length=nη)
    ηs = [bg.η(x) for x in xs]
    W = zero(ηs)
    if kernel === :visibility
        g = zero(ηs)
        for (i, x) in enumerate(xs)
            g[i] = bg.κ̇(x) * exp(-optical_depth(rec, redshift(exp(x))))
        end
        # G₀, G₁ cumulate from early times: χ_s > χ  ⟺  η_s < η.
        G0, G1 = zero(ηs), zero(ηs)
        for i in 2:nη
            dη = ηs[i] - ηs[i-1]
            cot1 = _cotK(K, η0 - ηs[i-1])
            cot2 = i == nη ? Inf : _cotK(K, η0 - ηs[i])
            G0[i] = G0[i-1] + 0.5 * (g[i-1] + g[i]) * dη
            G1[i] = G1[i-1] + 0.5 * (g[i-1] * cot1 + (isfinite(cot2) ? g[i] * cot2 : 0.0)) * dη
        end
        for i in 1:nη-1
            χ = η0 - ηs[i]
            W[i] = max(_cotK(K, χ) * G0[i] - G1[i], 0.0)
        end
    else
        throw(ArgumentError("kernel must be :visibility or :lastscatter"))
    end

    linear_interpolation(ηs, W; extrapolation_bc=0.0)
end

# --- Wigner d-functions -------------------------------------------------------

"""
    WignerRecurrence(m, mp, lmax)

Coefficients of the Kostelec-Rockmore recurrence for f_ℓ = √((2ℓ+1)/2) d^ℓ_{mm'}(β),

    f_{ℓ+1} = (α_ℓ μ - β_ℓ) f_ℓ - γ_ℓ f_{ℓ-1},   μ = cos β,

stable to ℓ of several thousand. Requires m ≥ |m'|.
"""
struct WignerRecurrence
    m::Int
    mp::Int
    lnseed::Float64
    α::Vector{Float64}      # at ℓ+1
    β::Vector{Float64}
    γ::Vector{Float64}
    norm::Vector{Float64}   # √(2/(2ℓ+1))
end

function WignerRecurrence(m::Int, mp::Int, lmax::Int)
    m >= abs(mp) || throw(ArgumentError("need m ≥ |m'|"))
    α, β, γ = zeros(lmax + 1), zeros(lmax + 1), zeros(lmax + 1)
    for ℓ in m:lmax
        A = ℓ == 0 ? 1.0 : sqrt(((ℓ + 1.0)^2 - m^2) * ((ℓ + 1.0)^2 - mp^2)) / (ℓ + 1)
        up = sqrt((2ℓ + 3) / (2ℓ + 1)) * (2ℓ + 1) / A
        α[ℓ+1] = up
        β[ℓ+1] = ℓ == 0 ? 0.0 : up * m * mp / (ℓ * (ℓ + 1))
        ℓ > m && (γ[ℓ+1] = sqrt((2ℓ + 3) / (2ℓ - 1)) * sqrt((ℓ^2 - m^2) * (ℓ^2 - float(mp)^2)) / ℓ / A)
    end
    # d^m_{mm'} = √((2m)!/((m+m')!(m-m')!)) cos^{m+m'}(β/2) (-sin(β/2))^{m-m'}
    lnfact(n) = sum(log, 1:n; init=0.0)
    WignerRecurrence(m, mp, (lnfact(2m) - lnfact(m + mp) - lnfact(m - mp)) / 2, α, β, γ,
        [sqrt(2 / (2ℓ + 1)) for ℓ in 0:lmax])
end

"d^ℓ_{mm'} at the cosines `μ` into `out[i, ℓ+1]`; entries below ℓ = m are zero."
function _wigner_d!(out::AbstractMatrix{Float64}, r::WignerRecurrence, μ::AbstractVector{Float64})
    (; m, mp, α, β, γ, norm) = r
    n, lmax = length(μ), length(α) - 1
    fill!(out, 0.0)
    lmax >= m || return out
    f, f₋ = zeros(n), zeros(n)
    for i in 1:n
        f[i] = exp(r.lnseed) * sqrt((1 + μ[i]) / 2)^(m + mp) * (-sqrt(max(1 - μ[i], 0.0) / 2))^(m - mp) * sqrt((2m + 1) / 2)
    end
    @inbounds for ℓ in m:lmax
        a, b, g, c = α[ℓ+1], β[ℓ+1], γ[ℓ+1], norm[ℓ+1]
        @simd ivdep for i in 1:n
            out[i, ℓ+1] = c * f[i]
            next = (a * μ[i] - b) * f[i] - g * f₋[i]
            f₋[i] = f[i]
            f[i] = next
        end
    end
    out
end

# --- lensed spectra by the correlation-function method ------------------------

"""
    lensed_from_cls(TT, EE, TE, φφ; lmax_out, nmu = 0)

Lens dense unlensed spectra (vectors indexed 1 ⟺ ℓ = 0, through
ℓ_unlensed_max) with C_ℓ^φφ, returning (TT, EE, TE, BB) at ℓ = 2..lmax_out.
This is the Challinor-Lewis full-sky correlation-function algorithm; the
unlensed input should extend a few hundred multipoles beyond `lmax_out`.
"""
function lensed_from_cls(TT::Vector{<:Real}, EE::Vector{<:Real},
    TE::Vector{<:Real}, φφ::Vector{<:Real}; lmax_out::Int, nmu::Int=0)

    R = float(promote_type(eltype(TT), eltype(EE), eltype(TE), eltype(φφ)))

    lmaxu = length(TT) - 1
    (length(EE) == length(TE) == length(φφ) == lmaxu + 1) ||
        throw(ArgumentError("unlensed spectra must share one dense ℓ grid"))
    lmax_out <= lmaxu || throw(ArgumentError("lmax_out exceeds the unlensed input"))
    nmu <= 0 && (nmu = lmaxu + 200)

    μs, w8 = gauss(nmu)

    # σ²(β) needs Cgl(1); d^ℓ_11(0) = 1.
    Cgl1 = sum(l -> (2l + 1) * l * (l + 1) * φφ[l+1], 2:lmaxu) / (4π)

    # ℓ-dependent prefactors of the X functions.
    # ℓ = 0, 1 entries are never used (the sums start at ℓ = 2); zero them
    # rather than let the comprehension take sqrt of a negative.
    sqrt1 = [l >= 2 ? sqrt((l + 2) * (l + 1) * l * (l - 1.0)) : 0.0 for l in 0:lmaxu]
    sqrt2 = [l >= 2 ? sqrt((l + 2) * (l - 1.0)) : 0.0 for l in 0:lmaxu]
    sqrt3 = [l >= 2 ? sqrt((l + 3) * (l - 2.0)) : 0.0 for l in 0:lmaxu]
    sqrt4 = [l >= 3 ? sqrt((l + 4) * (l + 3) * (l - 2.0) * (l - 3)) : 0.0 for l in 0:lmaxu]
    sqrt5 = [sqrt(l * (l + 1.0)) for l in 0:lmaxu]

    recurrences = [WignerRecurrence(m, mp, lmaxu) for (m, mp) in _D_PAIRS]
    lens = [(2l + 1) * l * (l + 1) * φφ[l+1] / (4π) for l in 0:lmaxu]
    # Angles go in batches, so that every inner loop runs over the angles of a batch.
    batches = collect(Iterators.partition(eachindex(μs), 16))
    nchunk = max(Threads.nthreads(), 1)
    tasks = map(1:nchunk) do first_batch
        Threads.@spawn begin
            aTT, aTE = zeros(R, lmax_out + 1), zeros(R, lmax_out + 1)
            aP, aM = zeros(R, lmax_out + 1), zeros(R, lmax_out + 1)      # ξ₊ → EE+BB, ξ₋ → EE-BB
            ds = ntuple(_ -> zeros(16, lmaxu + 1), Val(12))
            for batch in batches[first_batch:nchunk:end]
                n = length(batch)
                μ, w = μs[batch], w8[batch]
                foreach((d, r) -> _wigner_d!(view(d, 1:n, :), r, μ), ds, recurrences)
                d00, d11, d1m1, d2m2, d20, d3m1, d4m2, d22, d31, d3m3, d40, d4m4 = ds

                Cgl, Cgl2 = zeros(R, n), zeros(R, n)
                @inbounds for l in 2:lmaxu
                    f = lens[l+1]
                    @simd for i in 1:n
                        Cgl[i] += f * d11[i, l+1]
                        Cgl2[i] += f * d1m1[i, l+1]
                    end
                end
                σ2 = Cgl1 .- Cgl

                # Lensed correlation functions, with the unlensed part subtracted term by term
                # (added back exactly at the end) so the quadrature integrates only the change.
                ξ, ξX, ξp, ξm = zeros(R, n), zeros(R, n), zeros(R, n), zeros(R, n)
                @inbounds for l in 2:lmaxu
                    ll = Float64(l)
                    fac = ll * (ll + 1) / 4
                    fac1 = (2ll + 1) / (4π)
                    tt, te, ee = fac1 * TT[l+1], fac1 * TE[l+1], fac1 * EE[l+1]
                    @simd for i in 1:n
                        s2, g2 = σ2[i], Cgl2[i]
                        X000 = exp(-fac * s2)
                        Xp000 = -fac * X000
                        X220 = 0.25 * sqrt1[l+1] * X000
                        X022 = X000 * (1 + s2 * (1 + 0.5 * s2))
                        Xp022 = -(fac - 1) * X022
                        X242 = 0.25 * sqrt4[l+1] * X000
                        X121 = -0.5 * sqrt2[l+1] * X000 * (1 + 2s2 / 3)
                        X132 = -0.5 * sqrt3[l+1] * X000 * (1 + 5s2 / 3)

                        ξ[i] += tt * (X000^2 * d00[i, l+1] +
                             Xp000^2 * d1m1[i, l+1] * g2 * 8 / (ll * (ll + 1)) +
                             (Xp000^2 * d00[i, l+1] + X220^2 * d2m2[i, l+1]) * g2^2 -
                             d00[i, l+1])

                        ξX[i] += te * (X022 * X000 * d20[i, l+1] +
                              g2 * 2 * Xp000 / sqrt5[l+1] *
                              (X121 * d11[i, l+1] + X132 * d3m1[i, l+1]) +
                              0.5 * g2^2 *
                              ((2 * Xp022 * Xp000 + X220^2) * d20[i, l+1] +
                               X220 * X242 * d4m2[i, l+1]) -
                              d20[i, l+1])

                        # Unlensed scalar BB is zero, so ξ± both carry just EE.
                        ξp[i] += ee * (X022^2 * d22[i, l+1] +
                              2 * g2 * X132 * X121 * d31[i, l+1] +
                              g2^2 * (Xp022^2 * d22[i, l+1] + X242 * X220 * d40[i, l+1]) -
                              d22[i, l+1])

                        ξm[i] += ee * (X022^2 * d2m2[i, l+1] +
                              g2 * (X121^2 * d1m1[i, l+1] + X132^2 * d3m3[i, l+1]) +
                              0.5 * g2^2 * (2 * Xp022^2 * d2m2[i, l+1] +
                               X220^2 * d00[i, l+1] + X242^2 * d4m4[i, l+1]) -
                              d2m2[i, l+1])
                    end
                end

                ξ .*= w
                ξX .*= w
                ξp .*= w
                ξm .*= w
                @inbounds for l in 2:lmax_out
                    t = x = p = q = zero(R)
                    @simd for i in 1:n
                        t += ξ[i] * d00[i, l+1]
                        x += ξX[i] * d20[i, l+1]
                        p += ξp[i] * d22[i, l+1]
                        q += ξm[i] * d2m2[i, l+1]
                    end
                    aTT[l+1] += t
                    aTE[l+1] += x
                    aP[l+1] += p
                    aM[l+1] += q
                end
            end
            (aTT, aTE, aP, aM)
        end
    end
    parts = fetch.(tasks)

    TTl, EEl, TEl, BBl = ntuple(_ -> zeros(R, lmax_out + 1), 4)
    for l in 2:lmax_out
        dTT = 2π * sum(p -> p[1][l+1], parts)
        dTE = 2π * sum(p -> p[2][l+1], parts)
        cp = π * sum(p -> p[3][l+1], parts)
        cm = π * sum(p -> p[4][l+1], parts)
        TTl[l+1] = TT[l+1] + dTT
        TEl[l+1] = TE[l+1] + dTE
        EEl[l+1] = EE[l+1] + (cp + cm)
        BBl[l+1] = cp - cm
    end
    (TT=TTl, EE=EEl, TE=TEl, BB=BBl)
end

const _D_PAIRS = ((0, 0), (1, 1), (1, -1), (2, -2), (2, 0), (3, -1),
    (4, -2), (2, 2), (3, 1), (3, -3), (4, 0), (4, -4))

"""
    LensedCMBSpectra

Lensed spectra at every integer ℓ from 2 to `lmax`, in μK². `BB` is the
lensing B-mode generated from E; the unlensed scalar BB is zero.
"""
struct LensedCMBSpectra{T<:Real}
    ℓ::Vector{Int}
    TT::Vector{T}
    EE::Vector{T}
    TE::Vector{T}
    BB::Vector{T}
end

function D_ℓ(s::LensedCMBSpectra, which::Symbol=:TT)
    C = which === :TT ? s.TT : which === :EE ? s.EE :
        which === :TE ? s.TE : which === :BB ? s.BB :
        throw(ArgumentError("which must be :TT, :EE, :TE or :BB"))
    [ℓ * (ℓ + 1) * C[i] / (2π) for (i, ℓ) in enumerate(s.ℓ)]
end

"""
Natural cubic spline on an irregular grid -- the ℓ-sampling of C_ℓ is
irregular by design, and Interpolations.jl's cubic splines need uniform
spacing. Standard tridiagonal construction; second derivatives vanish at the
ends, as in CLASS's spline of the same quantity.
"""
function _natural_spline(x::Vector{Float64}, y::Vector{<:Real})
    n = length(x)
    n == 1 && return q -> y[1]
    h = diff(x)
    dl = h[1:end-1]
    du = h[2:end]
    dg = 2 .* (h[1:end-1] .+ h[2:end])
    rhs = [6 * ((y[i+2] - y[i+1]) / h[i+1] - (y[i+1] - y[i]) / h[i]) for i in 1:n-2]
    M = zeros(eltype(rhs), n)
    n > 2 && (M[2:n-1] = Tridiagonal(dl[2:end], dg, du[1:end-1]) \ rhs)
    function (q)
        j = clamp(searchsortedlast(x, q), 1, n - 1)
        t = q - x[j]
        hj = h[j]
        a = (M[j+1] - M[j]) / (6hj)
        b = M[j] / 2
        c = (y[j+1] - y[j]) / hj - hj * (2M[j] + M[j+1]) / 6
        y[j] + t * (c + t * (b + t * a))
    end
end

"Spline the sparsely sampled C_ℓ onto every integer ℓ (via ℓ(ℓ+1)C_ℓ)."
function _dense_cls(ℓs::Vector{Int}, C::Vector{<:Real}, lmaxu::Int)
    y = [ℓ * (ℓ + 1) * C[i] for (i, ℓ) in enumerate(ℓs)]
    itp = _natural_spline(Float64.(ℓs), y)
    out = zeros(eltype(C), lmaxu + 1)
    for l in 2:lmaxu
        out[l+1] = itp(Float64(l)) / (l * (l + 1))
    end
    out
end

"""
    lensed_cmb_spectra(c, rec; lmax = 2000, dl_buffer = 3000, kernel = :lastscatter, ...)

Unlensed spectra plus C_ℓ^φφ in one mode sweep (`cmb_spectra(...; lensing =
true)`), then the correlation-function lensing. Returns `(lensed,
unlensed)` -- the `LensedCMBSpectra` and the `CMBSpectra` carrying φφ, Tφ and Eφ.

`dl_buffer` sets how far past `lmax` the unlensed spectra are computed, because lensing couples
each multipole to distant ones. TT, TE and EE need about 1000; BB, which is made entirely from E
at other multipoles, needs 3000 for 0.03% at `lmax` = 2500 (2000 leaves 0.4% there, 0.7% with
non-linear lensing). C_ℓ^φφ is computed from the
linear matter spectrum, the default of CAMB and CLASS. For comparison with data pass
`nonlinear = :hmcode`: structure formation adds power to C_ℓ^φφ at ℓ ≳ 500.
"""
function lensed_cmb_spectra(c::Cosmology, rec::RecombinationSolution;
    lmax=2000, dl_buffer=3000, kernel::Symbol=:lastscatter, nmu=0, kwargs...)

    lmax >= 2 && dl_buffer >= 0 || throw(ArgumentError("need lmax ≥ 2 and dl_buffer ≥ 0"))
    lmaxu = lmax + dl_buffer
    spec = cmb_spectra(c, rec; lmax=lmaxu, lensing=true, lensing_kernel=kernel, kwargs...)
    length(spec.ℓ) >= 2 && first(spec.ℓ) <= 2 && last(spec.ℓ) >= lmaxu || throw(ArgumentError(
        "lensing up to lmax = $lmax needs unlensed multipoles covering 2..$lmaxu, got $(first(spec.ℓ))..$(last(spec.ℓ)) ($(length(spec.ℓ)) points)"))
    TT = _dense_cls(spec.ℓ, spec.TT, lmaxu)
    EE = _dense_cls(spec.ℓ, spec.EE, lmaxu)
    TE = _dense_cls(spec.ℓ, spec.TE, lmaxu)
    φφ = _dense_cls(spec.ℓ, spec.φφ, lmaxu)
    lens = lensed_from_cls(TT, EE, TE, φφ; lmax_out=lmax, nmu)
    ℓs = collect(2:lmax)
    (lensed=LensedCMBSpectra(ℓs, lens.TT[3:end], lens.EE[3:end],
            lens.TE[3:end], lens.BB[3:end]),
        unlensed=spec)
end
