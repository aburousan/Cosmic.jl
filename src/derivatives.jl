"""
Support for automatic derivatives. The code is generic in its number type, so ForwardDiff can
carry derivatives with respect to any parameter through it. Three kinds of step need care, and
they are handled here: a root search only ever compares numbers, so the derivative of its result
has to be supplied by the implicit function theorem; an integral depends on its limits; and grids
on which something is sampled are kept free of derivatives.
"""

using ForwardDiff: ForwardDiff, Dual
using QuadGK: quadgk
using Roots: find_zero, A42, Bisection
using LinearAlgebra: lu!, ldiv!, mul!, rmul!

"`x` without its derivatives."
_value(x::Real) = x
_value(x::Dual) = _value(ForwardDiff.value(x))

# how many times derivatives are nested in `x`
_derivative_order(::Real) = 0
_derivative_order(x::Dual) = 1 + _derivative_order(ForwardDiff.value(x))

"`v` with one number type, for samples of which only some carry derivatives."
_uniform(v) = isconcretetype(eltype(v)) ? v : (T = mapreduce(typeof, promote_type, v); T.(v))

"`v` as plain numbers when no entry carries a derivative, unchanged otherwise."
_constant(v) = all(x -> iszero(x - _value(x)), v) ? _value.(v) : v

"Largest absolute value among `x` and its derivatives."
_magnitude(x::Real) = abs(x)
_magnitude(x::Dual) = max(_magnitude(ForwardDiff.value(x)),
    maximum(_magnitude, ForwardDiff.partials(x); init=0.0))

"""
The root `x` of `f`, known as a plain number, together with its derivatives with respect to
whatever `f` depends on: dx = -df/f'(x). Each pass gains one order of differentiation.
"""
function _implicit(f, x)
    r = f(x)
    n = _derivative_order(r)
    n == 0 && return x
    slope = _value(ForwardDiff.derivative(f, x))
    r0, root = _value(r), x - (r - _value(r)) / slope
    for _ in 2:n
        root -= (f(root) - r0) / slope
    end
    root
end

"""
    _step_norm(inputs...)

Error norm for a differential equation whose coefficients are the numbers `inputs`. The
derivatives are held to the same relative tolerance as the solution. They are measured against
the relative effect of the parameter on the inputs, so that the units of a parameter do not
matter: a cross section of 10⁻²⁵ cm² has derivatives 10²⁵ times larger than the solution.

The derivatives cannot be left out. The Newton iterations of an implicit method would stop before
the derivatives have converged, and an explicit method can step outside its region of stability,
where derivatives grow long before the solution shows it. From the time `until` on, when an
explicit method has taken over, a hundred times the tolerance is enough to prevent that; the
steps are then in practice those of the solution. A Rosenbrock method neither iterates nor leaves
its region of stability, and uses `_value_norm`, which only sees the solution.
"""
function _step_norm(inputs::Real...; until=Inf)
    D = promote_type(typeof.(inputs)...)
    s = _relative_slope(D, inputs)
    StepNorm(s, _loosened(s), float(_value(until)))
end

struct StepNorm{S}
    slope::S
    late::S
    until::Float64
end

const _value_norm = StepNorm(nothing, nothing, Inf)

_loosened(s::Real) = s
_loosened(s::Dual{T}) where {T} =
    Dual{T}(_loosened(ForwardDiff.value(s)), 100 * ForwardDiff.partials(s))

(::StepNorm)(u::Real, t) = abs(_value(u))
function (n::StepNorm)(u::AbstractArray, t)
    s = t < n.until ? n.slope : n.late
    sqrt(sum(x -> _square(x, s), u) / max(length(u), 1))
end
function (::StepNorm)(u::AbstractArray{T}, t) where {T<:AbstractFloat}
    s = zero(T)
    @inbounds @simd for i in eachindex(u)
        s += abs2(u[i])
    end
    sqrt(s / max(length(u), 1))
end

_square(x::Real, _) = abs2(x)
_square(x::Dual, ::Nothing) = abs2(_value(x))
_square(x::Dual, s::Real) = _square(ForwardDiff.value(x), s) +
                            sum(d -> _square(d, s), ForwardDiff.partials(x))
function _square(x::Dual{T,V,N}, s::Dual{T,V,N}) where {T,V,N}
    y, r = ForwardDiff.value(x), ForwardDiff.value(s)
    d, e = ForwardDiff.partials(x), ForwardDiff.partials(s)
    _square(y, r) + sum(ntuple(p -> _square(d[p], r) / _value(e[p])^2, Val(N)))
end

# largest |∂x/∂p|/|x| of the inputs, for every parameter p
_relative_slope(::Type{T}, xs) where {T<:Real} = one(T)
function _relative_slope(::Type{D}, xs) where {T,V,N,D<:Dual{T,V,N}}
    ds = filter(x -> !iszero(_value(x)), map(x -> convert(D, x), collect(xs)))
    slopes = ntuple(Val(N)) do p
        s = maximum(x -> abs(_value(ForwardDiff.partials(x, p)) / _value(x)), ds; init=0.0)
        V(iszero(s) ? 1.0 : s)
    end
    D(_relative_slope(V, map(ForwardDiff.value, ds)), ForwardDiff.Partials(slopes))
end

"""
Root of `f` in `bracket`, with its derivatives. `A42()` in place of bisection takes about a fifth of
the evaluations where `f` is smooth and costly.
"""
_root(f, bracket; method=Bisection(), kws...) = _implicit(f,
    find_zero(x -> _value(f(x)), _value.(float.(bracket)), method; kws...))

"∫ f from `a` to `b`. Limits that carry derivatives are moved into the integrand."
_integral(f, a, b; kws...) = quadgk(f, a, b; kws...)[1]
_integral(f, a::Dual, b::Real; kws...) = _rescaled_integral(f, a, b; kws...)
_integral(f, a::Real, b::Dual; kws...) = _rescaled_integral(f, a, b; kws...)
_integral(f, a::Dual, b::Dual; kws...) = _rescaled_integral(f, a, b; kws...)
_rescaled_integral(f, a, b; kws...) =
    (b - a) * quadgk(t -> f(a + (b - a) * t), 0.0, 1.0; kws...)[1]

# --- linear algebra ----------------------------------------------------------------------
# LAPACK and BLAS take plain numbers. For numbers with derivatives they are called once for the
# values and once for every derivative, which is exact and far faster than generic loops.

_values(A) = A
_values(A::AbstractArray{<:Dual}) = ForwardDiff.value.(A)
_partials(A, p) = ForwardDiff.partials.(A, p)
_carries(A) = eltype(A) <: Dual
_joined(::Type{D}, v, ds) where {D<:Dual} = D(v, ForwardDiff.Partials(ds))

"C = α A B + β C"
_mul!(C, A, B, α=true, β=false) = mul!(C, A, B, α, β)
function _mul!(C::AbstractArray{D}, A, B, α=true, β=false) where {T,V,N,D<:Dual{T,V,N}}
    A0, B0 = _values(A), _values(B)
    C0 = _values(C)
    α0, β0 = _value(α), _value(β)
    Cold = (β isa Dual{T}) ? copy(C0) : C0
    _mul!(C0, A0, B0, α0, β0)
    parts = ntuple(Val(N)) do p
        Cp = _partials(C, p)
        iszero(β0) ? fill!(Cp, zero(V)) : rmul!(Cp, β0)
        β isa Dual{T} && !iszero(ForwardDiff.partials(β, p)) && (Cp .+= ForwardDiff.partials(β, p) .* Cold)
        α isa Dual{T} && !iszero(ForwardDiff.partials(α, p)) && _mul!(Cp, A0, B0, ForwardDiff.partials(α, p), true)
        _carries(A) && _mul!(Cp, _partials(A, p), B0, α0, true)
        _carries(B) && _mul!(Cp, A0, _partials(B, p), α0, true)
        Cp
    end
    @inbounds for (n, i) in enumerate(eachindex(IndexCartesian(), C))
        C[i] = _joined(D, C0[n], ntuple(p -> parts[p][n], Val(N)))
    end
    C
end

"A B"
_mul(A::AbstractMatrix, B::AbstractMatrix) =
    _mul!(Matrix{promote_type(eltype(A), eltype(B))}(undef, size(A, 1), size(B, 2)), A, B)

"LU factors of a matrix with derivatives: those of its values, and the derivatives of the matrix."
struct DualFactors{T,F,P}
    factors::F
    partials::P
end

_factorize!(M::AbstractMatrix) = lu!(M)
_factorize!(M::AbstractMatrix{<:Dual{T,V,N}}) where {T,V,N} = begin
    fac = _factorize!(_values(M))
    parts = ntuple(p -> _partials(M, p), Val(N))
    DualFactors{T,typeof(fac),typeof(parts)}(fac, parts)
end

"Solve M X = Z in place. From M X = Z follows M dX = dZ - dM X."
_solve!(F, Z) = ldiv!(F, Z)
function _solve!(F::DualFactors{T}, Z::AbstractVecOrMat{D}) where {T,V,N,D<:Dual{T,V,N}}
    X = _solve!(F.factors, _values(Z))
    parts = ntuple(Val(N)) do p
        dZ = _partials(Z, p)
        _mul!(dZ, F.partials[p], X, -1.0, 1.0)
        _solve!(F.factors, dZ)
    end
    @inbounds for i in eachindex(Z)
        Z[i] = _joined(D, X[i], ntuple(p -> parts[p][i], Val(N)))
    end
    Z
end
function _solve!(F::DualFactors{T}, Z::AbstractVecOrMat{D}) where {T,T2,V,N,D<:Dual{T2,V,N}}
    X = _solve!(F, _values(Z))
    parts = ntuple(p -> _solve!(F, _partials(Z, p)), Val(N))
    @inbounds for i in eachindex(Z)
        Z[i] = _joined(D, X[i], ntuple(p -> parts[p][i], Val(N)))
    end
    Z
end
