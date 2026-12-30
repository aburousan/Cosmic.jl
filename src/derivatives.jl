"""
Support for automatic derivatives. The code is generic in its number type, so ForwardDiff can
carry derivatives with respect to any parameter through it. Three kinds of step need care, and
they are handled here: a root search only ever compares numbers, so the derivative of its result
has to be supplied by the implicit function theorem; an integral depends on its limits; and grids
on which something is sampled are kept free of derivatives.
"""

using ForwardDiff: ForwardDiff, Dual
using QuadGK: quadgk
using Roots: find_zero, Bisection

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

"Root of `f` in `bracket` by bisection, with its derivatives."
_root(f, bracket; kws...) = _implicit(f,
    find_zero(x -> _value(f(x)), _value.(float.(bracket)), Bisection(); kws...))

"∫ f from `a` to `b`. Limits that carry derivatives are moved into the integrand."
_integral(f, a, b; kws...) = quadgk(f, a, b; kws...)[1]
_integral(f, a::Dual, b::Real; kws...) = _rescaled_integral(f, a, b; kws...)
_integral(f, a::Real, b::Dual; kws...) = _rescaled_integral(f, a, b; kws...)
_integral(f, a::Dual, b::Dual; kws...) = _rescaled_integral(f, a, b; kws...)
_rescaled_integral(f, a, b; kws...) =
    (b - a) * quadgk(t -> f(a + (b - a) * t), 0.0, 1.0; kws...)[1]
