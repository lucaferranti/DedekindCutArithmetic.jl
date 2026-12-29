# Integer assignment and binary scaling are exact even when the significand
# has more bits than the default Arf working precision.
_arf(x::Integer) = Arf(BigInt(x))
Arblib.Arf(x::DyadicReal; prec = precision(Arf)) = ldexp(Arf(x.m; prec), -x.e)
Arblib.Arb(x::DyadicReal; prec = precision(Arb)) = Arb(Arf(x; prec); prec)
_arf(x::DyadicReal) = Arf(x)
_arf(x::Arf) = x

function DyadicReal(x::Arf)
    iszero(x) && return DyadicReal(0)
    e = max(0, Arblib.bits(x) - 1 - Int(exponent(x)))
    return DyadicReal(BigInt(ldexp(x, e)), e)
end

"""
A generalized interval with finite, exact Arf endpoints. Order is preserved.
Treat the stored endpoints as read-only. `low` and `high` return exact
DyadicReal values for use in predicates and generalized interval arithmetic.
"""
struct DyadicInterval <: AbstractDyadic
    lo::Arf
    hi::Arf
    function DyadicInterval(lo::Arf, hi::Arf)
        isfinite(lo) && isfinite(hi) || throw(ArgumentError("expected finite endpoints"))
        new(lo, hi)
    end
end

# FLINT's ARF_PREC_EXACT (WORD_MAX) prevents rounding even across
# widely separated exponents. Only use it for finite dyadic operations.
function _exact(op!, x::Arf, y::Arf)
    z = Arf()
    op!(z, x, y; prec = typemax(Int))
    return z
end
_add(x, y) = _exact(Arblib.add!, x, y)
_sub(x, y) = _exact(Arblib.sub!, x, y)
_mul(x, y) = _exact(Arblib.mul!, x, y)

const Endpoint = Union{Integer, DyadicReal, Arf}
DyadicInterval(a::Endpoint, b::Endpoint) = DyadicInterval(_arf(a), _arf(b))
function DyadicInterval(a::Endpoint)
    x = _arf(a)
    return DyadicInterval(x, x)
end

"Returns true if the lower bound is smaller or equal of the upper bound."
isforward(d::DyadicInterval) = d.lo <= d.hi

"Returns true if the lower bound is strictly bigger than the upper bound."
isbackward(d::DyadicInterval) = d.hi < d.lo

"Given the interval ``[a, b]``, return its dual ``[b, a]``."
dual(d::DyadicInterval) = DyadicInterval(d.hi, d.lo)

function Base.in(x::Number, i::DyadicInterval)
    lo, hi = minmax(low(i), high(i))
    return lo <= x <= hi
end

"Whether or not the given dyadic intervals overlap."
overlaps(i1::DyadicInterval, i2::DyadicInterval) = max(i1.lo, i2.lo) <= min(i1.hi, i2.hi)

"Left endpoint of the dyadic interval."
low(i::DyadicInterval) = DyadicReal(i.lo)

"Right endpoint of the dyadic interval."
high(i::DyadicInterval) = DyadicReal(i.hi)

"""
  Width of the dyadic interval.

Note this is always positive, also for improper intervals.
"""
width(i::DyadicInterval) = DyadicReal(_width(i))
_width(i::DyadicInterval) = abs(_sub(i.hi, i.lo))
_target(p) = ldexp(Arf(1), -p)

"Half the width of the given interval."
radius(i::DyadicInterval) = width(i) >> 1

"Midpoint of the dyadic interval"
midpoint(i::DyadicInterval) = DyadicReal(_midpoint(i))
_midpoint(i) = ldexp(_add(i.lo, i.hi), -1)

_approximate(i::DyadicInterval, precision, budget) = i

"Split the interval in two halves."
function Base.split(i::DyadicInterval)
    m = _midpoint(i)
    DyadicInterval(i.lo, m), DyadicInterval(m, i.hi)
end

"""
Return two points that divide the interval in three parts with ratio 1/4, 1/2, 1/4
"""
function thirds(i::DyadicInterval)
    i1, i2 = split(i)
    midpoint(i1), midpoint(i2)
end

function Base.show(io::IO, ::MIME"text/plain", d::DyadicInterval)
    print(io, "[", BigFloat(low(d), RoundDown; precision = 53),
        ", ", BigFloat(high(d), RoundUp; precision = 53), "]")
end

"""
    showinterval([io], i::DyadicInterval; digits=16)

Print the endpoints of `i` with `digits` decimal places, rounding the smaller
endpoint down and the larger one up. Preserve the order of reversed intervals.
Formatting uses the stored endpoints and performs no further refinement.
"""
function showinterval(io::IO, i::DyadicInterval; digits::Integer = 16)
    digits >= 0 || throw(ArgumentError("digits must be nonnegative"))
    scale = big(10)^digits
    function endpoint(x, divide)
        n = divide(x.m * scale, big(1) << x.e)
        whole, fraction = divrem(abs(n), scale)
        n < 0 && print(io, '-')
        print(io, whole)
        digits > 0 && print(io, '.', string(fraction; pad = digits))
    end
    down, up = isforward(i) ? (fld, cld) : (cld, fld)
    print(io, '[')
    endpoint(low(i), down)
    print(io, ", ")
    endpoint(high(i), up)
    print(io, ']')
end
showinterval(i::DyadicInterval; kwargs...) = showinterval(stdout, i; kwargs...)

Base.:+(d::DyadicInterval; precision = DEFAULT_PRECISION) = d
Base.:-(d::DyadicInterval; precision = DEFAULT_PRECISION) = DyadicInterval(-d.hi, -d.lo)

_lo(i::DyadicInterval) = i.lo
_hi(i::DyadicInterval) = i.hi
_lo(x::DyadicReal) = _arf(x)
_hi(x::DyadicReal) = _arf(x)

function Base.:+(a::AbstractDyadic, b::AbstractDyadic; precision = DEFAULT_PRECISION)
    DyadicInterval(_add(_lo(a), _lo(b)), _add(_hi(a), _hi(b)))
end
function Base.:-(a::AbstractDyadic, b::AbstractDyadic; precision = DEFAULT_PRECISION)
    DyadicInterval(_sub(_lo(a), _hi(b)), _sub(_hi(a), _lo(b)))
end

function Base.:*(d1::DyadicInterval, d2::DyadicInterval; precision = DEFAULT_PRECISION)
    a, b = d1.lo, d1.hi
    c, d = d2.lo, d2.hi
    if a <= 0 && b <= 0
        if 0 <= c && 0 <= d
            DyadicInterval(_mul(a, d), _mul(b, c))
        elseif d <= 0 <= c
            DyadicInterval(_mul(b, d), _mul(b, c))
        elseif c <= 0 <= d
            DyadicInterval(_mul(a, d), _mul(a, c))
        else # c, d ≤ 0
            DyadicInterval(_mul(b, d), _mul(a, c))
        end
    elseif a <= 0 <= b
        if 0 <= c && 0 <= d
            DyadicInterval(_mul(a, d), _mul(b, d))
        elseif d <= 0 <= c
            zero(DyadicInterval)
        elseif c <= 0 <= d
            DyadicInterval(min(_mul(a, d), _mul(b, c)), max(_mul(a, c), _mul(b, d)))
        else # c, d ≤ 0
            DyadicInterval(_mul(b, c), _mul(a, c))
        end
    elseif b <= 0 <= a
        if 0 <= c && 0 <= d
            DyadicInterval(_mul(a, c), _mul(b, c))
        elseif d <= 0 <= c
            DyadicInterval(max(_mul(a, c), _mul(b, d)), min(_mul(a, d), _mul(b, c)))
        elseif c <= 0 <= d
            zero(DyadicInterval)
        else # c, d ≤ 0
            DyadicInterval(_mul(b, d), _mul(a, d))
        end
    else # 0 ≤ a, b
        if 0 <= c && 0 <= d
            DyadicInterval(_mul(a, c), _mul(b, d))
        elseif d <= 0 <= c
            DyadicInterval(_mul(a, c), _mul(a, d))
        elseif c <= 0 <= d
            DyadicInterval(_mul(b, c), _mul(b, d))
        else # c, d ≤ 0
            DyadicInterval(_mul(b, c), _mul(a, d))
        end
    end
end

function Base.:^(i::DyadicInterval, p::Int64; precision = DEFAULT_PRECISION)
    p < 0 && throw(ArgumentError("Negative exponents not supported yet"))
    iszero(p) && return one(i)
    isodd(p) && return DyadicInterval(low(i)^p, high(i)^p)
    isbackward(i) && return dual(dual(i)^p)

    # Even powers increase with distance from zero.
    power(x) = p == 2 ? _mul(x, x) : _arf(DyadicReal(x)^p)
    a, b = i.lo, i.hi
    a >= 0 && return DyadicInterval(power(a), power(b))
    b <= 0 && return DyadicInterval(power(b), power(a))
    return DyadicInterval(Arf(0), power(max(-a, b)))
end

# An outer evaluation in a quantifier can retry the operation on a tighter box.
struct UncertainDivisor <: Exception end

function _check_divisor(i)
    if i.lo <= 0 <= i.hi || i.hi <= 0 <= i.lo
        if i.lo != i.hi && !isnothing(_range_precision())
            throw(UncertainDivisor())
        end
        throw(DomainError(i, "Interval contains 0"))
    end
end

# Round only the final quotients. A ball conversion can lose the sign of a
# wide divisor, and multiplying by a rounded reciprocal can lose exact hits.
function _quotient_bounds(a, b, c, d, precision)
    p = max(2, Base.checked_add(precision, 4))
    lo, hi = Arf(; prec = p), Arf(; prec = p)
    Arblib.div!(lo, a, b; prec = p, rnd = RoundDown)
    Arblib.div!(hi, c, d; prec = p, rnd = RoundUp)
    return DyadicInterval(lo, hi)
end

function Base.inv(i::DyadicInterval; precision = _working_precision())
    _check_divisor(i)
    u = Arf(1)
    return _quotient_bounds(u, i.hi, u, i.lo, precision)
end

function Base.:/(x::DyadicInterval, y::DyadicInterval; precision = _working_precision())
    # Keep generalized interval multiplication for improper operands.
    (isbackward(x) || isbackward(y)) && return x * inv(y; precision)
    _check_divisor(y)
    # Division reverses numerator order for negative divisors. For a fixed
    # numerator the quotient decreases with the divisor iff it is positive.
    a, b = y.lo > 0 ? (x.lo, x.hi) : (x.hi, x.lo)
    return _quotient_bounds(a, a >= 0 ? y.hi : y.lo,
        b, b >= 0 ? y.lo : y.hi, precision)
end

###############
# Comparisons #
###############

function Base.:(==)(i1::DyadicInterval, i2::DyadicInterval)
    return i1.lo == i2.lo && i1.hi == i2.hi
end

Base.:<(i1::AbstractDyadic, i2::AbstractDyadic) = high(i1) < low(i2)
Base.:<=(i1::AbstractDyadic, i2::AbstractDyadic) = high(i1) <= low(i2)

Base.:>(i1::AbstractDyadic, i2::AbstractDyadic) = low(i1) > high(i2)
Base.:>=(i1::AbstractDyadic, i2::AbstractDyadic) = low(i1) >= high(i2)

#########
# Utils #
#########

"""
Given precision `p` and interval `i`, compute a precision which is better than `p` and
is suitable for working with intervals of width `i`.

Taken from: https://github.com/andrejbauer/marshall/blob/c9f1f6466e879e8db11a12b9bc030e62b07d8bd2/src/eval.ml#L22-L26
"""
function make_prec(p::Int64, i::DyadicInterval)
    w = width(i)
    e1 = get_exp(w)
    e2 = max(get_exp(low(i)), get_exp(high(i)))
    max(2, p, (-5 * (e1 - e2)) >> 2)
end
