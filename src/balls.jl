# A node retains its sources and its narrowest certified ball. Within a
# single evaluation pass even a wide intermediate can be shared.
mutable struct BallCache
    best::Union{Nothing, Arb}
end
BallCache() = BallCache(nothing)
const BallPass = IdDict{Any, Union{Nothing, Arb}}

struct UnaryCompositeCut{F} <: AbstractCut
    f::F
    child::AbstractDedekindReal
    cache::BallCache
end
UnaryCompositeCut(f, x) = UnaryCompositeCut(f, x, BallCache())

"""
A lazy binary arithmetic expression. Custom operations receive two
DyadicInterval enclosures and the working precision keyword.
"""
struct BinaryCompositeCut{F} <: AbstractCut
    f::F
    child1::AbstractDedekindReal
    child2::AbstractDedekindReal
    cache::BallCache
end
BinaryCompositeCut(f, x, y) = BinaryCompositeCut(f, x, y, BallCache())
const Composite = Union{UnaryCompositeCut, BinaryCompositeCut}

function _child_enclosure(child, precision, budget)
    return _enclosure(refine!(child; precision, max_iter = budget.remaining))
end

_interval(x::Arb) = DyadicInterval(Arblib.getinterval(x)...)
_interval(::Nothing) = nothing

function _asball(i::DyadicInterval, p)
    isforward(i) || throw(ArgumentError("expected a forward enclosure"))
    i.lo == i.hi && return Arb(i.lo; prec = p)
    return Arb((i.lo, i.hi); prec = p)
end

_ball(x::DyadicReal, p, budget, pass) = Arb(_arf(x); prec = p)
_ball(x::DyadicInterval, p, budget, pass) = _asball(x, p)
function _ball(x::RationalCauchyCut, p, budget, pass)
    # Divide exact integers, including the rounding error in the radius.
    iszero(x.den) && throw(DivideError())
    return Arb(x.num; prec = p) / Arb(x.den; prec = p)
end
function _ball(x, p, budget, pass)
    return get!(pass, x) do
        i = _child_enclosure(x, p, budget)
        isnothing(i) ? nothing : _asball(i, p)
    end
end

function _compute(d::UnaryCompositeCut, p, budget, pass)
    a = _ball(d.child, p, budget, pass)
    isnothing(a) && return nothing
    if d.f === sqrt
        a < 0 && throw(DomainError(a, "negative square root argument"))
        if !(a >= 0)
            # Ball conversion may have widened a certified [0, b] across
            # zero. Restrict to the nonnegative part only with that proof.
            x = d.child
            box = x isa DedekindCut ? x.mpa : x
            box isa DyadicInterval && box.lo >= 0 || return nothing
            return Arblib.sqrtpos(a)
        end
    end
    return d.f(a)
end

function _compute(d::BinaryCompositeCut, p, budget, pass)
    if !(d.f in (+, -, *, /))
        b = _child_enclosure(d.child2, p, budget)
        isnothing(b) && return nothing
        a = _child_enclosure(d.child1, p, budget)
        return isnothing(a) ? nothing : _asball(d.f(a, b; precision = p), p)
    end
    b = _ball(d.child2, p, budget, pass)
    isnothing(b) && return nothing
    if d.f === (/) && Arblib.contains_zero(b)
        iszero(b) && throw(DomainError(b, "Division by zero"))
        return nothing
    end
    a = _ball(d.child1, p, budget, pass)
    return isnothing(a) ? nothing : d.f(a, b)
end

function _ball(d::Composite, p, budget, pass)
    cache = d.cache
    return get!(pass, cache) do
        best = cache.best
        if isnothing(best) || Arblib.radius(Arf, best) > ldexp(Arf(1), -p-1)
            y = _compute(d, p, budget, pass)
            if !isnothing(y) && (isnothing(best) || Arblib.radius(y) <= Arblib.radius(best))
                cache.best = best = y
            end
        end
        # A cached exact child must not limit the parent's working precision.
        return isnothing(best) || precision(best) >= p ? best : Arb(best; prec = p)
    end
end

function _approximate(d::Composite, precision, budget)
    target = _target(precision)
    if !isnothing(d.cache.best)
        cached = _interval(d.cache.best)
        _width(cached) <= target && return cached
    end
    p = max(2, precision + 4)
    while true
        res = _interval(_ball(d, p, budget, BallPass()))
        if isnothing(res)
            extra = max(precision, 16)
        else
            w = _width(res)
            w <= target && return res
            extra = Int(exponent(w)) + precision + 3
        end
        _take_step!(budget) || return res
        p = Base.checked_add(p, extra)
    end
end
