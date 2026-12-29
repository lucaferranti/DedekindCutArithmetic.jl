# A node retains its sources and its narrowest certified ball. Within a
# single evaluation pass even a wide intermediate can be shared.
mutable struct BallCache
    best::Union{Nothing, Arb}
    guard::Int
    accuracy::Int
end
BallCache() = BallCache(nothing, 4, typemin(Int))

mutable struct BallPass
    values::IdDict{Any, Union{Nothing, Arb}}
    incomplete::Bool
    radius::Arf # scratch space, shared only within this pass
end
BallPass() = BallPass(IdDict{Any, Union{Nothing, Arb}}(), false, Arf())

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

struct ReplayCut{F, T <: Tuple} <: AbstractCut
    kernel::F
    inputs::T
    cache::BallCache
end
const Composite = Union{UnaryCompositeCut, BinaryCompositeCut, ReplayCut}

"""
    replay(kernel, x, xs...)

Define a lazy real by running a pure numerical kernel on one or more exact
inputs. Each evaluation passes fresh Arblib `Arb` balls at the working
precision. The kernel must return one `Arb` enclosing the result for every
value in its input balls. Use enclosure-preserving arithmetic throughout.

```julia
y = replay(1//3) do x
    for _ in 1:512
        x = (x*x + 1)/4
    end
    x
end
refine!(y; precision = 256)
```

Only the inputs, kernel and best result are retained. A tighter request can
rerun the whole kernel several times. Pass refinable values as arguments,
keep captures fixed, and avoid side effects, randomness and conversions to
machine floats. Each call must terminate. A nonfinite result triggers a retry
within the shared [`refine!`](@ref) budget. Kernel exceptions propagate.
"""
function replay(kernel, x, xs...)
    inputs = map(v -> convert(AbstractDedekindReal, v), (x, xs...))
    return ReplayCut(kernel, inputs, BallCache())
end

function _child_enclosure(child, precision, budget, pass = nothing)
    result = refine!(child; precision, max_iter = budget.remaining)
    # A later branch can reuse the same unfinished operand from pass.values.
    if result isa Unresolved && !isnothing(pass)
        pass.incomplete = true
    end
    return _enclosure(result)
end

function _interval(x::Arb)
    # An exact midpoint can have more bits than the ball's working precision.
    Arblib.isexact(x) && return DyadicInterval(Arblib.midpoint(x))
    return DyadicInterval(Arblib.getinterval(x)...)
end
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
    return Arb(x.num; prec = p) / Arb(x.den; prec = p)
end
function _ball(x, p, budget, pass)
    return get!(pass.values, x) do
        i = _child_enclosure(x, p, budget, pass)
        isnothing(i) ? nothing : _asball(i, p)
    end
end

function _compute(d::ReplayCut, p, budget, pass)
    args = map(d.inputs) do x
        ball = _ball(x, p, budget, pass)
        # Arb is mutable. Keep the kernel's workspace separate from shared
        # inputs, including two arguments bound to the same expression.
        isnothing(ball) ? nothing : Arb(ball; prec = p)
    end
    any(isnothing, args) && return nothing
    y = d.kernel(args...)
    y isa Arb || throw(ArgumentError("a replay kernel must return an Arb enclosure"))
    return y
end

_known_bounds(x) = nothing
_known_bounds(x::DyadicInterval) = x
_known_bounds(x::DedekindCut) = x.mpa

function _compute(d::UnaryCompositeCut, p, budget, pass)
    a = _ball(d.child, p, budget, pass)
    isnothing(a) && return nothing
    if d.f === sqrt
        a < 0 && throw(DomainError(a, "negative square root argument"))
        if !(a >= 0)
            # Ball conversion may have widened a certified [0, b] across
            # zero. Restrict to the nonnegative part only with that proof.
            box = _known_bounds(d.child)
            !isnothing(box) && box.lo >= 0 || return nothing
            return Arblib.sqrtpos(a)
        end
    end
    return d.f(a)
end

function _compute(d::BinaryCompositeCut, p, budget, pass)
    b = _child_enclosure(d.child2, p, budget, pass)
    isnothing(b) && return nothing
    a = _child_enclosure(d.child1, p, budget, pass)
    return isnothing(a) ? nothing : _asball(d.f(a, b; precision = p), p)
end

const BallOperator = Union{typeof(+), typeof(-), typeof(*), typeof(/)}

function _compute(d::BinaryCompositeCut{<:BallOperator}, p, budget, pass)
    b = _ball(d.child2, p, budget, pass)
    isnothing(b) && return nothing
    if d.f === (/) && Arblib.contains_zero(b)
        iszero(b) && throw(DomainError(b, "Division by zero"))
        return nothing
    end
    a = _ball(d.child1, p, budget, pass)
    return isnothing(a) ? nothing : d.f(a, b)
end

# Largest integer a for which the diameter 2r is at most 2^-a.
# For a nonzero radius, 2^(e-1) <= r < 2^e. Equality on the left
# saves a bit. Exact balls satisfy every internal accuracy request.
function _ball_accuracy(y::Arb, r::Arf)
    Arblib.set!(r, Arblib.radref(y))
    iszero(r) && return typemax(Int)
    e = Arblib.abs_bound_lt_2exp(r)
    return Arblib.bits(r) == 1 ? -e : -e - 1
end

function _attempt!(d, p, budget, pass)
    cache = d.cache
    y = _compute(d, p, budget, pass)
    (isnothing(y) || !isfinite(y)) && return nothing
    best = cache.best
    if isnothing(best) || Arblib.radref(y) < Arblib.radref(best)
        cache.accuracy = _ball_accuracy(y, pass.radius)
        # Incomplete operands can dominate the radius independently of rounding.
        if !pass.incomplete && cache.accuracy != typemax(Int)
            cache.guard = max(4, p - cache.accuracy + 2)
        end
        cache.best = y
    end
    # Retry feedback must reflect this pass even when an older ball is tighter.
    return y
end

function _ball(d::Composite, p, budget, pass)
    cache = d.cache
    return get!(pass.values, cache) do
        if cache.accuracy < p
            y = _attempt!(d, p, budget, pass)
            !isnothing(y) && return y
        end
        best = cache.best
        # A cached exact child must not limit the parent's working precision.
        return isnothing(best) || precision(best) >= p ? best : Arb(best; prec = p)
    end
end

function _approximate(d::Composite, precision, budget)
    target = _target(precision)
    cache = d.cache
    if cache.accuracy >= precision
        cached = _interval(cache.best)
        _width(cached) <= target && return cached
    end

    # A previous loss of bits (e.g. cancellation) predicts the next
    # working precision. Only the extracted interval certifies success.
    p = Base.checked_add(precision, cache.guard)
    while true
        attempt = _attempt!(d, p, budget, BallPass())
        if isnothing(attempt)
            extra = max(precision, 16)
        else
            # Measure this attempt even if the cached ball is narrower.
            res = _interval(attempt)
            w = _width(res)
            w <= target && return res
            extra = Int(exponent(w)) + precision + 3
        end
        _take_step!(budget) || return _interval(cache.best)
        p = Base.checked_add(p, extra)
    end
end
