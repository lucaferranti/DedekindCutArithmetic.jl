# A callback may produce a fixed interval or a refinable expression.
# Run both eager interval operations and lazy children at the solver's precision.
function _solver_range(f, box, p, budget)
    try
        return _with_callback(budget; precision = p) do
            _range_enclosure(f(box), p, budget)
        end
    catch err
        err isa Union{UncertainDivisor, UndecidedComparison} || rethrow()
        return nothing
    end
end

function _solver_slope(s, box, p, budget)
    if s.derivative === :auto
        return _with_callback(budget; precision = p) do
            _auto_slope(box, s.f, p, budget)
        end
    end
    return _solver_range(s.derivative, box, p, budget)
end

struct MaximumBox
    domain::DyadicInterval
    upper::Union{Nothing, Arf} # nothing until a finite range is known
    precision::Int
    point_width::Union{Nothing, Arf}
    retry::Bool
end

mutable struct ExtremumCut{F, D} <: AbstractCut
    f::F
    derivative::D
    minimize::Bool
    witness::Union{Nothing, Arf}
    lower::Union{Nothing, Arf}
    pending::Vector{MaximumBox}
    retry_precision::Int
end

function ExtremumCut(f, domain, derivative, minimize)
    isforward(domain) || throw(ArgumentError("expected a forward domain"))
    pending = [MaximumBox(domain, nothing, -1, nothing, false)]
    return ExtremumCut(f, derivative, minimize, nothing, nothing, pending, 0)
end

"""
    maximum(f, domain::DyadicInterval; derivative=:auto)

Return the refinable maximum value of a continuous function on a forward
compact interval. Supply a convergent outer interval extension `f(box)`,
including on singleton boxes. The callback and any captured values must
continue to describe the same function across requests.

Try the midpoint first. If the upper bound still exceeds the best witness
by more than the requested tolerance, use ForwardDiff by default when
supported to prove monotonicity. Its result
must enclose the derivative over the whole box. Pass `derivative=nothing`
for subdivision alone or supply a certified `derivative(box)` instead.
Each solver round evaluates one pending box or its two halves. Subsequent
calls to [`refine!`](@ref) reuse the witness and remaining cover.
"""
function Base.maximum(f, domain::DyadicInterval; derivative = :auto)
    return ExtremumCut(f, domain, derivative, false)
end

"""
    minimum(f, domain::DyadicInterval; derivative=:auto)

Return the refinable minimum value of a continuous function on a forward
compact interval. Supply a convergent outer interval extension as for
`maximum`. Use `:auto` for ForwardDiff, `nothing` for subdivision alone,
or a callback enclosing the derivative of `f` over each box.
"""
function Base.minimum(f, domain::DyadicInterval; derivative = :auto)
    return ExtremumCut(f, domain, derivative, true)
end

# The queue always maximizes. Negate the enclosure, so even fixed-width
# integer constants such as typemin(Int) are safe to minimize.
function _objective_range(s, box, p, budget)
    i = _solver_range(s.f, box, p, budget)
    return s.minimize && !isnothing(i) ? -i : i
end

_dominated(s, upper) = !isnothing(upper) && !isnothing(s.lower) && upper <= s.lower

function _update_witness!(s, x, point, enclosure)
    isnothing(point) && isnothing(enclosure) && return
    # Even a loose range lower bound holds at the chosen point.
    lower = something(point, enclosure).lo
    if !isnothing(enclosure)
        lower = max(lower, enclosure.lo)
    end
    if isnothing(s.lower) || lower > s.lower
        s.lower = lower
        s.witness = x
    end
end

function _assess!(s, box, upper, p, target, budget, retried = false)
    enclosure = _objective_range(s, box, p, budget)
    if !isnothing(enclosure)
        upper = isnothing(upper) ? enclosure.hi : min(upper, enclosure.hi)
    end
    _dominated(s, upper) && return MaximumBox(box, upper, p, nothing, false)

    x = _midpoint(box)
    singleton = box.lo == box.hi
    point = if singleton || (!isnothing(enclosure) && enclosure.lo == enclosure.hi)
        enclosure
    else
        _objective_range(s, DyadicInterval(x), p, budget)
    end
    _update_witness!(s, x, point, enclosure)

    # Keep boxes within tolerance for tighter requests. A monotonicity
    # proof lets us replace an unresolved box by one point.
    if !singleton && !isnothing(s.derivative) &&
       (isnothing(upper) || isnothing(s.lower) || _sub(upper, s.lower) > target)
        slope = _solver_slope(s, box, p, budget)
        endpoint = _monotone_endpoint(box, slope, !s.minimize)
        if !isnothing(endpoint)
            return _assess!(s, DyadicInterval(endpoint), upper, p, target, budget)
        end
    end
    # An unfinished child can dominate the point width. Retry this box
    # before using that width to estimate the rounding error.
    iszero(budget.remaining) && return MaximumBox(box, upper, -1, nothing, false)
    # Retry a missing point once before allowing subdivision.
    return MaximumBox(box, upper, p, isnothing(point) ? nothing : _width(point),
        isnothing(point) && !retried)
end

# Keep the largest upper bound last. New ties go before older boxes, so
# unresolved siblings get a turn even when both inherit the same bound.
function _enqueue!(s, b)
    upper_lt(a, b) = !isnothing(a.upper) && (isnothing(b.upper) || a.upper < b.upper)
    k = searchsortedfirst(s.pending, b; lt = upper_lt)
    insert!(s.pending, k, b)
end

function _known_bounds(s::ExtremumCut)
    isnothing(s.lower) && return nothing
    upper = isempty(s.pending) ? s.lower : last(s.pending).upper
    isnothing(upper) && return nothing
    return s.minimize ? DyadicInterval(-upper, -s.lower) : DyadicInterval(s.lower, upper)
end

function _approximate(s::ExtremumCut, precision, budget)
    target = _target(precision)
    p = precision + 8
    while true
        bounds = _known_bounds(s)
        !isnothing(bounds) && _width(bounds) <= target && return bounds
        iszero(budget.remaining) && return bounds
        before = budget.remaining
        b = last(s.pending)
        # Re-evaluate old bounds at the new accuracy before subdividing.
        # This matters for captured constants and singleton domains.
        # Splitting cannot resolve roundoff in a point evaluation. Increase
        # precision by the observed deficit before creating more boxes.
        loose = !isnothing(b.point_width) && b.point_width > target
        refresh = b.precision < p || b.domain.lo == b.domain.hi || loose || b.retry
        boxes = refresh ? (b.domain,) : split(b.domain)
        # Siblings may share the same uncertain constant. Reuse the retry
        # precision when resuming interrupted work or evaluating new boxes.
        if b.retry
            previous = max(s.retry_precision, b.precision)
            s.retry_precision = max(p, Base.checked_add(previous, DEFAULT_PRECISION))
        end
        extra = loose ? Int(exponent(b.point_width)) + precision + 4 : 1
        work = max(p, s.retry_precision, b.precision + extra)
        children = map(boxes) do box
            _assess!(s, box, b.upper, work, target, budget, b.retry)
        end
        _finish_round!(budget, before)
        pop!(s.pending)
        # Dominated boxes form a prefix of the sorted queue.
        while !isempty(s.pending) && _dominated(s, first(s.pending).upper)
            popfirst!(s.pending)
        end
        for child in children
            _dominated(s, child.upper) || _enqueue!(s, child)
        end
    end
end

mutable struct BracketedRoot{F, D, C} <: AbstractCut
    f::F
    derivative::D
    contractor::C
    bracket::DyadicInterval
    left_sign::Union{Nothing, Int}
    precision::Int
    subdivisions::Int
    contractions::Int
end

"""
    bracketed_root(f, bracket::DyadicInterval; derivative=nothing, contractor=nothing)

Represent the unique isolated zero of a continuous residual on a forward
bracket. The caller guarantees uniqueness. Supply an outer interval extension
`f(box)`. Refinement checks for opposite endpoint signs or an exact endpoint
zero before using the bracket. Uncertain signs can yield `Unresolved(nothing)`.
Certified equal nonzero signs raise a `DomainError`.

Use `derivative=:auto` to differentiate the residual with ForwardDiff or
supply a `derivative(box)` callback. Either must enclose the derivative
throughout the box. Interval Newton is used when this enclosure excludes
zero. The default `nothing` disables differentiation. When dual numbers are
unsupported or the slope is inconclusive, refinement falls back to subdivision.

A specialized `contractor(box)` may return a forward interval guaranteed to
contain the root, or `nothing` to decline. If neither contracts the bracket sufficiently,
the solver uses certified subdivision. All callbacks must remain valid across
requests and return in bounded time.
"""
function bracketed_root(f, bracket::DyadicInterval; derivative = nothing, contractor = nothing)
    isforward(bracket) || throw(ArgumentError("expected a forward bracket"))
    BracketedRoot(f, derivative, contractor, bracket, nothing, 0, 0, 0)
end

_known_bounds(s::BracketedRoot) = isnothing(s.left_sign) ? nothing : s.bracket

function _residual_sign(i)
    isnothing(i) && return nothing
    i.hi < 0 && return -1
    i.lo > 0 && return 1
    i.lo == i.hi && return 0
    return nothing
end

function _certify_bracket!(s, p, budget)
    a, b = s.bracket.lo, s.bracket.hi
    left = _residual_sign(_solver_range(s.f, DyadicInterval(a), p, budget))
    right = _residual_sign(_solver_range(s.f, DyadicInterval(b), p, budget))
    if left === 0 || right === 0
        s.bracket = DyadicInterval(left === 0 ? a : b)
        s.left_sign = 0
    elseif isnothing(left) || isnothing(right)
        return false
    elseif left == right
        throw(DomainError(s.bracket, "residual has equal nonzero signs at both endpoints"))
    else
        s.left_sign = left
    end
    return true
end

function _contract!(s, image)
    isnothing(image) && return false
    old = s.bracket
    isforward(image) || throw(ArgumentError("expected a forward contractor image"))
    overlaps(old, image) || throw(ArgumentError("contraction excluded the entire bracket"))
    next = DyadicInterval(max(old.lo, image.lo), min(old.hi, image.hi))
    # Require a substantial reduction so weak contractions cannot stall progress.
    _width(next) <= ldexp(_width(old), -1) || return false
    s.bracket = next
    s.contractions += 1
    return true
end

function _round_outward(i::DyadicInterval, p)
    Arblib.bits(i.lo) <= p && Arblib.bits(i.hi) <= p && return i
    lo, hi = Arf(; prec = p), Arf(; prec = p)
    Arblib.set_round!(lo, i.lo; prec = p, rnd = RoundDown)
    Arblib.set_round!(hi, i.hi; prec = p, rnd = RoundUp)
    return DyadicInterval(lo, hi)
end

function _newton_image(m, value, slope, p)
    # Exact polynomial residuals can multiply the number of significant
    # bits at every step. Round only after the sign and zero checks.
    work = Base.checked_add(p, 8)
    residual = _round_outward(value, work)
    image = DyadicInterval(m) - residual * inv(slope; precision = p)
    # Reserve the integer part of each endpoint for absolute accuracy.
    # Intersect with the original bracket only after rounding outward.
    integer_bits = max(0, Arblib.abs_bound_lt_2exp(image.lo),
        Arblib.abs_bound_lt_2exp(image.hi))
    return _round_outward(image, Base.checked_add(work, integer_bits))
end

function _root_step!(s, p, budget)
    box = s.bracket
    if !isnothing(s.contractor)
        image = _with_callback(() -> s.contractor(box), budget; precision = p)
        _contract!(s, image) && return true
    end
    m = _midpoint(box)
    value = _solver_range(s.f, DyadicInterval(m), p, budget)
    sign = _residual_sign(value)
    if sign === 0
        s.bracket = DyadicInterval(m)
        return true
    end
    if !isnothing(s.derivative) && !isnothing(value)
        slope = _solver_slope(s, box, p, budget)
        if !isnothing(slope) && (slope.lo > 0 || slope.hi < 0)
            image = _newton_image(m, value, slope, p)
            _contract!(s, image) && return true
        end
    end

    # Continuity and uniqueness preserve the original sign on each side
    # of the root, including after an interval Newton intersection.
    if !isnothing(sign)
        s.bracket = sign == s.left_sign ? DyadicInterval(m, box.hi) :
                    DyadicInterval(box.lo, m)
    else
        # The root can be exactly at m without a singleton residual.
        # Probe both quarters so an undecidable midpoint cannot block it.
        lo, hi = box.lo, box.hi
        for x in thirds(box)
            v = _residual_sign(_solver_range(s.f, DyadicInterval(x), p, budget))
            isnothing(v) && continue
            if v == 0
                lo = hi = _arf(x)
                break
            elseif v == s.left_sign
                lo = _arf(x)
            else
                hi = min(hi, _arf(x))
            end
        end
        lo == box.lo && hi == box.hi && return false
        s.bracket = DyadicInterval(lo, hi)
    end
    s.subdivisions += 1
    return true
end

function _approximate(s::BracketedRoot, precision, budget)
    target = _target(precision)
    while budget.remaining > 0 && (isnothing(s.left_sign) || _width(s.bracket) > target)
        before = budget.remaining
        s.precision = max(s.precision, precision + 8)
        step! = isnothing(s.left_sign) ? _certify_bracket! : _root_step!
        progressed = step!(s, s.precision, budget)
        # If nested work exhausted the budget, resume at the same precision.
        if !progressed && budget.remaining > 0
            s.precision += 32
        end
        _finish_round!(budget, before)
    end
    return _known_bounds(s)
end
