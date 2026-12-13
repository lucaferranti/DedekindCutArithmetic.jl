"""
An exact rational represented by an integer numerator and a nonzero denominator.
Refinement rounds outward on the requested dyadic grid.
"""
struct RationalCauchyCut <: AbstractCut
    num::BigInt
    den::BigInt
end

RationalCauchyCut(x::Rational) = RationalCauchyCut(numerator(x), denominator(x))
function RationalCauchyCut(x::AbstractFloat)
    isfinite(x) || throw(DomainError(x, "expected a finite float"))
    RationalCauchyCut(Rational{BigInt}(x))
end

function _approximate(d::RationalCauchyCut, precision, budget)
    lower, remainder = fldmod(d.num << precision, d.den)
    lo = DyadicReal(lower, precision)
    iszero(remainder) && return DyadicInterval(lo)
    return DyadicInterval(lo, DyadicReal(lower + 1, precision))
end

for op in (:+, :-, :*)
    @eval function Base.$op(
            i1::DyadicInterval, c::RationalCauchyCut; precision = _working_precision())
        p = make_prec(precision, i1)
        $op(i1, refine!(c; precision = p); precision = p)
    end

    @eval function Base.$op(
            c::RationalCauchyCut, i2::DyadicInterval; precision = _working_precision())
        p = make_prec(precision, i2)
        $op(refine!(c; precision = p), i2; precision = p)
    end
end

function Base.:/(i::DyadicInterval, c::RationalCauchyCut; precision = _working_precision())
    iszero(c.num) && throw(DomainError(c.num, "Division by zero"))
    return *(i, RationalCauchyCut(c.den, c.num); precision)
end

function Base.:/(c::RationalCauchyCut, i::DyadicInterval; precision = _working_precision())
    p = make_prec(precision, i)
    return /(refine!(c; precision = p), i; precision = p)
end

mutable struct CutProbe
    point::DyadicReal
    queries::PendingQueries
    search::Union{Nothing, AbstractQuantifiedSearch}
    allowance::Int
    answer::Union{Missing, Bool}
end
CutProbe(x) = CutProbe(x, PendingQueries(), nothing, 1, missing)

mutable struct BracketSide
    next_point::DyadicReal
    pending::Vector{CutProbe}
    revisit::Bool
    bound::Union{Nothing, DyadicReal}
end
BracketSide(direction, bound) = BracketSide(DyadicReal(direction), CutProbe[], false, bound)

const CutPredicate = FunctionWrapper{Union{Bool, Missing, AbstractQuantifiedSearch},
    Tuple{AbstractDedekindReal}}

"""
    DedekindCut(lower, upper, bracket)
    DedekindCut(lower, upper)

Define a real by its strict lower and upper predicates. A supplied forward
dyadic bracket must contain the real. Without a bracket, test expanding dyadic
bounds until both sides are certified. The field `mpa` holds the best certified
bracket, or `nothing` while it is being discovered.

Each callback takes a dyadic probe and returns `true`, `false`, or `missing` to
yield. A callback can also return a [`QuantifiedSearch`](@ref). The cut stores
that search and advances it on subsequent turns at this probe. Each callback
must return control in bounded time and keep its mathematical predicate fixed.
"""
mutable struct DedekindCut <: AbstractCut
    const low::CutPredicate
    const high::CutPredicate
    mpa::Union{Nothing, DyadicInterval}
    discovery::Union{Nothing, Tuple{BracketSide, BracketSide}}
    probes::Union{Nothing, Tuple{CutProbe, CutProbe}}
    upper_first::Bool
end

function DedekindCut(lower, upper, bracket::DyadicInterval)
    isforward(bracket) || throw(ArgumentError("expected a forward cut bracket"))
    DedekindCut(lower, upper, bracket, nothing, nothing, false)
end

function _unbounded_cut(lower, upper, lo, hi)
    sides = (BracketSide(-1, lo), BracketSide(1, hi))
    DedekindCut(lower, upper, nothing, sides, nothing, false)
end
DedekindCut(lower, upper) = _unbounded_cut(lower, upper, nothing, nothing)

function _probe!(probe, predicate, budget)
    !ismissing(probe.answer) && return probe.answer
    probe.answer = try
        _with_budget(min(probe.allowance, budget.remaining)) do inner
            if isnothing(probe.search)
                result = _with_queries(() -> predicate(probe.point), probe.queries)
                result isa AbstractQuantifiedSearch || return result
                probe.search = result
            end
            return _advance_box!(probe.search, inner)
        end
    catch err
        err isa UndecidedComparison || rethrow()
        missing
    end
    if ismissing(probe.answer)
        probe.allowance = Base.checked_add(probe.allowance, 1)
    end
    return probe.answer
end

function _discover_side!(side, predicate, budget)
    !isnothing(side.bound) && return
    probe = if side.revisit && !isempty(side.pending)
        popfirst!(side.pending)
    else
        fresh = CutProbe(side.next_point)
        side.next_point = side.next_point << 1
        fresh
    end
    side.revisit = !side.revisit
    answer = _probe!(probe, predicate, budget)
    if ismissing(answer)
        push!(side.pending, probe)
    elseif answer
        side.bound = probe.point
        empty!(side.pending)
    end
end

function _cut_round!(d, budget)
    order = d.upper_first ? (2, 1) : (1, 2)
    d.upper_first = !d.upper_first
    predicates = (d.low, d.high)
    if isnothing(d.mpa)
        sides = d.discovery
        for k in order
            _discover_side!(sides[k], predicates[k], budget)
        end
        a, b = sides[1].bound, sides[2].bound
        if !isnothing(a) && !isnothing(b)
            a <= b || throw(ArgumentError("cut predicates certified inconsistent bounds"))
            d.mpa = DyadicInterval(a, b)
            d.discovery = nothing
        end
        return true
    end

    if isnothing(d.probes)
        d.probes = map(CutProbe, thirds(d.mpa))
    end
    lower, upper = d.probes
    for k in order
        _probe!(d.probes[k], predicates[k], budget)
    end
    if lower.answer === true || upper.answer === true
        a = lower.answer === true ? lower.point : low(d.mpa)
        b = upper.answer === true ? upper.point : high(d.mpa)
        d.mpa = DyadicInterval(a, b)
        d.probes = nothing
        return true
    end
    return ismissing(lower.answer) || ismissing(upper.answer)
end

function _approximate(d::DedekindCut, precision, budget)
    target = DyadicReal(1, precision)
    while budget.remaining > 0 && (isnothing(d.mpa) || width(d.mpa) > target)
        before = budget.remaining
        # Pay for a new probe pair once. On resumption even a one-step
        # request can spend its allowance inside the pending predicate.
        !isnothing(d.mpa) && isnothing(d.probes) && _take_step!(budget)
        keep_going = _cut_round!(d, budget)
        before == budget.remaining && _take_step!(budget)
        keep_going || break
    end
    return d.mpa
end

"""
Composite cut lazily representing the result of applying  an arithmetic unary operation `f` to `child`.
"""
struct UnaryCompositeCut{F} <: AbstractCut
    f::F
    child::AbstractCut
end

function _child_enclosure(child, precision, budget)
    return _enclosure(refine!(child; precision, max_iter = budget.remaining))
end

function _evaluate(d::UnaryCompositeCut, enclose, precision, budget)
    i = enclose(d.child, precision, budget)
    return isnothing(i) ? nothing : d.f(i; precision)
end

"""
Composite cut lazily representing the result of applying  an arithmetic binary operation `f` to `child1` and `child2`.
"""
struct BinaryCompositeCut{F} <: AbstractCut
    f::F
    child1::AbstractDedekindReal
    child2::AbstractDedekindReal
end

function _evaluate(d::BinaryCompositeCut, enclose, precision, budget)
    b = enclose(d.child2, precision, budget)
    isnothing(b) && return nothing
    if d.f === (/) && 0 in b
        iszero(width(b)) && throw(DomainError(b, "Division by zero"))
        return nothing
    end
    a = enclose(d.child1, precision, budget)
    return isnothing(a) ? nothing : d.f(a, b; precision)
end

function _approximate(d::Union{UnaryCompositeCut, BinaryCompositeCut}, precision, budget)
    target = DyadicReal(1, precision)
    p = precision
    while true
        res = _evaluate(d, _child_enclosure, p, budget)
        if isnothing(res)
            # No finite width to measure until the divisor separates from zero.
            extra = max(precision, 16)
        else
            w = width(res)
            w <= target && return res
            # floor(log2(w / target)) + one bit to round up and two guard bits.
            extra = ilog2(w.m) - w.e + precision + 3
        end
        _take_step!(budget) || return res
        p = Base.checked_add(p, extra)
    end
end

##################
# Real interface #
##################

Base.zero(::AbstractCut) = zero(DyadicReal)
Base.zero(::Type{<:AbstractCut}) = zero(DyadicReal)
Base.one(::AbstractCut) = one(DyadicReal)
Base.one(::Type{<:AbstractCut}) = one(DyadicReal)

#########################
# Arithmetic operations #
#########################

Base.:-(d::AbstractDedekindReal) = UnaryCompositeCut(-, d)

Base.:+(d1::AbstractDedekindReal, d2::AbstractDedekindReal) = BinaryCompositeCut(+, d1, d2)
Base.:-(d1::AbstractDedekindReal, d2::AbstractDedekindReal) = BinaryCompositeCut(-, d1, d2)
Base.:*(d1::AbstractDedekindReal, d2::AbstractDedekindReal) = BinaryCompositeCut(*, d1, d2)
Base.:/(d1::AbstractDedekindReal, d2::AbstractDedekindReal) = BinaryCompositeCut(/, d1, d2)

function trycompare(op, x::Union{AbstractDedekindReal, _Real},
        y::Union{AbstractDedekindReal, _Real}; precision::Integer = DEFAULT_PRECISION,
        max_iter::Integer = 1000)
    op in (<, <=, >, >=, ==, !=) || throw(ArgumentError("expected a comparison operator"))
    a, b = op === (>) || op === (>=) ? (y, x) : (x, y)
    a = convert(AbstractDedekindReal, a)
    b = convert(AbstractDedekindReal, b)
    strict = op === (<) || op === (>)
    return _with_budget(max_iter) do budget
        p = Int(precision)
        while true
            i = _child_enclosure(a, p, budget)
            j = _child_enclosure(b, p, budget)
            (isnothing(i) || isnothing(j)) && return missing
            if op === (==) || op === (!=)
                !overlaps(i, j) && return op === (!=)
                low(i) == high(i) == low(j) == high(j) && return op === (==)
            elseif strict
                high(i) < low(j) && return true
                low(i) >= high(j) && return false
            else
                high(i) <= low(j) && return true
                low(i) > high(j) && return false
            end
            _take_step!(budget) || return missing
            p = Base.checked_add(p, max(Int(precision), 1))
        end
    end
end

for op in (:<, :>, :<=, :>=)
    @eval function Base.$op(d1::AbstractDedekindReal, d2::AbstractDedekindReal)
        result = trycompare($op, d1, d2; max_iter = typemax(Int))
        ismissing(result) && throw(UndecidedComparison())
        return result
    end
end

function Base.sqrt(a::AbstractDedekindReal)
    fsqrt = isqrt(low(a).m >> low(a).e)
    upsqrt = isqrt((high(a).m >> high(a).e) + 1) + 1
    i = DyadicInterval(fsqrt, upsqrt)
    DedekindCut(x -> x < 0 || x * x < a, x -> x > 0 && x * x > a, i)
end

function Base.:^(x::AbstractCut, p::Integer)
    UnaryCompositeCut((i; precision) -> ^(i, p; precision), x)
end
