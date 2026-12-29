#######################################
# Abstract types and fallback methods #
#######################################

"""
Abstract type representing a generic real number.
"""
abstract type AbstractDedekindReal <: Real end

"""
Represents a dyadic number or a dyadic interval.
"""
abstract type AbstractDyadic <: AbstractDedekindReal end

"""
Abstract type for a generic cut.
"""
abstract type AbstractCut <: AbstractDedekindReal end

Base.isfinite(::AbstractDedekindReal) = true
Base.isnan(::AbstractDedekindReal) = false

"""
    Unresolved(enclosure)

A refinement stopped before reaching the requested accuracy. The field
`enclosure` holds the interval reached, or `nothing` when an operand's sign
or the finite bracket of a cut over the real line is still unknown.
"""
struct Unresolved{I}
    enclosure::I
end

_enclosure(u::Unresolved) = u.enclosure
_enclosure(i) = i

# Quantifiers invoked by a Boolean predicate can yield at a box boundary.
# Keep their certified work with the particular probe that invoked them.
abstract type AbstractQuantifiedSearch end
mutable struct PendingQueries
    searches::Vector{AbstractQuantifiedSearch}
    cursor::Int
end
PendingQueries() = PendingQueries(AbstractQuantifiedSearch[], 0)

# Nested calls share the remaining steps. Precision and resumable queries
# belong to the callback currently running in this task.
mutable struct RefinementContext
    remaining::Int
    precision::Union{Nothing, Int}
    queries::Union{Nothing, PendingQueries}
end

function _context()::Union{Nothing, RefinementContext}
    return get(task_local_storage(), RefinementContext, nothing)
end

function _range_precision()
    ctx = _context()
    return isnothing(ctx) ? nothing : ctx.precision
end
_working_precision() = something(_range_precision(), DEFAULT_PRECISION)

function _with_callback(f, ctx; precision = ctx.precision, queries = nothing)
    previous = ctx.precision, ctx.queries
    ctx.precision = precision
    if !isnothing(queries)
        queries.cursor = 0
        ctx.queries = queries
    end
    try
        return f()
    finally
        ctx.precision, ctx.queries = previous
    end
end

function _with_budget(f, max_iter::Integer)
    max_iter >= 0 || throw(ArgumentError("max_iter must be nonnegative"))
    budget = _context()
    if isnothing(budget)
        budget = RefinementContext(max_iter, nothing, nothing)
        return task_local_storage(() -> f(budget), RefinementContext, budget)
    end

    # A nested request (including one made by a cut predicate) can impose
    # a smaller limit, but all work it performs counts against its caller.
    max_iter >= budget.remaining && return f(budget)
    reserved = budget.remaining - max_iter
    budget.remaining -= reserved
    try
        return f(budget)
    finally
        budget.remaining += reserved
    end
end

function _take_step!(budget)
    iszero(budget.remaining) && return false
    budget.remaining -= 1
    return true
end

# Charge the round only if nested work hasn't already spent a step.
_finish_round!(budget, before) = budget.remaining == before && _take_step!(budget)

struct UndecidedComparison <: Exception end

"""
    refine!(x; precision=53, max_iter=1000)

Return a forward `DyadicInterval` of width at most `2^-precision` for an
exact real with valid defining bounds. Otherwise return an [`Unresolved`](@ref)
containing the interval reached, or `nothing` while a finite cut bracket or
arithmetic enclosure is still unknown. A fixed interval retains its original width.
A reversed interval cannot serve as an outer enclosure of a real.

`max_iter` bounds cut-probe rounds, arithmetic and comparison retries, and
quantified search steps and solver rounds. A probe can advance one box in a pending query.
Nested refinements share the available budget. Direct evaluation of leaves,
reading cached bounds and the first arithmetic evaluation require no iterations.
The budget cannot interrupt arbitrary Julia code inside a predicate.
"""
function refine!(x::AbstractDedekindReal; precision::Integer = DEFAULT_PRECISION,
        max_iter::Integer = 1000)
    precision >= 0 || throw(ArgumentError("precision must be nonnegative"))
    p = Int(precision)
    return _with_budget(max_iter) do budget
        i = _approximate(x, p, budget)
        isnothing(i) && return Unresolved(nothing)
        isforward(i) || throw(ArgumentError("expected a forward enclosure"))
        _width(i) <= _target(p) ? i : Unresolved(i)
    end
end

"""
    approximate(T, x; precision=Base.precision(T), max_iter=1000)

Refine `x` to an absolute width of at most `2^-precision` and convert the
midpoint to floating-point type `T` for plotting. Return the original
[`Unresolved`](@ref) if refinement did not reach that width.

Before conversion the midpoint error is at most `2^(-precision-1)`.
Conversion can introduce additional rounding error or overflow. This does
not guarantee correct rounding of the exact real. For `BigFloat`, `precision`
also sets the significand length of the result.
"""
function approximate(::Type{T}, x::AbstractDedekindReal;
        precision::Integer = Base.precision(T),
        max_iter::Integer = 1000) where {T <: AbstractFloat}
    precision > 0 || throw(ArgumentError("precision must be positive"))
    i = refine!(x; precision, max_iter)
    i isa Unresolved && return i
    m = midpoint(i)
    return T === BigFloat ? BigFloat(m; precision) : T(m)
end

"""
    trycompare(op, x, y; precision=53, max_iter=1000)

Return `true` or `false` when the current enclosures prove the relation,
or `missing` if it remains undecided within the shared refinement budget.
Supported relations are `<`, `<=`, `>`, `>=`, `==` and `!=`. Disjoint intervals
prove inequality. Equal singleton enclosures prove equality.
"""
function trycompare end

function Base.show(io::IO, mime::MIME"text/plain", d::AbstractDedekindReal)
    i = _enclosure(refine!(d; precision = 53))
    isnothing(i) && return print(io, "Unresolved(nothing)")
    show(io, mime, i)
end
