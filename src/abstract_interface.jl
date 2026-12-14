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

mutable struct RefinementBudget
    remaining::Int
end

const _precision_key = gensym(:working_precision)
_working_precision() = get(task_local_storage(), _precision_key, DEFAULT_PRECISION)

const _budget_key = gensym(:refinement_budget)

function _with_budget(f, max_iter::Integer)
    max_iter >= 0 || throw(ArgumentError("max_iter must be nonnegative"))
    budget = get(task_local_storage(), _budget_key, nothing)
    if isnothing(budget)
        budget = RefinementBudget(max_iter)
        return task_local_storage(() -> f(budget), _budget_key, budget)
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

# Quantifiers invoked by a Boolean predicate can yield at a box boundary.
# Keep their certified work with the particular probe that invoked them.
abstract type AbstractQuantifiedSearch end
const _queries_key = gensym(:pending_queries)
mutable struct PendingQueries
    searches::Vector{AbstractQuantifiedSearch}
    cursor::Int
end
PendingQueries() = PendingQueries(AbstractQuantifiedSearch[], 0)

function _with_queries(f, queries)
    queries.cursor = 0
    return task_local_storage(f, _queries_key, queries)
end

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
    trycompare(op, x, y; precision=53, max_iter=1000)

Return `true` or `false` when the current enclosures prove the relation,
or `missing` if it remains undecided within the shared refinement budget.
Supported relations are `<`, `<=`, `>`, `>=`, `==` and `!=`. Disjoint intervals
prove inequality. Equal singleton enclosures prove equality.
"""
function trycompare end

function Base.show(io::IO, ::MIME"text/plain", d::AbstractDedekindReal)
    i = _enclosure(refine!(d; precision = 53))
    isnothing(i) && return print(io, "Unresolved(nothing)")
    print(io, "[", BigFloat(low(i), RoundDown; precision = 53),
        ", ", BigFloat(high(i), RoundUp; precision = 53), "]")
end
