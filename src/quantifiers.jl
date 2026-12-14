# A box can have irreducible width. Evaluate its expression once at the
# working precision, refining captured real leaves at the same precision.
function _range_enclosure(x, p, budget)
    return _child_enclosure(convert(AbstractDedekindReal, x), p, budget)
end

function _range_enclosure(x::Union{UnaryCompositeCut, BinaryCompositeCut}, p, budget)
    return _interval(_ball(x, max(2, p), budget, BallPass()))
end

function _monotone_endpoint(dom, f, universal, p, budget)
    d = try
        ForwardDiff.derivative(f, dom)
    catch err
        # A callback may supply an interval extension without supporting dual numbers.
        err isa Union{MethodError, UncertainDivisor} || rethrow()
        return nothing
    end
    slope = _range_enclosure(d, p, budget)
    isnothing(slope) && return nothing
    if low(slope) >= 0 && high(slope) > 0
        return universal ? high(dom) : low(dom)
    elseif high(slope) <= 0 && low(slope) < 0
        return universal ? low(dom) : high(dom)
    end
    return nothing
end

function _negative(i)
    isnothing(i) && return nothing
    high(i) < 0 && return true
    low(i) >= 0 && return false
    return nothing
end

function _check_box(dom, f, universal, p, budget)
    function sign_at(x)
        try
            return _negative(_range_enclosure(f(x), p, budget))
        catch err
            err isa UncertainDivisor || rethrow()
            return nothing
        end
    end
    # One point can witness existence or refute universality. The converse
    # requires a bound valid everywhere on this box.
    point = sign_at(DyadicInterval(midpoint(dom)))
    point === !universal && return point, false

    box = sign_at(dom)
    box === universal && return box, false
    isnothing(point) && return nothing, true

    endpoint = _monotone_endpoint(dom, f, universal, p, budget)
    isnothing(endpoint) && return nothing, false
    extreme = sign_at(DyadicInterval(endpoint))
    return extreme, isnothing(extreme)
end

mutable struct SearchBox
    domain::DyadicInterval
    precision::Int
    retried::Bool
    allowance::Int
    queries::PendingQueries
end
SearchBox(dom, p) = SearchBox(dom, p, false, max(1, p), PendingQueries())

"""
    QuantifiedSearch(exists, dom, f; precision=53)
    QuantifiedSearch(forall, dom, f; precision=53)

Start a strict-negativity query on a finite forward interval. Use [`advance!`](@ref)
to resume its pending boxes. The domain, function and captured values must
continue to describe the same problem throughout the search.
"""
mutable struct QuantifiedSearch{F} <: AbstractQuantifiedSearch
    const f::F
    const domain::DyadicInterval
    const universal::Bool
    const initial_precision::Int
    precision::Int
    pending::Vector{SearchBox}
    result::Union{Missing, Bool}

    function QuantifiedSearch(query, dom::DyadicInterval, f::F;
            precision::Integer = _working_precision()) where {F}
        query in (exists, forall) || throw(ArgumentError("expected exists or forall"))
        isforward(dom) || throw(ArgumentError("expected a forward search domain"))
        precision >= 0 || throw(ArgumentError("precision must be nonnegative"))
        p = Int(precision)
        new{F}(f, dom, query === forall, p, p, [SearchBox(dom, p)], missing)
    end
end

function _advance_box!(s::QuantifiedSearch, budget)
    !ismissing(s.result) && return s.result
    box = first(s.pending)
    # Keep the working precision of an interrupted nested query. Other
    # boxes may have raised the starting precision while it was waiting.
    if isempty(box.queries.searches)
        box.precision = max(box.precision, s.precision)
    end
    p = box.precision
    result, uncertain = try
        _with_queries(box.queries) do
            task_local_storage(_precision_key, p) do
                _check_box(box.domain, s.f, s.universal, p, budget)
            end
        end
    catch err
        err isa UndecidedComparison || rethrow()
        # A nested predicate yielded. Give the other boxes their turns.
        box.allowance = Base.checked_add(box.allowance, 1)
        push!(s.pending, popfirst!(s.pending))
        return missing
    end
    popfirst!(s.pending)
    if isnothing(result)
        if (uncertain && !box.retried) || iszero(width(box.domain))
            s.precision = Base.checked_add(p, DEFAULT_PRECISION)
            box.precision = s.precision
            box.retried = true
            push!(s.pending, box)
        else
            child_p = Base.checked_add(p, 1)
            for child in split(box.domain)
                push!(s.pending, SearchBox(child, child_p))
            end
        end
    elseif result != s.universal || isempty(s.pending)
        s.result = result
        empty!(s.pending)
    end
    return s.result
end

"""
    advance!(search::QuantifiedSearch; max_iter=1)

Process at most `max_iter` pending boxes, sharing the budget with nested
refinements. Return a certified Boolean when decided, or `missing` to resume
later. A completed search returns its answer without invoking the callback.
"""
function advance!(s::QuantifiedSearch; max_iter::Integer = 1)
    return _with_budget(max_iter) do budget
        while ismissing(s.result) && budget.remaining > 0
            before = budget.remaining
            # Bound a nested refinement even when the caller requests all boxes.
            _with_budget(min(budget.remaining, first(s.pending).allowance)) do inner
                _advance_box!(s, inner)
            end
            budget.remaining == before && _take_step!(budget)
        end
        s.result
    end
end

# Rebuilding a dyadic threshold produces a new BigInt with the same value.
# Compare those captures exactly. Other captured objects keep their identity.
_same_capture(a, b) = a === b
_same_capture(a::T, b::T) where {T <: Union{DyadicReal, DyadicInterval, BigInt}} = a == b
function _same_callback(f::F, g::F) where {F}
    f === g && return true
    ismutabletype(F) && return false
    return all(i -> isdefined(f, i) && isdefined(g, i) &&
                    _same_capture(getfield(f, i), getfield(g, i)), 1:fieldcount(F))
end
_same_callback(f, g) = false

function _pending_query!(pending, query, dom, f, precision)
    pending.cursor += 1
    k = pending.cursor
    changed = k <= length(pending.searches)
    if changed
        old = pending.searches[k]
        if _same_callback(old.f, f) && old.domain == dom &&
           old.universal == (query === forall) && old.initial_precision == precision
            return old, false
        end
    end
    s = QuantifiedSearch(query, dom, f; precision)
    if changed
        pending.searches[k] = s
    else
        push!(pending.searches, s)
    end
    return s, changed
end

function _quantify(dom, f, universal, precision)
    query = universal ? forall : exists
    pending = get(task_local_storage(), _queries_key, nothing)
    if isnothing(pending)
        s = QuantifiedSearch(query, dom, f; precision)
        answer = advance!(s; max_iter = typemax(Int))
    else
        # The enclosing probe or box already pays for this bounded evaluation.
        s, changed = _pending_query!(pending, query, dom, f, precision)
        budget = task_local_storage(_budget_key)
        answer = _advance_box!(s, budget)
        if changed && ismissing(answer)
            # Opaque captures can be freshly allocated on each call. Recompute
            # within the growing probe allowance when reuse cannot be justified.
            answer = advance!(s; max_iter = budget.remaining)
        end
    end
    ismissing(answer) && throw(UndecidedComparison())
    return answer
end

"""
    exists(dom, f; precision=53)

Check whether ``∃ x ∈ dom : f(x) < 0``. Supply an outer interval extension
of `f` on the forward domain. The initial arithmetic precision also applies
to captured exact reals. A negative point certifies a witness. When `f`
supports ForwardDiff on intervals, its derivative must enclose the derivative
throughout the box for the monotonicity shortcut.
"""
function exists(dom::DyadicInterval, f::Function; precision = _working_precision())::Bool
    return _quantify(dom, f, false, precision)
end

"""
    forall(dom, f; precision=53)

Check whether ``∀ x ∈ dom : f(x) < 0``. Supply an outer interval extension
of `f` on the forward domain. Negative upper bounds certify a cover, and a
point with a nonnegative lower bound certifies a counterexample. The same
interval and derivative extension requirements as [`exists`](@ref) apply.
"""
function forall(dom::DyadicInterval, f::Function; precision = _working_precision())::Bool
    return _quantify(dom, f, true, precision)
end
