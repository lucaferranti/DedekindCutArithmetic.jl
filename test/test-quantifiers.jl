using DedekindCutArithmetic
using Test
import ForwardDiff
const DCA = DedekindCutArithmetic

@testset "Universal quantifier" begin
    @test @∀ x ∈ [0, 1]:x > -1
    @test @∀ x ∈ [0, 1]:x > -0.0001
    @test @∀ x ∈ [0, 1]:x < 2
    @test @∀ x ∈ [0, 1]:x < 1.0001

    @test @∀ x ∈ [0, 1]:x > exact"-0.1e-12"

    @test !(@∀ x ∈ [0, 1]:x > 0.0001)
    @test !(@∀ x ∈ [0, 1]:x < 0.9999)
end

@testset "Existential quantifier" begin
    @test @∃ x ∈ [0, 1]:x > -1
    @test @∃ x ∈ [0, 1]:x > 0.9999
    @test @∃ x ∈ [0, 1]:x < 2
    @test @∃ x ∈ [0, 1]:x < 0.0001

    @test !(@∃ x ∈ [0, 1]:x > 1.0001)
    @test !(@∃ x ∈ [0, 1]:x < -0.0001)
end

@testset "Certified range and point signs" begin
    dom = DyadicInterval(0, 1)
    tiny = RationalCauchyCut(1, big(1) << 100)
    @test @∃ x ∈ [0, 1]:(0 * x) < tiny
    @test @∀ x ∈ [0, 1]:(0 * x) < tiny
    for query in (exists, forall)
        @test query(dom, x -> 0 * x - tiny; precision = 8)
        @test !query(dom, x -> 0 * x + tiny; precision = 8)
        @test !query(dom, x -> 0 * x; precision = 0)
        @test query(dom, x -> -tiny)
        @test query(dom, x -> -(1 / (0 * x + tiny)); precision = 8)
        @test_throws DomainError query(dom, x -> 1 / (0 * x))
        @test_throws ArgumentError query(dual(dom), x -> -tiny)
        @test_throws ArgumentError query(dom, x -> dual(DyadicInterval(0, 1)))
    end

    # A predicate cut can also be captured in a lazy subexpression.
    v = DyadicReal(1, 100)
    c = DedekindCut(x -> x < v, x -> x > v, DyadicInterval(-1, 1))
    @test exists(dom, x -> 0 * x - c)
    @test forall(dom, x -> 0 * x - c)
    @test !exists(dom, x -> 0 * x + c)
    @test !forall(dom, x -> 0 * x + c)

    # Every callback receives a forward box. The negative values are away
    # from the midpoint, so midpoint evidence alone cannot decide the search.
    saw_backward = Ref(false)
    function right_witness(x::DyadicInterval)
        saw_backward[] |= isbackward(x)
        return DyadicReal(3, 2) - x
    end
    @test exists(dom, right_witness)
    @test !forall(dom, x -> -right_witness(x))
    @test !saw_backward[]
    @test forall(dom, x -> x * (1 - x) - DyadicReal(3, 3))
    @test !exists(dom, x -> DyadicReal(3, 3) - x * (1 - x))

    # Explicit working precision reaches eager operations inside the callback.
    calls = Ref(0)
    f(x) = (calls[] += 1; 0 * x - tiny)
    @test exists(dom, f; precision = 101)
    @test calls[] == 1
end

@testset "Certified zero slopes" begin
    dom = DyadicInterval(0, 1)
    @test advance!(QuantifiedSearch(exists, dom, x -> x - x)) === false
    tiny = DyadicReal(1, 100)
    @test advance!(QuantifiedSearch(forall, dom, x -> x - x - tiny)) === true

    # Stripping the dual would give a spurious zero derivative. The right
    # half contains a witness that the left endpoint cannot reveal.
    f(x) = DyadicReal(3, 2) - ForwardDiff.value(x)
    s = QuantifiedSearch(exists, dom, f)
    @test ismissing(advance!(s))
    @test advance!(s; max_iter = 10) === true
end

@testset "Resumable quantified search" begin
    dom = DyadicInterval(0, 1)
    for query in (exists, forall)
        boxes = Tuple{Rational{BigInt}, Rational{BigInt}}[]
        function residual(i::DyadicInterval)
            push!(boxes, (Rational(low(i)), Rational(high(i))))
            # A valid loose extension on every nontrivial box touching zero.
            # Searching that branch to completion would hide the right witness.
            low(i) == 0 < high(i) && return DyadicInterval(-1, 1)
            y = DyadicReal(3, 2) - i
            return query === exists ? y : -y
        end
        s = QuantifiedSearch(query, dom, residual)
        @test ismissing(advance!(s; max_iter = 0))
        @test isempty(boxes)
        @test ismissing(advance!(s))
        @test ismissing(advance!(s))
        answer = advance!(s; max_iter = 20)
        @test answer === (query === exists)
        @test count(==((0, 1)), boxes) == 1
        n = length(boxes)
        @test advance!(s; max_iter = 0) === answer
        @test length(boxes) == n
    end

    # Discharge the left half, pause, and resume the cover on the right.
    seen = Tuple{Rational{BigInt}, Rational{BigInt}}[]
    function negative(i::DyadicInterval)
        push!(seen, (Rational(low(i)), Rational(high(i))))
        high(i) == 1 && width(i) > DyadicReal(1, 2) && return DyadicInterval(-1, 1)
        return DyadicInterval(-1)
    end
    s = QuantifiedSearch(forall, dom, negative)
    @test ismissing(advance!(s; max_iter = 2))
    @test advance!(s; max_iter = 3) === true
    @test count(==((0, 1//2)), seen) == 1
    @test_throws ArgumentError advance!(s; max_iter = -1)
end

@testset "Callback scope and query reuse" begin
    dom = DyadicInterval(0, 1)
    pending = DCA.PendingQueries()
    DCA._with_budget(10) do ctx
        function query(domain, threshold)
            DCA._with_callback(ctx; precision = 17, queries = pending) do
                exists(domain, x -> x - threshold)
            end
        end
        @test query(dom, DyadicReal(2))
        first_search = only(pending.searches)
        @test query(dom, DyadicReal(4, 1))
        @test only(pending.searches) === first_search
        @test !query(dom, DyadicReal(-1))
        @test query(DyadicInterval(-3, -2), DyadicReal(-1))

        DCA._with_callback(ctx; precision = 17, queries = pending) do
            inner = QuantifiedSearch(exists, dom, x -> error("stop"); precision = 80)
            @test_throws ErrorException advance!(inner)
            @test DCA._working_precision() == 17
            @test ctx.queries === pending
            @test isnothing(fetch(@async DCA._context()))
        end
        @test isnothing(ctx.queries)
        @test isnothing(ctx.precision)
    end
    @test isnothing(DCA._context())
end

@testset "Nested searches and finite domains" begin
    dom = DyadicInterval(0, 1)
    function nested(i::DyadicInterval)
        # Reconstruct the same numeric capture on replay at a fixed point.
        a = low(i) - low(i) + DyadicReal(3, 2)
        return exists(dom, (y::DyadicInterval) -> a - y) ? -1 : 1
    end
    search = QuantifiedSearch(forall, dom, nested)
    answer = missing
    for _ in 1:32
        answer = advance!(search; max_iter = 1)
        ismissing(answer) || break
    end
    @test answer === true

    function fresh_capture(i::DyadicInterval)
        a = Ref(DyadicReal(3, 2))
        return exists(dom, (y::DyadicInterval) -> a[] - y) ? -1 : 1
    end
    @test advance!(QuantifiedSearch(forall, dom, fresh_capture); max_iter = 100) === true
    @test_throws ArgumentError macroexpand(@__MODULE__, :(@∀ x ∈ ℝ:x < 1))
end
