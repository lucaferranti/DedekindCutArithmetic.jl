using Test, DedekindCutArithmetic
import Arblib
const DCA = DedekindCutArithmetic

@testset "Exact search boxes" begin
    n = big(1) << 600
    box = DyadicInterval(1, DyadicReal(n + 1, 600))
    @test box.lo isa Arblib.Arf && box.hi isa Arblib.Arf
    @test Rational(high(box)) == (n + 1) // n
    @test Rational(low(DyadicInterval(n + 1))) == n + 1
    @test isbackward(dual(box))
    left, right = split(box)
    @test left.hi === right.lo
    @test Rational(midpoint(box)) == (2n + 1) // (2n)
    @test Arblib.bits(left.hi) == 602
    @test width(left) == width(right) == DyadicReal(1, 601)

    h = (big(1) << 100) + 4
    domain = DyadicInterval(1, h)
    image = inv(domain; precision = 256)
    @test 0 < Rational(low(image)) <= 1 // h
    @test high(image) == 1
    @test domain == DyadicInterval(1, h)
    @test Rational(high(first(split(domain)))) == (h + 1) // 2
end

@testset "Ball arithmetic" begin
    q = RationalCauchyCut(1, 3)
    scale = DyadicReal(big(1) << 300)
    for (x, v) in (((q + DyadicReal(1, 2)) * (q - 2), -35//36),
                   ((q + scale) - scale, 1//3), (q - q, 0), (1 / q, 3))
        for p in (0, 53, 256)
            i = refine!(x; precision = p)
            @test Rational(low(i)) <= v <= Rational(high(i))
            @test width(i) <= DyadicReal(1, p)
        end
    end
    root = sqrt(sqrt(DyadicReal(2)))
    for p in (53, 256, 1024)
        i = refine!(root; precision = p)
        @test 0 < Rational(low(i))^4 <= 2 <= Rational(high(i))^4
        @test width(i) <= DyadicReal(1, p)
    end
    i = refine!(sqrt(DyadicReal(2)); precision = 1024, max_iter = 0)
    @test Rational(low(i))^2 <= 2 <= Rational(high(i))^2
    @test width(i) <= DyadicReal(1, 1024)
    @test refine!(sqrt(DyadicReal(0))) == DyadicInterval(0)
    @test_throws DomainError refine!(sqrt(DyadicReal(-1)))
    c = DedekindCut(x -> x < 2, x -> x > 2, DyadicInterval(-1, 3))
    @test refine!(sqrt(c); max_iter = 0) isa Unresolved
    z = DedekindCut(x -> x < 0, x -> x > 0, DyadicInterval(0, 1))
    r = refine!(sqrt(z); precision = 32)
    @test 0 in r && width(r) <= DyadicReal(1, 32)
    j = refine!(sqrt(c))
    @test Rational(low(j))^2 <= 2 <= Rational(high(j))^2
end

mutable struct CountedLeaf <: DCA.AbstractCut
    visits::Int
end
function DCA._approximate(x::CountedLeaf, p, budget)
    x.visits += 1
    return DyadicInterval(1)
end

@testset "Shared arithmetic" begin
    leaf = CountedLeaf(0)
    x = leaf
    for _ in 1:12
        x = x + x
    end
    @test refine!(x) == DyadicInterval(4096)
    @test leaf.visits == 1
    @test refine!(x; precision = 1024) == DyadicInterval(4096)
    @test leaf.visits == 1

    y = leaf * RationalCauchyCut(1, 3)
    i = refine!(y)
    visits = leaf.visits
    @test refine!(y) == refine!(y; precision = 20) == i
    @test leaf.visits == visits
    j = refine!(y; precision = 256)
    @test leaf.visits > visits
    @test Rational(low(j)) <= 1//3 <= Rational(high(j))
    @test width(j) <= DyadicReal(1, 256)
end

mutable struct TracedThird <: DCA.AbstractCut
    requests::Vector{Int}
end
function DCA._approximate(x::TracedThird, p, budget)
    push!(x.requests, p)
    return DCA._approximate(RationalCauchyCut(1, 3), p, budget)
end

@testset "Precision history and cache reuse" begin
    scale = big(1) << 300
    for sequence in ([53, 128, 256, 512, 1024], 53:100, 64:16:512, [256, 53, 128, 512, 256, 1024])
        leaf = TracedThird(Int[])
        x = (leaf + scale) - scale
        previous = -1
        for p in sequence
            empty!(leaf.requests)
            i = refine!(x; precision = p, max_iter = previous < 0 ? 1 : 0)
            @test Rational(low(i)) <= 1//3 <= Rational(high(i))
            @test 0 <= Rational(width(i)) <= 1 // (big(1) << p)
            if previous < 0
                @test length(leaf.requests) == 2
            elseif p <= previous
                @test isempty(leaf.requests)
            else
                @test length(leaf.requests) <= 1
            end
            empty!(leaf.requests)
            @test refine!(x; precision = p, max_iter = 0) == i
            @test isempty(leaf.requests)
            previous = max(previous, p)
        end
    end

    # A cached exact midpoint retains every bit, even at low working precision.
    leaf = CountedLeaf(0)
    exact = BinaryCompositeCut((a, b; precision) -> DyadicInterval(scale + 1), leaf, DyadicReal(1))
    @test refine!(exact; precision = 8, max_iter = 0) == DyadicInterval(scale + 1)
    @test refine!(exact; precision = 1024, max_iter = 0) == DyadicInterval(scale + 1)
    @test leaf.visits == 1

    leaf = TracedThird(Int[])
    den = big(1) << 200
    quotient = 1 / (leaf - RationalCauchyCut(big(1)//3 - 1//den))
    for p in (53, 128, 256, 512, 1024)
        empty!(leaf.requests)
        i = refine!(quotient; precision = p)
        @test Rational(low(i)) <= den <= Rational(high(i))
        @test width(i) <= DyadicReal(1, p)
        p > 53 && @test length(leaf.requests) == 1
    end
end

@testset "Current deficit and best enclosure are independent" begin
    # All three extensions enclose zero. The middle one is intentionally
    # much looser, so its deficit should produce a large jump on retry.
    requests = Int[]
    function varying(a, b; precision)
        push!(requests, precision)
        precision < 64 && return DyadicInterval(0, DyadicReal(1, 60))
        precision < 150 && return DyadicInterval(0, 1)
        return DyadicInterval(0)
    end
    child = BinaryCompositeCut(varying, DyadicReal(0), DyadicReal(0))
    x = -child
    first = refine!(x; precision = 53)
    @test 0 in first && width(first) <= DyadicReal(1, 53)
    failed = refine!(x; precision = 80, max_iter = 0)
    @test failed isa Unresolved && failed.enclosure == first
    empty!(requests)
    @test refine!(x; precision = 53, max_iter = 0) == first
    @test isempty(requests)
    @test refine!(x; precision = 80, max_iter = 1) == DyadicInterval(0)
    @test length(requests) == 2 && requests[1] < 150 <= requests[2]

    fixed = BinaryCompositeCut(+, DyadicInterval(1, 2), DyadicReal(1))
    for _ in 1:2
        u = refine!(fixed; precision = 53, max_iter = 2)
        @test u isa Unresolved
        @test low(u.enclosure) <= 2 < 3 <= high(u.enclosure)
    end
end

@testset "Nonfinite attempts preserve the best enclosure" begin
    # Simulate an operation that fails to obtain a finite bound at higher precision.
    f(x) = precision(x) < 80 ? x : inv(zero(x))
    y = DCA.UnaryCompositeCut(f, RationalCauchyCut(1, 3))
    @test refine!(y; precision = 100, max_iter = 0) === Unresolved(nothing)
    @test isnothing(y.cache.best)
    first = refine!(y; precision = 32)
    @test Rational(low(first)) <= 1//3 <= Rational(high(first))
    failed = refine!(y; precision = 100, max_iter = 1)
    @test failed isa Unresolved && failed.enclosure == first
    @test refine!(y; precision = 32, max_iter = 0) == first
end

@testset "Certified cache accuracy" begin
    scratch = Arblib.Arf()
    @test DCA._ball_accuracy(Arblib.Arb(1), scratch) == typemax(Int)
    for k in (-1200, 0, 1200), y in (Arblib.Arb(1//3), Arblib.Arb((1, 2)))
        ball = ldexp(y, k)
        bits = DCA._ball_accuracy(ball, scratch)
        diameter = ldexp(Arblib.radius(Arblib.Arf, ball), 1)
        @test DCA._target(bits + 1) < diameter <= DCA._target(bits)
    end
end

@testset "Directed search ranges" begin
    h = (big(1) << 300) + 3
    for (a, b) in ((-7, -2), (-3, 5), (0, 0), (1, 7)),
            (c, d) in ((-h, -3), (3, h)), p in (12, 256)
        x, y = DyadicInterval(a, b), DyadicInterval(c, d)
        q = /(x, y; precision = p)
        lo, hi = extrema(n // m for n in (a, b), m in (c, d))
        @test Rational(low(q)) <= lo <= hi <= Rational(high(q))
        @test lo <= 0 || q.lo > 0
        @test hi >= 0 || q.hi < 0
        @test y == DyadicInterval(c, d)
        @test inv(y; precision = p) == /(DyadicInterval(1), y; precision = p)
    end
    @test DyadicInterval(3) / DyadicInterval(3) == DyadicInterval(1)
    @test DyadicInterval(3) / DyadicInterval(-3) == DyadicInterval(-1)
    for i in (DyadicInterval(-1, 1), DyadicInterval(0, 2), DyadicInterval(-2, 0))
        @test_throws DomainError DyadicInterval(1)/i
        s = QuantifiedSearch(exists, i, x -> DyadicInterval(1)/i)
        @test ismissing(advance!(s))
        @test_throws DomainError advance!(QuantifiedSearch(exists, i, x -> inv(DyadicInterval(0))))
    end
    for (a, b) in ((-h, -3), (-h, 3), (-1, h), (0, h), (3, h))
        x = DyadicInterval(a, b)
        y = DyadicInterval(a <= 0 <= b ? 0 : min(a^2, b^2), max(a^2, b^2))
        @test x^2 == y
        @test dual(x)^2 == dual(y)
        @test x == DyadicInterval(a, b)
    end
end

@testset "Interrupted operands do not inflate precision" begin
    calls = Ref(0)
    c = DedekindCut(x -> (calls[] += 1; x < 1), x -> x > 1, DyadicInterval(0, 1))
    y = c + 1
    # The right operand populates the pass cache before y reuses c.
    guard = y.cache.guard
    @test refine!(y + c; precision = 256, max_iter = 1) isa Unresolved
    @test y.cache.guard == guard
    for _ in 1:700
        refine!(y; precision = 256, max_iter = 1) isa DyadicInterval && break
    end
    @test refine!(y; precision = 256, max_iter = 0) isa DyadicInterval
    calls[] = 0
    @test 2 in refine!(y; precision = 257)
    @test calls[] < 30
end
