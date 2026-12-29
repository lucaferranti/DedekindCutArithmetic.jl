using DedekindCutArithmetic
using Test

@testset "Rational enclosures and float conversion" begin
    @test_throws DivideError RationalCauchyCut(1, 0)
    @test_throws DivideError RationalCauchyCut(0, 0)
    @test_throws DivideError RationalCauchyCut(1 // 0)

    for p in (0, 1, 7, 53, 128), (n, d) in ((1, 3), (-1, 3), (1, -3), (-1, -3))

        q = n // d
        i = refine!(RationalCauchyCut(n, d); precision = p, max_iter = 0)
        step = 1 // (big(1) << p)
        @test isforward(i)
        @test Rational(low(i)) == floor(BigInt, q / step) * step
        @test Rational(high(i)) == ceil(BigInt, q / step) * step
        @test Rational(width(i)) == step
    end
    @test refine!(RationalCauchyCut(-3, 8); precision = 3) ==
          DyadicInterval(DyadicReal(-3, 3))
    for x in (Float16(0.1), 0.1f0, 0.1, nextfloat(0.0), BigFloat("0.1"))
        cut = RationalCauchyCut(x)
        @test cut.num // cut.den == Rational{BigInt}(x)
    end
    from_float = refine!(RationalCauchyCut(0.1); precision = 80)
    from_text = refine!(exact"0.1"; precision = 80)
    @test iszero(width(from_float))
    @test Rational(low(from_text)) <= 1 // 10 <= Rational(high(from_text))
    @test high(from_text) < low(from_float)
    @test_throws DomainError RationalCauchyCut(Inf)
end

@testset "Negative integer powers" begin
    n = -2
    for power in (x -> x^n, x -> x^(-2))
        q = RationalCauchyCut(1, 3)
        y = power(q - q + DyadicReal(1, 100))
        @test refine!(y; max_iter = 0) === Unresolved(nothing)
        i = refine!(y)
        @test Rational(low(i)) <= big(1) << 200 <= Rational(high(i))
        @test width(i) <= DyadicReal(1, 53)
        @test_throws DomainError refine!(power(RationalCauchyCut(0, 1)))
    end
    @test refine!(RationalCauchyCut(1, 1)^typemin(Int)) == DyadicInterval(1)
end

@testset "Bounded refinement" begin
    i = DyadicInterval(0, 1)
    @test refine!(i; precision = 0, max_iter = 0) === i
    @test_throws ArgumentError refine!(dual(i); precision = 0)
    @test_throws ArgumentError refine!(i; precision = -1)
    @test_throws ArgumentError refine!(i; max_iter = -1)

    probes = Ref(0)
    counted() = DedekindCut(x -> (probes[] += 1; x < DyadicReal(1, 1)),
        x -> x > DyadicReal(1, 1), i)
    a, b = counted(), counted()
    expression = -(a + b)
    for budget in (0, 2)
        probes[] = 0
        result = refine!(expression; precision = 20, max_iter = budget)
        @test result isa Unresolved
        @test probes[] == budget
        @test Rational(low(result.enclosure)) <= -1 <= Rational(high(result.enclosure))
    end
    result = refine!(expression; precision = 20, max_iter = 100)
    @test result isa DyadicInterval
    @test Rational(low(result)) <= -1 <= Rational(high(result))
    @test width(result) <= DyadicReal(1, 20)
end

@testset "Bounded ordering" begin
    for op in (<, <=, >, >=, ==, !=)
        @test trycompare(op, exact"0.3", 1; max_iter = 0) === op(3 // 10, 1)
        @test trycompare(op, 1, DyadicReal(1); max_iter = 0) === op(1, 1)
        @test ismissing(trycompare(op, RationalCauchyCut(1, 3), RationalCauchyCut(1, 3);
            precision = 4, max_iter = 3))
    end
    @test trycompare(<=, DyadicInterval(0, 1), 1; max_iter = 0) === true
    @test ismissing(trycompare(<, DyadicInterval(0, 1), 1; max_iter = 0))
    @test trycompare(<, exact"0.01", exact"0.02"; precision = 1, max_iter = 10) === true
    @test_throws ArgumentError trycompare(+, DyadicReal(1), DyadicReal(1))

    # A Boolean comparison inside a predicate inherits the enclosing request's budget.
    probes = Ref(0)
    half = DyadicReal(1, 1)
    a = DedekindCut(x -> (probes[] += 1; x < half), x -> x > half, DyadicInterval(0, 1))
    outer = DedekindCut(x -> a < half, x -> x > 1, DyadicInterval(0, 1))
    @test refine!(outer; precision = 12, max_iter = 3) isa Unresolved
    @test probes[] == 2
end

@testset "Composite working precision" begin
    scale = big(1) << 20
    a = DyadicReal(scale) * RationalCauchyCut(1, 3)
    coarse = refine!(a; precision = 53, max_iter = 0)
    @test coarse isa Unresolved
    @test Rational(low(coarse.enclosure)) <= scale // 3 <= Rational(high(coarse.enclosure))
    @test DyadicReal(1, 53) < width(coarse.enclosure) <= DyadicReal(scale, 53)

    for (expr, value) in ((a, scale // 3),
        (RationalCauchyCut(3 * scale + 1, 3)^2, (scale + 1 // 3)^2))
        result = refine!(expr; precision = 53, max_iter = 1)
        @test result isa DyadicInterval
        @test Rational(low(result)) <= value <= Rational(high(result))
        @test width(result) <= DyadicReal(1, 53)
    end

    # An irreducible operand still bounds the result after all retries.
    precisions = Int[]
    function product(a, b; precision)
        push!(precisions, precision)
        return a * b
    end
    fixed = BinaryCompositeCut(product, DyadicInterval(1, 2), DyadicReal(scale))
    result = refine!(fixed; precision = 53, max_iter = 3)
    @test result isa Unresolved
    @test low(result.enclosure) <= scale < 2 * scale <= high(result.enclosure)
    @test width(result.enclosure) < scale + 1
    @test length(precisions) == 4 && all(>(0), diff(precisions))
end

@testset "Divisor sign and quotient accuracy" begin
    den = big(1) << 100
    for s in (-1, 1)
        value = DyadicReal(s, 100)
        cut = DedekindCut(x -> x < value, x -> x > value, DyadicInterval(-1, 1))
        quotient = 1 / cut
        for expr in (quotient, -quotient, quotient + 3)
            result = refine!(expr; precision = 53, max_iter = 2)
            @test result isa Unresolved
            @test isnothing(result.enclosure)
        end
        @test ismissing(trycompare(<, quotient, 0; max_iter = 2))

        rational = RationalCauchyCut(s, den)
        for expr in (quotient, inv(rational), DyadicInterval(1) / rational)
            result = refine!(expr; precision = 53)
            @test result isa DyadicInterval
            @test Rational(low(result)) <= s * den <= Rational(high(result))
            @test width(result) <= DyadicReal(1, 53)
        end
    end

    @test_throws DomainError DyadicReal(1) / DyadicReal(0)
    @test_throws DomainError DyadicInterval(1) / RationalCauchyCut(0, 3)
    @test_throws DomainError refine!(1 / RationalCauchyCut(0, 3); max_iter = 0)
    zero_cut = DedekindCut(x -> x < 0, x -> x > 0, DyadicInterval(0))
    @test_throws DomainError refine!(1 / zero_cut; max_iter = 0)
end
