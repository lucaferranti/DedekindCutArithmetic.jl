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
