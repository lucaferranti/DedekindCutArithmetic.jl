using DedekindCutArithmetic
using Test

@testset "Basic interval construction" begin
    i1 = DyadicInterval(1, 2)
    @test i1 == DyadicInterval(DyadicReal(1, 0), DyadicReal(2, 0))

    @test isforward(i1)
    @test dual(i1) == DyadicInterval(DyadicReal(2, 0), DyadicReal(1, 0))
    @test isbackward(dual(i1))
    @test dual(dual(i1)) == i1
    @test zero(DyadicInterval) == DyadicInterval(zero(DyadicReal), zero(DyadicReal))

    result = refine!(i1; precision = 12345)
    @test result isa Unresolved
    @test result.enclosure === i1
    @test width(result.enclosure) == 1
end

@testset "Outward decimal display" begin
    format(i, n) = sprint(io -> showinterval(io, i; digits = n))
    i = DyadicInterval(DyadicReal(-1, 10), DyadicReal(1023, 10))
    @test format(i, 2) == "[-0.01, 1.00]"
    @test format(dual(i), 2) == "[1.00, -0.01]"
    @test format(i, 0) == "[-1, 1]"
    @test_throws ArgumentError format(i, -1)
    @test format(DyadicInterval(DyadicReal(1, 3)), 2) == "[0.12, 0.13]"
    third = refine!(RationalCauchyCut(1, 3); precision = 160)
    @test format(third, 45) == "[0." * repeat("3", 45) * ", 0." * repeat("3", 44) * "4]"
end

@testset "Midpoint approximations" begin
    x = sqrt(DyadicReal(2))
    for T in (Float16, Float32, Float64)
        y = approximate(T, x)
        @test y isa T && y ≈ sqrt(T(2))
    end
    y = approximate(BigFloat, x; precision = 160)
    @test precision(y) == 160
    @test abs(y - sqrt(BigFloat(2))) <= big(2.0)^(-159)
    @test_throws ArgumentError approximate(Float64, x; precision = 0)
    wide = DyadicInterval(0, 1)
    @test approximate(Float64, wide) === Unresolved(wide)
    root = bracketed_root(x -> 3*x - 1, wide)
    @test approximate(Float64, root; max_iter = 0) === Unresolved(nothing)
end

@testset "Basic set operations" begin
    @test overlaps(DyadicInterval(0, 1), DyadicInterval(DyadicReal(1, 1), 1))
    @test split(DyadicInterval(0, 2)) == (DyadicInterval(0, 1), DyadicInterval(1, 2))
    @test thirds(DyadicInterval(0, 2)) == (DyadicReal(1, 1), DyadicReal(3, 1))

    i = DyadicInterval(0, 1)
    @test low(i) == 0
    @test high(i) == 1
    @test midpoint(i) == DyadicReal(1, 1)
    @test width(i) == 1
    @test radius(i) == DyadicReal(1, 1)
end

@testset "Arithmetic operations" begin
    i1 = DyadicInterval(0, 1)
    i2 = DyadicInterval(2, 3)

    @test +i1 == i1
    @test -i2 == DyadicInterval(-3, -2)

    @test i1 + i2 == DyadicInterval(2, 4)
    @test i1 - i2 == DyadicInterval(-3, -1)

    @test i1 + DyadicReal(1) == i1 + 1 == DyadicInterval(1, 2)

    # TODO: more cases for multiplication
    @test i1 * i2 == DyadicInterval(0, 3)

    @test DyadicInterval(0, 1) < DyadicInterval(2, 3)
    @test DyadicInterval(0, 1) <= DyadicInterval(2, 3)
    @test DyadicInterval(2, 3) > DyadicInterval(0, 1)
    @test DyadicInterval(2, 3) >= DyadicInterval(0, 1)

    @test !(DyadicInterval(0, 2) < DyadicInterval(1, 3))
    @test !(DyadicInterval(1, 3) > DyadicInterval(0, 2))

    for p in (0, 2, 4), (a, b) in ((1, 2), (-3, -2), (-3, 2), (-1, 3), (0, 0))

        i = DyadicInterval(a, b)
        lo, hi = extrema(x^p for x in a:b)
        @test i^p == DyadicInterval(lo, hi)
        @test dual(i)^p == DyadicInterval(hi, lo)
    end

    @test DyadicInterval(-2, 2)^3 == DyadicInterval(-8, 8)
    @test DyadicInterval(2, -2)^3 == DyadicInterval(8, -8)
end

@testset "inexact arithmetic operations" begin
    i1 = DyadicInterval(1, 3)
    inv_i1 = inv(i1)
    @test 1 // 3 - 1 // (big(1) << 52) < low(inv_i1) < 1 // 3
    @test high(inv_i1) == 1

    inv_i2 = inv(i1; precision = 80)
    @test 1 // 3 - 1 // (big(1) << 79) < low(inv_i2) < 1 // 3
    @test high(inv_i2) == 1

    i2 = DyadicInterval(-1, 1)
    @test_throws DomainError inv(i2)
    @test_throws DomainError i1/i2

    div_int1 = DyadicInterval(1, 1) / DyadicInterval(1, 3)
    @test 1 // 3 - 1 // (big(1) << 52) < low(div_int1) < 1 // 3
    @test high(div_int1) == 1

    div_int2 = /(DyadicInterval(1, 1), DyadicInterval(1, 3); precision = 80)
    @test 1 // 3 - 1 // (big(1) << 79) < low(div_int2) < 1 // 3
    @test high(div_int2) == 1
end
