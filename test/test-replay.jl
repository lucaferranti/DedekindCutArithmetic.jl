using DedekindCutArithmetic, Test
import Arblib

# Bound the recurrences independently using a fixed denominator and
# directed integer operations. The exact seeds and iterates are positive.
function recurrence_bounds(kind, n)
    unit = big(1) << 1536
    a, b = fld(unit, 3), cld(unit, 3)
    for _ in 1:n
        if kind == :linear
            a, b = fld(a + unit, 2), cld(b + unit, 2)
        elseif kind == :nonlinear
            a, b = fld(a^2 + unit^2, 4unit), cld(b^2 + unit^2, 4unit)
        else
            a = isqrt(unit * (2unit + a))
            b = isqrt(unit * (2unit + b)) + 1
        end
    end
    return a // unit, b // unit
end

@testset "Pure recurrences" begin
    for kind in (:linear, :nonlinear, :radical), n in (16, 128, 512)

        lo, hi = recurrence_bounds(kind, n)
        y = replay(1//3) do x
            for _ in 1:n
                x = kind == :linear ? (x + 1)/2 :
                    kind == :nonlinear ? (x*x + 1)/4 : sqrt(2 + x)
            end
            return x
        end
        for p in (53, 256, 1024)
            i = refine!(y; precision = p)
            @test Rational(low(i)) <= lo <= hi <= Rational(high(i))
            @test width(i) <= DyadicReal(1, p)
            @test refine!(y; precision = p, max_iter = 0) == i
        end
    end
end

@testset "Replay shares inputs and cached results" begin
    calls = Int[]
    seed = replay(exact"0.3") do a
        push!(calls, precision(a))
        a
    end
    y = replay(seed, seed, 2) do a, b, scale
        # The two arguments must not alias each other or the seed's cache.
        Arblib.mul!(a, a, scale)
        a + b
    end
    @test isempty(calls)
    for p in (53, 256)
        before = length(calls)
        i = refine!(y; precision = p)
        @test length(calls) == before + 1
        @test Rational(low(i)) <= 9//10 <= Rational(high(i))
        @test width(i) <= DyadicReal(1, p)
        @test refine!(y; precision = 32, max_iter = 0) == i
        j = refine!(seed; precision = p, max_iter = 0)
        @test Rational(low(j)) <= 3//10 <= Rational(high(j))
        @test length(calls) == before + 1
    end
    @test issorted(calls) && first(calls) < last(calls)
    i = refine!(sqrt(y + exact"0.1") + 1; precision = 128)
    @test 2 in i && width(i) <= DyadicReal(1, 128)
    @test trycompare(<, y, 1; max_iter = 0) === true
end

@testset "Retries, uncertainty and solver state" begin
    work = Int[]
    y = replay(1//3, big(1) << 300) do a, scale
        push!(work, precision(a))
        (a + scale) - scale
    end
    u = refine!(y; max_iter = 0)
    @test u isa Unresolved
    @test Rational(low(u.enclosure)) <= 1//3 <= Rational(high(u.enclosure))
    @test length(work) == 1
    i = refine!(y; precision = 256)
    @test Rational(low(i)) <= 1//3 <= Rational(high(i))
    @test width(i) <= DyadicReal(1, 256)
    @test last(work) > first(work)

    calls = Ref(0)
    root = bracketed_root(x -> x^2 - 2, DyadicInterval(1, 2))
    value = replay(root) do x
        calls[] += 1
        inv(x - 1)
    end
    @test refine!(value; max_iter = 0) === Unresolved(nothing)
    @test calls[] == 0
    # The first round proves the bracket, which still permits division by zero.
    @test refine!(value; max_iter = 1) === Unresolved(nothing)
    @test calls[] == 1
    i = refine!(value; precision = 53)
    @test 0 < (Rational(low(i))-1)^2 <= 2 <= (Rational(high(i))-1)^2
    @test width(i) <= DyadicReal(1, 53)
    steps = root.subdivisions
    u = refine!(value; precision = 256, max_iter = 2)
    @test u isa Unresolved && width(u.enclosure) <= width(i)
    @test root.subdivisions == steps + 2
    before = calls[]
    @test refine!(value; precision = 53, max_iter = 0) isa DyadicInterval
    @test calls[] == before
    j = refine!(value; precision = 256)
    @test 0 < (Rational(low(j))-1)^2 <= 2 <= (Rational(high(j))-1)^2
    @test width(j) <= DyadicReal(1, 256)

    peak = maximum(x -> x*(1-x), DyadicInterval(0, 1))
    @test refine!(replay(sqrt, peak)) == DyadicInterval(DyadicReal(1, 1))
    @test forall(DyadicInterval(0, 1), x -> replay(t -> t - 2, x))
    @test refine!(replay(identity, DyadicInterval(1, 2)); max_iter = 1) isa Unresolved
    @test_throws ArgumentError refine!(replay(Float64, 1//3))
    @test_throws ErrorException refine!(replay(x -> error("kernel failed"), 1))
end
