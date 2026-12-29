using DedekindCutArithmetic
using Test

@testset "simple arithmetic" begin
    a = RationalCauchyCut(1, 10)
    a_ref = 1 // 10
    for op in (+, -, *)
        b = op(a, a)
        i = refine!(b)
        @test width(i) <= DyadicReal(1, 53)
        @test Rational(low(i)) < op(a_ref, a_ref) < Rational(high(i))
    end

    b = -a
    i = refine!(b)
    @test width(i) <= DyadicReal(1, 53)
    @test Rational(low(i)) < -1 // 10 < Rational(high(i))

    ia2 = refine!(a^2)
    @test width(ia2) < DyadicReal(1, 53)
    @test Rational(low(ia2)) < 1 // 100 < Rational(high(ia2))

    ia3 = refine!(a^3)
    @test width(ia3) < DyadicReal(1, 53)
    @test Rational(low(ia3)) < 1 // 1000 < Rational(high(ia3))

    @test zero(ia2) == zero(typeof(ia2)) == DyadicReal(0, 0)
    @test one(ia2) == one(typeof(ia2)) == DyadicReal(1, 0)
end

@testset "square root" begin
    a = DyadicReal(2)
    sqrt2 = sqrt(a)

    isqrt2 = refine!(sqrt2; precision = 80)
    @test BigFloat(width(isqrt2)) <= 0x1p-80
    @test BigFloat(low(isqrt2)) <= sqrt(big(2)) <= BigFloat(high(isqrt2))

    isqrt2pow2 = refine!(sqrt2^2)
    @test BigFloat(width(isqrt2pow2)) <= 0x1p-53
    @test low(isqrt2pow2) <= 2 <= high(isqrt2pow2)
end

@testset "README example" begin
    my_sqrt(a) = @cut x ∈ ℝ, (x < 0) ∨ (x * x < a), (x > 0) ∧ (x * x > a)

    sqrt2 = my_sqrt(2) # lazy computation, however it is evaluated to 53 bits precision when printing

    isqrt2 = refine!(sqrt2; precision = 80)
    @test BigFloat(width(isqrt2)) <= 0x1p-80
    @test BigFloat(low(isqrt2)) <= sqrt(big(2)) <= BigFloat(high(isqrt2))
    @test isqrt2 == sqrt2.mpa

    my_max(f::Function) = @cut a ∈ ℝ, ∃(x ∈ [0, 1]:f(x) > a), ∀(x ∈ [0, 1]:f(x) < a)
    f = x -> x * (1 - x)
    fmax = my_max(f)
    ifmax = refine!(fmax)
    @test ifmax == fmax.mpa
    @test BigFloat(width(ifmax)) <= 0x1p-53
    @test low(ifmax) < 1 // 4 < high(ifmax)
end

@testset "exact macro" begin
    a = exact"0.1"
    @test a.num == 1
    @test a.den == 10

    # check denominator doesn't overflow
    a = exact"0.09999999999999999167332731531132594682276248931884765625"
    b = 9999999999999999167332731531132594682276248931884765625 // big(10)^56

    @test a.num == numerator(b)
    @test a.den == denominator(b)
end

@testset "Fair cut probes" begin
    dom = DyadicInterval(0, 1)
    quarter = DyadicReal(1, 2)
    f(x) = x * (1 - x)
    maximum_cut = @cut a ∈ [0, 1], ∃(x ∈ [0, 1]:f(x) > a), ∀(x ∈ [0, 1]:f(x) < a)
    result = refine!(maximum_cut; precision = 53)
    @test result isa DyadicInterval
    @test Rational(low(result)) <= 1//4 <= Rational(high(result))
    @test width(result) <= DyadicReal(1, 53)

    # At the first lower probe, the true strict predicate can yield forever.
    # The upper proof takes multiple turns and survives one-step requests.
    for mirror in (false, true)
        starts = Ref(0)
        function yielding(x)
            x == quarter && return missing
            return x < quarter
        end
        function upper(x)
            starts[] += 1
            function residual(i::DyadicInterval)
                width(i) > DyadicReal(1, 1) && return DyadicInterval(-1, 1)
                return quarter - x
            end
            return QuantifiedSearch(forall, dom, residual)
        end
        c = mirror ? DedekindCut(x -> upper(1 - x), x -> yielding(1 - x), dom) :
            DedekindCut(yielding, upper, dom)
        @test refine!(c; max_iter = 1) isa Unresolved
        @test refine!(c; max_iter = 1) isa Unresolved
        @test refine!(c; max_iter = 1) isa Unresolved
        @test starts[] == 1
        @test width(c.mpa) == DyadicReal(3, 2)
        r = refine!(c; precision = 20)
        v = mirror ? 3//4 : 1//4
        @test Rational(low(r)) <= v <= Rational(high(r))
        @test width(r) <= DyadicReal(1, 20)
    end
end

@testset "Certified bracket discovery" begin
    for v in (-(big(1) << 80), big(1) << 80)
        c = @cut x ∈ ℝ, x < v, x > v
        r = refine!(c; precision = 32, max_iter = 8)
        @test r isa Unresolved && isnothing(r.enclosure)
        @test isnothing(c.mpa)
        r = refine!(c; precision = 32)
        @test Rational(low(r)) <= v <= Rational(high(r))
        @test width(r) <= DyadicReal(1, 32)
    end

    # Equality at the first positive candidate must allow expansion to 2.
    tried = BigInt[]
    higher(x) = (push!(tried, x.m); x == 1 ? missing : x > 1)
    c = DedekindCut(x -> x < 1, higher)
    @test isnothing(refine!(c; max_iter = 1).enclosure)
    @test refine!(c; precision = 8) isa DyadicInterval
    @test 2 in tried
    @test low(c.mpa) <= 1 <= high(c.mpa)

    # A slow proof must not wait for exponentially many new candidates.
    counts = Dict{Rational{BigInt}, Int}()
    function delayed(x)
        q = Rational(x)
        counts[q] = get(counts, q, 0) + 1
        return counts[q] >= 12 ? x > 1 : missing
    end
    c = DedekindCut(x -> x < 1, delayed)
    for _ in 1:100
        refine!(c; max_iter = 1)
        isnothing(c.mpa) || break
    end
    @test c.mpa == DyadicInterval(-1, 2)
    @test length(counts) <= 13
    @test refine!(c; precision = 0, max_iter = 100) isa DyadicInterval
    @test low(c.mpa) <= 1 <= high(c.mpa)

    bounded = @cut x ∈ [2, 3], x < 2, x > 2
    @test refine!(bounded; max_iter = 0).enclosure == DyadicInterval(2, 3)
    for (v, c) in ((5, (@cut x ∈ [0, ∞], x < 5, x > 5)),
        (-5, (@cut x ∈ [-∞, 0], x < -5, x > -5)))
        r = refine!(c; precision = 12)
        @test low(r) <= v <= high(r)
        @test width(r) <= DyadicReal(1, 12)
    end
end
