using DedekindCutArithmetic, Test
import Arblib, ForwardDiff

function check_value(i, value, p)
    @test i isa DyadicInterval
    @test Rational(low(i)) <= value <= Rational(high(i))
    @test 0 <= Rational(width(i)) <= 1 // (big(1) << p)
end

@testset "Maximum and arithmetic" begin
    domain = DyadicInterval(0, 1)
    calls = Ref(0)
    f(x) = (calls[] += 1; x * (1 - x))
    m = maximum(f, domain)
    r = sqrt(m)
    y = 1 / r
    @test calls[] == 0
    @test refine!(m; max_iter = 0) isa Unresolved
    partial = refine!(m; max_iter = 1)
    @test partial isa Unresolved && 1//4 in partial.enclosure
    for p in (53, 256, 1024)
        for (x, v) in ((m, 1//4), (r, 1//2), (y, 2))
            i = refine!(x; precision = p)
            check_value(i, v, p)
            before = calls[]
            @test refine!(x; precision = p, max_iter = 0) == i
            @test refine!(x; precision = p) == i
            @test calls[] == before
        end
    end
    @test isempty(m.pending)
    @test trycompare(==, m, DyadicReal(1, 2); max_iter = 0) === true
    @test_throws ArgumentError maximum(identity, dual(domain))
end

@testset "Minimum values and derivative modes" begin
    dom = DyadicInterval(0, 1)
    @test_throws ArgumentError minimum(identity, dual(dom))
    check_value(refine!(minimum(x -> typemin(Int), dom)), typemin(Int), 53)
    for (f, df, value) in ((identity, x -> 1, 0), (x -> -x, x -> -1, -1))
        for derivative in (:auto, df)
            m = minimum(f, dom; derivative)
            @test refine!(m; max_iter = 1) == DyadicInterval(value)
        end
        partial = refine!(minimum(f, dom; derivative = nothing); max_iter = 1)
        @test partial isa Unresolved && value in partial.enclosure
    end

    f(x) = (3*x - 1)^2 - 2
    m = minimum(f, dom; derivative = nothing)
    reference = -maximum(x -> -f(x), dom; derivative = nothing)
    for p in (12, 53)
        i = refine!(m; precision = p)
        check_value(i, -2, p)
        @test overlaps(i, refine!(reference; precision = p))
        @test refine!(m; precision = p, max_iter = 0) == i
    end
end

@testset "Maximum values and resumed covers" begin
    dom = DyadicInterval(-1, 1)
    for (f, value) in ((x -> -3, -3), (x -> 1//3, 1//3),
        (x -> 1 - x^4, 1), (x -> -(x^2 - 1)^2, 0), (x -> -x, 1))
        check_value(refine!(maximum(f, dom)), value, 53)
    end
    check_value(refine!(maximum(x -> x^2, DyadicInterval(3))), 9, 53)

    scale = big(1) << 100
    constant = maximum(x -> scale * RationalCauchyCut(1, 3), dom)
    check_value(refine!(constant; max_iter = 3), scale//3, 53)
    @test length(constant.pending) == 1

    # A non-dyadic maximizer keeps some of the cover live across requests.
    seen = DyadicInterval[]
    function objective(x::DyadicInterval)
        push!(seen, x)
        return 2 - (3*x - 1)^2
    end
    m = maximum(objective, dom; derivative = nothing)
    for p in (12, 53, 256)
        i = refine!(m; precision = p)
        check_value(i, 2, p)
        @test !isempty(m.pending)
        @test count(==(dom), seen) == 1
        n = length(seen)
        @test refine!(m; precision = p) == i
        @test length(seen) == n
    end
    # A supplied derivative can identify the maximizing endpoint.
    g(x) = x * (1 - x)
    check_value(
        refine!(maximum(g, DyadicInterval(0, 1);
                derivative = x -> 1 - 2*x); max_iter = 2), 1//4, 53)
end

@testset "Maximum slopes and queue pruning" begin
    dom = DyadicInterval(0, 1)
    for derivative in (:auto, x -> 0)
        m = maximum(x -> x - x, dom; derivative)
        @test refine!(m; max_iter = 1) == DyadicInterval(0)
        @test isempty(m.pending)
    end

    # A better witness in the right half eliminates the queued left half.
    m = maximum(x -> 3x + 2*(x - x), dom; derivative = nothing)
    @test refine!(m; max_iter = 2) isa Unresolved
    @test length(m.pending) == 2
    @test refine!(m; max_iter = 1) isa Unresolved
    @test all(b -> b.upper > m.lower, m.pending)
    check_value(refine!(m; precision = 12), 3, 12)

    # Equal upper bounds must give both siblings a turn before grandchildren.
    loose(x) = width(x) >= DyadicReal(1, 2) ? DyadicInterval(-1, 1) : x - x
    m = maximum(loose, dom; derivative = nothing)
    @test refine!(m; max_iter = 4) isa Unresolved
    @test length(m.pending) == 4
    @test all(b -> width(b.domain) == DyadicReal(1, 2), m.pending)
end

@testset "One-step solver requests share work with captured cuts" begin
    dom = DyadicInterval(0, 1)
    for (solver, value) in ((maximum, 2//3), (minimum, -1//3), (bracketed_root, 1//3))
        c = DedekindCut(x -> 3x < 1, x -> 3x > 1, dom)
        s = solver(x -> x - c, dom)
        @test refine!(s; precision = 12, max_iter = 0) === Unresolved(nothing)
        @test c.mpa == dom
        for _ in 1:100
            refine!(s; precision = 12, max_iter = 1) isa DyadicInterval && break
        end
        check_value(refine!(s; precision = 12, max_iter = 0), value, 12)
        check_value(refine!(s; precision = 32, max_iter = 100), value, 32)
    end

    # A pending endpoint proof needs more cut probes at the same precision.
    c = DedekindCut(x -> 16x < 1, x -> 16x > 1, dom)
    r = bracketed_root(x -> x - c, dom)
    @test refine!(r; precision = 12, max_iter = 1) === Unresolved(nothing)
    p = r.precision
    @test refine!(r; precision = 12, max_iter = 1) === Unresolved(nothing)
    @test r.precision == p

    # The left endpoint sign really does need higher arithmetic precision.
    tiny = RationalCauchyCut(1, big(1) << 100)
    r = bracketed_root(x -> x - tiny, dom)
    @test refine!(r; precision = 12, max_iter = 1) === Unresolved(nothing)
    check_value(refine!(r; precision = 12, max_iter = 20), 1 // (big(1) << 100), 12)
end

@testset "Certified brackets and subdivision" begin
    dom = DyadicInterval(0, 2)
    @test_throws ArgumentError bracketed_root(identity, dual(dom))
    @test_throws DomainError refine!(bracketed_root(x -> x^2 + 1, dom))
    unknown = bracketed_root(x -> DyadicInterval(-1, 1), DyadicInterval(1))
    @test refine!(unknown; precision = 0, max_iter = 3) === Unresolved(nothing)
    for a in (0, 1, 2)
        r = bracketed_root(x -> x - a, dom)
        @test refine!(r; max_iter = 2) == DyadicInterval(a)
        @test refine!(r; precision = 1024, max_iter = 0) == DyadicInterval(a)
    end
    r = bracketed_root(x -> 2 - x^2, dom)
    @test refine!(r; max_iter = 0) === Unresolved(nothing)
    partial = refine!(r; max_iter = 5)
    @test partial isa Unresolved
    @test Rational(low(partial.enclosure))^2 <= 2 <= Rational(high(partial.enclosure))^2
    for p in (53, 256, 1024)
        i = refine!(r; precision = p)
        @test 0 < Rational(low(i))^2 <= 2 <= Rational(high(i))^2
        @test width(i) <= DyadicReal(1, p)
        @test refine!(r; precision = p, max_iter = 0) == i
    end
    check_value(refine!(r*r), 2, 53)
    # This extension never settles the sign at the exact root.
    uncertain(x) = x == DyadicInterval(1) ? DyadicInterval(-1, 1) : x - 1
    check_value(refine!(bracketed_root(uncertain, dom)), 1, 53)
end

@testset "Interval Newton and fallback" begin
    dom = DyadicInterval(1, 2)
    f(x) = x^2 - 2
    plain = bracketed_root(f, dom)
    fast = bracketed_root(f, dom; derivative = x -> 2*x)
    fallback = bracketed_root(f, dom; derivative = x -> DyadicInterval(0, 4))
    for root in (plain, fast, fallback)
        i = refine!(root; precision = 256)
        @test Rational(low(i))^2 <= 2 <= Rational(high(i))^2
        @test width(i) <= DyadicReal(1, 256)
    end
    @test fast.contractions > 0
    @test fast.subdivisions + fast.contractions < plain.subdivisions
    @test fallback.contractions == 0
    @test fallback.subdivisions == plain.subdivisions
    tiny = DyadicReal(1, 200)
    ill = bracketed_root(x -> tiny * (3*x - 1), DyadicInterval(0, 1);
        derivative = x -> 3*tiny)
    check_value(refine!(ill; precision = 256), 1//3, 256)
    special = bracketed_root(f, dom; contractor = x -> DyadicInterval(DyadicReal(5, 2), DyadicReal(3, 1)))
    i = refine!(special)
    @test special.contractions == 1
    @test Rational(low(i))^2 <= 2 <= Rational(high(i))^2
    @test_throws ArgumentError refine!(bracketed_root(f, dom; contractor = x -> DyadicInterval(0)))
end

@testset "Automatic interval Newton" begin
    dom = DyadicInterval(0, 1)
    D(x) = (x - 1)^2 + x^4
    g(x) = ForwardDiff.derivative(D, x)
    root = bracketed_root(g, dom; derivative = :auto)
    i = refine!(root; precision = 160, max_iter = 12)
    @test i isa DyadicInterval
    @test g(Rational(low(i))) <= 0 <= g(Rational(high(i)))
    @test root.contractions > 0
    @test overlaps(refine!(D(root)), refine!(minimum(D, dom)))

    # Without a dual method the solver can still certify by subdivision.
    residual(x::DyadicInterval) = x^2 - 2
    root = bracketed_root(residual, DyadicInterval(1, 2); derivative = :auto)
    i = refine!(root)
    @test Rational(low(i))^2 <= 2 <= Rational(high(i))^2
    @test root.contractions == 0 && root.subdivisions > 0

    # The first slope contains zero, but later boxes allow Newton steps.
    root = bracketed_root(x -> x^2 - 2, DyadicInterval(0, 2); derivative = :auto)
    @test refine!(root) isa DyadicInterval
    @test root.subdivisions > 0 && root.contractions > 0
end

@testset "Newton significand growth" begin
    tiny = DyadicInterval(DyadicReal(1, 160))
    for p in (53, 128, 256, 512, 1024), cubic in (false, true)

        largest = Ref(0)
        function residual(x)
            largest[] = max(largest[], Arblib.bits(x.lo), Arblib.bits(x.hi))
            largest[] <= 524288 || error("excessive Newton input precision")
            cubic || return x^2 - 2
            t = 3*x - 1
            return t^3 + tiny*t
        end
        derivative(x) = cubic ? 9*(3*x - 1)^2 + 3*tiny : 2*x
        domain = cubic ? DyadicInterval(0, 1) : DyadicInterval(1, 2)
        root = bracketed_root(residual, domain; derivative)
        i = refine!(root; precision = p)
        if cubic
            check_value(i, 1//3, p)
        else
            @test 0 < Rational(low(i))^2 <= 2 <= Rational(high(i))^2
            @test width(i) <= DyadicReal(1, p)
        end
        @test largest[] <= p + 200
        @test root.contractions > 0
        @test root.subdivisions == 0
    end

    # The integer part must not consume the absolute precision budget.
    shift = big(1) << 300
    box = DyadicInterval(shift + 1, shift + 2)
    root = bracketed_root(x -> (x - shift)^2 - 2, box; derivative = x -> 2*(x - shift))
    i = refine!(root; precision = 128, max_iter = 12)
    @test (Rational(low(i)) - shift)^2 <= 2 <= (Rational(high(i)) - shift)^2
    @test width(i) <= DyadicReal(1, 128)
    @test root.subdivisions == 0

    # Preserve exact zero hits before attempting to compute a Newton image.
    for value in (shift, shift + 1)
        r = bracketed_root(x -> x - value, DyadicInterval(shift, shift + 2);
            derivative = x -> error("derivative unnecessary at exact zero"))
        @test refine!(r; max_iter = 2) == DyadicInterval(value)
    end
end

@testset "Maximum tries the midpoint before differentiating" begin
    for auto in (true, false)
        calls, derivatives = Ref(0), Ref(0)
        f = x -> begin
            x isa DyadicInterval ? (calls[] += 1) : (derivatives[] += 1)
            1 - x^4
        end
        df = x -> (derivatives[] += 1; -4*x^3)
        peak = maximum(f, DyadicInterval(-1, 1); derivative = auto ? :auto : df)
        @test refine!(peak; max_iter = 1) == DyadicInterval(1)
        @test iszero(peak.witness)
        @test isempty(peak.pending)
        @test refine!(peak; precision = 1024, max_iter = 0) == DyadicInterval(1)
        @test calls[] == 2
        @test derivatives[] == 0
    end

    # A midpoint within tolerance settles this request only. The next one
    # needs the derivative to certify the endpoint in a single round.
    calls, derivatives = Ref(0), Ref(0)
    slope = x -> (derivatives[] += 1; 1)
    peak = maximum(x -> (calls[] += 1; x), DyadicInterval(0, DyadicReal(1, 8));
        derivative = slope)
    i = refine!(peak; precision = 9, max_iter = 1)
    check_value(i, 1//256, 9)
    @test derivatives[] == 0
    @test length(peak.pending) == 1
    @test refine!(peak; precision = 9) == i
    @test calls[] == 2
    @test refine!(peak; precision = 53, max_iter = 1) == DyadicInterval(DyadicReal(1, 8))
    @test derivatives[] == 1
    @test calls[] == 5
end

@testset "Square root of a nonnegative minimum" begin
    m = minimum(x -> (3x - 1)^2, DyadicInterval(0, 1))
    check_value(refine!(sqrt(m)), 0, 53)
end

@testset "Retry a missing point before subdivision" begin
    dom = DyadicInterval(0, 1)
    for solver in (minimum, maximum), (bits, steps) in ((100, 2), (1024, 100))

        scale = big(1) << bits
        tiny = RationalCauchyCut(1, scale)
        m = solver(x -> 1 / (0 * x + tiny), dom)
        @test refine!(m; max_iter = 1) === Unresolved(nothing)
        @test refine!(m; max_iter = steps - 1) == DyadicInterval(scale)
    end

    # A nested cut can spend the entire retry. Resume at the same precision.
    tiny = RationalCauchyCut(1, big(1) << 100)
    c = DedekindCut(x -> 3x < 1, x -> 3x > 1, dom)
    m = maximum(x -> 1 / (0 * x + tiny) - c, dom)
    @test refine!(m; max_iter = 2) isa Unresolved
    p = m.retry_precision
    for _ in 1:4
        refine!(m; max_iter = 1)
    end
    @test m.retry_precision == p
    check_value(refine!(m), (big(1) << 100) - 1 // 3, 53)
end
