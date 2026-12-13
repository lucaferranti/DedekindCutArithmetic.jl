function parse_quantifier_body(ex, head)
    dom, body = if @capture(ex, x_∈dom_:f_<g_)
        dom, :($x -> $f - $g)
    elseif @capture(ex, x_∈dom_:f_>g_)
        dom, :($x -> $g - $f)
    else
        throw(ArgumentError("Invalid body for quantifier"))
    end
    a, b = parse_domain(dom)
    (isnothing(a) || isnothing(b)) &&
        throw(ArgumentError("quantified search requires a finite domain"))
    :($head($DyadicInterval($a, $b), $body))
end

"""
Check whether ``∃ x ∈ dom : prop(x)``
"""
macro exists(ex)
    esc(parse_quantifier_body(ex, exists))
end
const var"@∃" = var"@exists"

"""
Check whether ``∀ x ∈ dom : prop(x)``
"""
macro forall(ex)
    esc(parse_quantifier_body(ex, forall))
end
const var"@∀" = var"@forall"

"""
Transformations on the expression before being processed by [`@cut`](@ref)
"""
function preprocess_expression(ex)
    MacroTools.postwalk(ex) do s
        @capture(s, a_∧b_) && return :($a && $b)
        @capture(s, a_∨b_) && return :($a || $b)
        @capture(s, ∃(prop_)) && return parse_quantifier_body(prop, exists)
        @capture(s, ∀(prop_)) && return parse_quantifier_body(prop, forall)
        s
    end
end

function parse_domain(dom)
    if dom == :ℝ
        nothing, nothing
    elseif @capture(dom, [a_, b_])
        a == :(-∞) ? nothing : a, b == :∞ ? nothing : b
    else
        throw(ArgumentError("Invalid domain $dom"))
    end
end

"""
Macro to construct a [`DedekindCut`](@ref).

A cut is defined using the following syntax

```julia
@cut x ∈ [a, b], low, high
```

This defines a real number ``x`` in the interval ``[a, b]``
which is approximated by the inequality ``φ(x)`` from below and ``ψ(x)`` from above.

``φ`` and ``ψ`` can be any julia expression, also referring to variables in the scope where the macro is called.

The supplied bounds must enclose the real and can be Julia expressions independent
of ``x``. Use `ℝ` to discover both bounds, or supply one bound as in `[a, ∞]`
or `[-∞, b]`. Bracket discovery resumes on the next call to [`refine!`](@ref).
"""
macro cut(ex)
    ex2 = preprocess_expression(ex)
    if @capture(ex2, (x_ ∈ dom_, low_, high_))
        a, b = parse_domain(dom)
        if isnothing(a) || isnothing(b)
            return esc(:($_unbounded_cut($x -> $low, $x -> $high, $a, $b)))
        end
        esc(:($DedekindCut($x -> $low, $x -> $high, $DyadicInterval($a, $b))))
    else
        throw(ArgumentError("Invalid cut expression $ex"))
    end
end

function parse_decimal(s::AbstractString)
    num_exp = split(s, ('e', 'E'))
    1 <= length(num_exp) <= 2 || throw(Meta.ParseError("invalid literal $s"))
    n = first(num_exp)
    int_dec = split(n, '.')
    1 <= length(int_dec) <= 2 || throw(Meta.ParseError("invalid literal $s"))
    num, logden = if length(int_dec) == 2
        int, dec = int_dec
        parse(BigInt, int * dec), -length(dec)
    else
        parse(BigInt, first(int_dec)), 0
    end
    if length(num_exp) == 2
        logden += parse(BigInt, last(num_exp))
    end
    if logden < 0
        num // big(10)^(-logden)
    else
        num * big(10)^logden
    end
end

"""
Parse a decimal literal into an exact real

```julia
julia> a = exact"0.1"
[0.099999999999999978, 0.10000000000000009]

julia> refine!(a; precision = 80)
[0.099999999999999992, 0.10000000000000001]
```

This is needed because literals are already parsed before constructing the AST, hence
when writing :(x - 0.1) one would get the floating point approximation of 1//10 instead of the
exact rational.
"""
macro exact_str(s::AbstractString)
    RationalCauchyCut(parse_decimal(s))
end
