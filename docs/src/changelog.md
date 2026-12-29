```@meta
EditURL = "https://github.com/lucaferranti/DedekindCutArithmetic.jl/blob/main/CHANGELOG.md"
```

```@meta
EditURL = "https://github.com/lucaferranti/DedekindCutArithmetic.jl/blob/main/CHANGELOG.md"
```

# Release Notes

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [v0.2.0]

### Breaking

- `refine!(x; precision=p)` returns a forward interval of width at most `2^-p` on success and rejects reversed intervals. If the target cannot be reached within the shared `max_iter` budget, check for `Unresolved` and read its `enclosure` field, which may be `nothing`.
- `RationalCauchyCut(0.1)` now preserves the exact binary value of the float. Use `exact"0.1"` or `RationalCauchyCut(1//10)` for the decimal value.
- Quantifiers require a finite, forward search interval. Cuts over `ℝ` or a half-line now discover certified bounds, and their `mpa` field is `nothing` until both bounds are known.
- Disallow `DyadicInterval` method on other exact reals ([#6](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/6))
  - **To upgrade**: replace `DyadicInterval(x)` with `refine!(x)`
- `exact` macro now returns `RationalCaucyCut` instead of `Rational` ([#6](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/6))
  - **To upgrade**: No change should be needed, all operations should work with the new behavior too. The rational can be obtained using the internal function `parse_decimal`.

### Fixed

- Rational refinement rounds both endpoints outward and returns a singleton when the requested dyadic grid represents the value exactly.
- Composite arithmetic increases working precision according to the measured width. Division refines an uncertain divisor and raises `DomainError` for a certified zero.
- Quantifiers use certified interval bounds to discard boxes and refine captured constants to the working precision. The standalone quantifier macros now resolve local variables in the caller’s scope.
- Cut refinement gives both probes turns, so an undecided boundary query can yield while the opposite probe narrows the bracket.
- Fixed bug in `exact` string macro to prevent denominator from overflowing ([#6](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/6))

### Added

- `trycompare` returns `missing` when a comparison remains undecided within its budget.
- `QuantifiedSearch` and `advance!` let callers pause and resume a search while preserving previously excluded boxes.
- Division between cuts and composite exact reals ([#6](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/6))

## [v0.1.1](https://github.com/lucaferranti/DedekindCutArithmetic.jl/releases/tag/v0.1.1) -- 2025-04-13

### Added

- Support `Base.one` and `Base.zero` for cuts ([#5](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/5))
- Support `^` operation with non-negative integer exponent ([#4](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/4))
- Support `inv` and division ([#9](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/9))
- Add `@exact_str` string macro to correctly parse float literals ([#12](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/12))
- Add non-unicode `@forall` and `@exists` aliases ([#12](https://github.com/lucaferranti/DedekindCutArithmetic.jl/issues/12))

## [v0.1.0](https://github.com/lucaferranti/DedekindCutArithmetic.jl/releases/tag/v0.1.0) -- 2024-10-25

Initial release

### Added

- Define basic data structures (`DyadicReal, DyadicInterval, RationalCauchyCut, DedekindCut, UnaryCompositeCut, BinaryCompositeCut`)
- defined addition, subraction and multiplication
- support quantifiers over simple inequality statements
