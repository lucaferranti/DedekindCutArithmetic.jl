"""
  DedekindCutArithmetic

Julia library implementing exact real arithmetic using Dedekind cuts and abstract stone duality.
"""
module DedekindCutArithmetic

import Arblib
using Arblib: Arf, Arb
using MacroTools
using FunctionWrappers: FunctionWrapper
using ForwardDiff

export DyadicReal, DyadicInterval, DedekindCut, RationalCauchyCut, BinaryCompositeCut, @cut,
       refine!, Unresolved, trycompare, approximate, showinterval, dual, overlaps,
       width, midpoint, radius, thirds, low, high, isforward, isbackward,
       QuantifiedSearch, advance!, exists, forall, @∀, @∃, @forall, @exists,
       bracketed_root, replay, @exact_str

const _Real = Union{Integer, AbstractFloat, Rational}

const DEFAULT_PRECISION = 53

include("abstract_interface.jl")
include("dyadic.jl")
include("interval.jl")
include("cuts.jl")
include("balls.jl")
include("promotions.jl")
include("quantifiers.jl")
include("solvers.jl")
include("macros.jl")

end
