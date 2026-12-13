################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the bounds of a chance constraint as types, from v0.3.0             #
#          cantelli_lambda, gaussian_lambda and risk_factor (D6)               #
################################################################################

export AbstractChanceBound, CantelliBound, GaussianBound, risk_factor

"""
    AbstractChanceBound

How a chance constraint `P(X > x^{max}) ≤ ε` on a quantity `X` of mean `μ` and
standard deviation `σ` becomes the deterministic `μ + λ σ ≤ x^{max}`: the
factor `λ` of [`risk_factor`](@ref) (D6).
"""
abstract type AbstractChanceBound end

"""
    CantelliBound(ε)

The one-sided Chebyshev, or Cantelli, bound `λ = √((1 − ε)/ε)`, which holds for
any distribution of `X`.
"""
struct CantelliBound <: AbstractChanceBound
    ε::Float64

    CantelliBound(ε::Real) = 0 < ε < 1 ? new(ε) :
        throw(ArgumentError("a risk level lies strictly between 0 and 1, got $ε"))
end

"""
    GaussianBound(ε)

The quantile of the standard normal distribution, `λ = Φ⁻¹(1 − ε)`, exact where
`X` is normal and much less conservative than [`CantelliBound`](@ref), e.g.,
1.645 against 4.359 at `ε = 0.05`.
"""
struct GaussianBound <: AbstractChanceBound
    ε::Float64

    GaussianBound(ε::Real) = 0 < ε < 1 ? new(ε) :
        throw(ArgumentError("a risk level lies strictly between 0 and 1, got $ε"))
end

"""
    risk_factor(bound)

The factor `λ` of a chance bound, see [`AbstractChanceBound`](@ref).
"""
function risk_factor end

risk_factor(b::CantelliBound) = sqrt((1 - b.ε) / b.ε)
risk_factor(b::GaussianBound) = Distributions.quantile(Distributions.Normal(), 1 - b.ε)
