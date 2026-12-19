# Stochastic hosting capacity

The angles of the harmonic currents of converters are not known. The
stochastic hosting capacity takes them as random, an
[`AngleUncertainty`](@ref): per order a support of the angle and the shape of a
Beta distribution, shared by every source or given per source, and optionally
germs shared by the sources of one converter type, [`TypeGerm`](@ref). Every
limit then holds by a chance bound at risk `ε`, an
[`AbstractChanceBound`](@ref): [`CantelliBound`](@ref), which holds for any
distribution, or [`GaussianBound`](@ref).

```julia
angles = AngleUncertainty(; support = Dict(5 => (-0.4, 0.4), 7 => (-0.6, 0.6)), shape = (2.0, 2.0))
```

## The full model

[`solve_shhc`](@ref) solves the [`StochasticHostingCapacityProblem`](@ref) as
the hosting capacity model over a polynomial chaos expansion of the angles: the
data gain a dimension `:pce`, see [`add_pce_dimension`](@ref), and every
quantity is a vector of coefficients. It takes every fairness principle. The
program is nonconvex, so it needs a local solver, e.g., Ipopt.

## The reduced program

Under [`AbsoluteEquality`](@ref) the same program is convex.
[`solve_shhc_reduced`](@ref) poses it over the responses of the limits, see
[Responses and transfer impedances](@ref), as a second order cone program in
the squared magnitudes. It takes the moments of the squared quantities from an
[`AbstractMomentModel`](@ref):

| Moments | |
|:--------|:-|
| [`ExpansionMoments`](@ref) | those of the expansion, the full model's, the default |
| [`ExactMoments`](@ref) | the exact moments of the squared quantities |
| [`WorstCaseMoments`](@ref) | no recombination, the contributions aligned |

[`solve_shhc_calibrated`](@ref) replaces the chance bound of every limit by an
empirical factor, calibrated on samples of the angles to the `(1 − ε)` quantile.
[`LimitFactors`](@ref) holds the limits of the other models by these factors.

A point mass, i.e., a support of zero width per source, gives the deterministic
capacity at those angles, which is how the examples compute it for many
samples of the angles.
