# LineCableModels

The package extension for
[LineCableModels.jl](https://github.com/Electa-Git/LineCableModels.jl) loads
with both packages:

```julia
using HarmonicPowerModels, LineCableModels
```

It gives a method of [`UncertainLines`](@ref) whose line models are computed by
LineCableModels. Every uncertain branch names a function `problem(p, f)` that
returns a LineCableModels `LineParametersProblem` at the point `p` of the box
and the frequency `f` [Hz], its length [m], as a number or a function of `p`,
and its impedance base [Ω]:

```julia
lines = UncertainLines(Dict(e => (problem = cable_problem, len = 1e3 * km[e], zbase = 33.0^2 / 100)
                            for e in cables),
                       CoaxialFormulation(transposition = true), box)
```

The extension computes each problem with the formulation, transforms its
impedance and admittance matrices into sequences, and serves the sequence of
the order asked as a [`PerLengthLine`](@ref), the exact π-section of the branch
at its length. Branches with the same problem function share one table of
results, keyed by point and frequency, so a design shared by many cables is
computed once per point and frequency. A branch may name the coordinates of
the box its problem reads, `coordinates`, so that points that differ elsewhere
share its results.

The examples in `examples/rhhc` use the extension on the IEEE 30-bus system and
on a small 33 kV network.
