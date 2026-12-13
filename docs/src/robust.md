# Robust hosting capacity

Near a resonance the harmonic voltages are sensitive to the line and cable
data, which are known within tolerances. The robust hosting capacity holds the
chance constraints of the reduced program, see [The reduced program](@ref), at
every point of a box of such data.

The box is a [`ParameterBox`](@ref): per uncertain input its nominal value and
bounds, on a linear or a logarithmic scale. [`UncertainLines`](@ref) maps a
point of the box to the line model of every uncertain branch, see
[Line models](@ref):

```julia
box   = ParameterBox(:kR => (1.0, 0.9, 1.2), :kC => (1.0, 0.95, 1.05))
lines = UncertainLines(box, p -> Dict(e => ScaledLine(LumpedLine(); r = p.kR, b = p.kC) for e in cables))
res   = solve_rhhc(data, Clarabel.Optimizer, fp, angles, lines; posterior = 1024)
```

[`solve_rhhc`](@ref) is a cutting-set method. The master is the reduced program
with the limits of a finite set of points per limit, starting from the nominal
point. The oracle, [`pessimize!`](@ref), searches a dictionary of points of the
box, see [`build_dictionary`](@ref), and ascends from the worst of them, for
the point that violates each limit most at the master's solution. It adds that
point to the limit's set and solves again, until no point violates a limit by
more than the tolerance. The master's value is an upper bound, its solution
scaled back to feasibility a lower bound.

The oracle evaluates the points, it does not prove robustness beyond them, so
[`posterior_check`](@ref) tests a solution on random points the method did not
use. The result of `solve_rhhc` holds that check under `"posterior"` where
`posterior > 0`.

The [`RobustHostingCapacityProblem`](@ref) type names the problem. The method
solves no model of that type: the master is the reduced program, and the
points enter it as rows.
