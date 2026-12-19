# Hosting capacity

The harmonic hosting capacity is the largest harmonic current the sources may
inject such that every limit holds, see [Limits](@ref). [`solve_hhc`](@ref)
solves a [`HostingCapacityProblem`](@ref) over the harmonics of the data, see
[`harmonics_only`](@ref), around a fundamental point:

```julia
data = harmonic_data(case; harmonics = [1, 5, 7, 11, 13])
fp   = fundamental_point(data, Ipopt.Optimizer)
res  = solve_hhc(data, Clarabel.Optimizer, fp; principle = Maximin(), angle_reference = LocalAngle())
```

The decision of a source is its current magnitude per order. Its angle is
fixed, by its reference angle in the frame the angle reference gives:

- [`LocalAngle`](@ref), the default, takes the angle relative to the
  fundamental voltage of the source's node, as a converter model gives it;
- [`GlobalAngle`](@ref) takes it in the frame of the network.

## Fairness principles

Several sources share the network, so the capacity is a choice of how to share
it, an [`AbstractFairnessPrinciple`](@ref):

| Principle | Maximises |
|:----------|:----------|
| [`MaximumEfficiency`](@ref) | the total current, whoever draws it |
| [`AbsoluteEquality`](@ref) | the current every source draws, the same for all |
| [`Maximin`](@ref) | the least current of any source |
| [`KalaiSmorodinsky`](@ref) | the least share of its own maximum, each maximum solved first |

Every root mean square limit subtracts the fundamental, which is data, so the
program is convex and takes second order cones: Clarabel, Mosek or Gurobi
solve it, as does Ipopt.

## Responses and transfer impedances

The harmonic voltages and currents are linear in the source currents for a
fixed fundamental. [`limit_responses`](@ref) gives the response of every
limited quantity to every source, by one sparse factorisation of the network
equations and without a solver, see [`ResponseSystem`](@ref).
[`transfer_impedances`](@ref) gives the impedance matrix between the nodes and
the sources per order, e.g., for a frequency scan or a driving-point impedance.
