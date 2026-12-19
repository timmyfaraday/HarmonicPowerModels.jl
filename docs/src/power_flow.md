# Power flow and optimal power flow

Both problems solve the fundamental and every harmonic of the data at once, in
the current-voltage formulation [`HarmonicIVRFormulation`](@ref), so a voltage
dependent magnetising current, see [Transformer magnetising current](@ref),
couples the orders.

## Harmonic power flow

[`solve_hpf`](@ref) solves a [`HarmonicPowerFlowProblem`](@ref): the
generators hold their set points at the fundamental, and every harmonic source
injects its spectrum, the magnitude in proportion to its fundamental current
and the angle by its reference angle.

```julia
data   = harmonic_data(read_case("two_bus_example_hpf.m"); harmonics = [1, 3, 5])
result = solve_hpf(data, Ipopt.Optimizer)
```

## Harmonic optimal power flow

[`solve_hopf`](@ref) solves a [`HarmonicOptimalPowerFlowProblem`](@ref): the
generators are dispatched within their bounds, and every limit of the data
holds, see [Limits](@ref). It minimises an [`AbstractHarmonicObjective`](@ref):
the generation cost, [`GenerationCost`](@ref), the default, or the voltage
distortion at some nodes, [`VoltageDistortion`](@ref). An
[`ActiveFilter`](@ref) injects whatever harmonic current the objective asks of
it, within its rating.

```julia
result = solve_hopf(data, Ipopt.Optimizer; objective = VoltageDistortion([3, 4]))
```

## The fundamental point

The hosting capacity problems take the fundamental as data: it is solved first,
and its voltages and currents enter as a [`FundamentalPoint`](@ref). The
fundamental fixes the angle of every harmonic source under a local angle
reference, see [`LocalAngle`](@ref), and leaves the room every root mean square
limit has for the harmonics.

```julia
fp = fundamental_point(data, Ipopt.Optimizer)                                  # a power flow
fp = fundamental_point(data, Ipopt.Optimizer; problem = HarmonicOptimalPowerFlowProblem)
```

A study that needs the operating point to keep room for the harmonics, e.g., a
lower voltage band than its limits, solves the fundamental on an edited copy of
its case.
