# HarmonicPowerModels.jl

HarmonicPowerModels.jl (HPM) models steady-state power systems with power
harmonics in Julia and JuMP. It solves four kinds of problem over one network
that is posed over its harmonic orders:

- the harmonic power flow and the harmonic optimal power flow, see
  [Power flow and optimal power flow](@ref);
- the deterministic harmonic hosting capacity, see
  [Hosting capacity](@ref);
- the stochastic harmonic hosting capacity, under uncertain harmonic current
  angles, see [Stochastic hosting capacity](@ref);
- the robust harmonic hosting capacity, under uncertain line and cable data as
  well, see [Robust hosting capacity](@ref).

Version 0.4.0 is a rebuild of the package on the design of
NetworkModelBuilder.jl: one model per component per problem and formulation,
the harmonics as a dimension of the network data, typed choices instead of
option dictionaries, and a docstring on every function. The results of the
papers are reproduced by the examples at tag
[v0.3.0](https://github.com/timmyfaraday/HarmonicPowerModels.jl/tree/v0.3.0),
see [Examples](@ref).

## Installation

```julia
using Pkg
Pkg.add("HarmonicPowerModels")
```

HPM has no solver as a dependency. The examples and the tests use Ipopt for the
nonlinear programs and Clarabel for the cone programs:

```julia
Pkg.add(["Ipopt", "Clarabel"])
```

## Quick start

Read a Matpower case with harmonic data, pose it over the orders 1, 5, 7, 11
and 13, solve the fundamental, and compute the hosting capacity of its harmonic
sources under the absolute equality principle:

```julia
using HarmonicPowerModels, Ipopt

file = joinpath(pkgdir(HarmonicPowerModels), "test", "data", "hpm", "industrial_network_hhc.m")
data = harmonic_data(read_case(file); harmonics = [1, 5, 7, 11, 13])

ipopt = HarmonicPowerModels.JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
fp    = fundamental_point(data, ipopt)
res   = solve_hhc(data, ipopt, fp; principle = AbsoluteEquality())
res["termination_status"]
```

Every function that solves returns a `Dict` with the `"termination_status"`,
the `"objective"` and, under `"solution"`, the values per network index `"nw"`,
each with its harmonic order `"h"`.

## Citing

If you use HPM in your work, please cite the paper of the problem you solve,
listed in the `examples` folder of the repository.
