<a href="https://github.com/timmyfaraday/HarmonicPowerModels.jl/actions?query=workflow%3ACI"><img src="https://github.com/timmyfaraday/HarmonicPowerModels.jl/workflows/CI/badge.svg"></img></a>
<a href="https://timmyfaraday.github.io/HarmonicPowerModels.jl/"><img src="https://github.com/timmyfaraday/HarmonicPowerModels.jl/workflows/Documentation/badge.svg"></img></a>

# HarmonicPowerModels.jl

HarmonicPowerModels.jl models steady-state power systems with power harmonics,
in Julia and JuMP, on one network posed over its harmonic orders.

## Core Problem Specification
- Harmonic Power Flow (`solve_hpf`) and Harmonic Optimal Power Flow (`solve_hopf`),
  current-voltage formulation (`HarmonicIVRFormulation`)
- Harmonic Hosting Capacity (`solve_hhc`), under four fairness principles
- Stochastic Harmonic Hosting Capacity, uncertain harmonic angles, full model
  (`solve_shhc`) and reduced cone program (`solve_shhc_reduced`, `solve_shhc_calibrated`)
- Robust Harmonic Hosting Capacity (`solve_rhhc`), uncertain line and cable data,
  with an extension for LineCableModels.jl

## Installation

The package requires `Julia 1.13.4` or newer. The latest stable release of `HarmonicPowerModels` can be installed using the Julia package manager with

```julia
] add HarmonicPowerModels
```

Test that the package works by running

```julia
] test HarmonicPowerModels
```

## Examples

The numerical illustrations and case studies of the papers written as part of the package development can be found in the `examples`-folder. They run on the current version. The scripts at tag `v0.3.0` reproduce the results of the papers.

## Acknowledgements
The primary developer is Tom Van Acker, BASF Antwerp, ([@timmyfaraday](https://github.com/timmyfaraday)), with support from the following contributors: 
  - Hakan Ergun, KU Leuven, ([@hakanergun](https://github.com/hakanergun)),
  - Amauri Martins, ([@amaurigmartins](https://github.com/amaurigmartins)), and
  - Frederik Geth, GridQube, ([@frederikgeth](https://github.com/frederikgeth)).

## License
This code is provided under a BSD 3-Clause License.