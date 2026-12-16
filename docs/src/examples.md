# Examples

The folder `examples` of the repository holds one subfolder per paper. Each
subfolder holds the paper, its input data in `data/`, its own environment
(`Project.toml`) and one self-contained script per subsection of the paper's
numerical illustration. The scripts share only `examples/common.jl`.

Every script runs on v0.4.0. Each says in its header what it changes in its
input data, and how its results differ from the paper's, which the scripts at
tag
[v0.3.0](https://github.com/timmyfaraday/HarmonicPowerModels.jl/tree/v0.3.0/examples)
reproduce. Results are written to `output/` in the subfolder.

To run a script, instantiate the environment of its subfolder, e.g.,

```
julia --project=examples/shhc -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/shhc examples/shhc/equivalence_of_the_methods.jl
```

## Harmonic optimal power flow (`hopf`)

| Subsection | Script | Problems |
|:-----------|:-------|:---------|
| IV-A | `harmonic_power_flow_example.jl` | [`solve_hpf`](@ref) on a two-bus system |
| IV-B | `real_world_hopf_use_case.jl` | [`solve_hopf`](@ref) on an industrial network with an active filter, fixed or voltage dependent magnetising current |

## Deterministic hosting capacity (`dhhc`)

| Subsection | Script | Problems |
|:-----------|:-------|:---------|
| III-A | `industrial_power_system.jl` | [`solve_hhc`](@ref) under every fairness principle |
| III-B | `large_scale_transmission_system.jl` | [`solve_hhc`](@ref) on the RTE 1888-bus system |

## Hosting capacity with underground cables (`dhhc_cables`)

| Subsection | Script | Problems |
|:-----------|:-------|:---------|
| III-B | `case_a_overhead_line_network.jl` | [`solve_hhc`](@ref), [`transfer_impedances`](@ref) on the IEEE 30-bus system with overhead lines |
| III-C | `case_b_underground_cable_network.jl` | the same with underground cables |

## Stochastic hosting capacity (`shhc`)

| Subsection | Script | Problems |
|:-----------|:-------|:---------|
| IV-A | `equivalence_of_the_methods.jl` | [`solve_shhc`](@ref) against [`solve_shhc_reduced`](@ref) and [`solve_shhc_calibrated`](@ref) |
| IV-B | `levers_for_harmonic_recombination.jl` | the population of converters and cables at medium voltage |
| IV-C | `computational_tractability.jl` | solve times over the number of units, harmonics and networks |

## Robust hosting capacity (`rhhc`)

| Subsection | Script | Problems |
|:-----------|:-------|:---------|
| Zero-sequence harmonics and transformer earthing | `zero_sequence_and_earthing.jl` | [`solve_rhhc`](@ref) without recombination, five earthing variants, [`register_lines`](@ref) |
| Harmonics with uncertain current angles | `risk_factor.jl` | the Cantelli and Gaussian bounds against the exact quantile |
| | `network_models.jl` | [`solve_rhhc`](@ref) for the network models (i) to (iv), with the computational tractability |
| | `frequency_scaling.jl` | the physical lines against the scaling of their 50 Hz parameters |

The scripts that run long, e.g., the RTE system or the Monte Carlo studies,
read their size from environment variables named in their headers.
