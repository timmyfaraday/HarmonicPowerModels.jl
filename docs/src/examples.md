# Examples

The folder `examples` of the repository holds one subfolder per paper. Each
subfolder holds the paper, its input data in `data/`, its own environment
(`Project.toml`) and one self-contained script per subsection of the paper's
numerical illustration. The scripts share only `examples/common.jl`.

Every script runs on v0.4.0. Each says in its header what it changes in its
input data, and how its results differ from the paper's, which the scripts at
tag
[v0.3.0](https://github.com/timmyfaraday/HarmonicPowerModels.jl/tree/v0.3.0/examples)
reproduce.

Every script prints the tables and draws the figures of its subsection, and
writes them to `output/` in the subfolder, which the repository holds: a table
as `tab_*.csv`, a figure as `fig_*.pdf` with the data it is drawn from in
`fig_*.csv`. A name ends in the number of the table or figure in the paper, or in
its label for the papers that are not published yet, `shhc` and `rhhc`. Diagrams,
and tables that only describe a study, are left out.

To run a script, instantiate the environment of its subfolder, e.g.,

```
julia --project=examples/shhc -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/shhc examples/shhc/equivalence_of_the_methods.jl
```

## Harmonic optimal power flow (`hopf`)

| Subsection | Script | Problems | Tables and figures |
|:-----------|:-------|:---------|:-------------------|
| IV-A | `harmonic_power_flow_example.jl` | [`solve_hpf`](@ref) on a two-bus system | Table II |
| IV-B | `real_world_hopf_use_case.jl` | [`solve_hopf`](@ref) on an industrial network with an active filter, fixed or voltage dependent magnetizing current | Tables I and III to VIII, Figs. 2 and 9 |

## Deterministic hosting capacity (`dhhc`)

| Subsection | Script | Problems | Tables and figures |
|:-----------|:-------|:---------|:-------------------|
| III-A | `industrial_power_system.jl` | [`solve_hhc`](@ref) under every fairness principle | Tables III and IV, Fig. 3 |
| III-B | `large_scale_transmission_system.jl` | [`solve_hhc`](@ref) on the RTE 1888-bus system | Table V, Figs. 4 to 8 |

## Hosting capacity with underground cables (`dhhc_cables`)

| Subsection | Script | Problems | Tables and figures |
|:-----------|:-------|:---------|:-------------------|
| III-B | `case_a_overhead_line_network.jl` | [`solve_hhc`](@ref), [`transfer_impedances`](@ref) on the IEEE 30-bus system with overhead lines | Figs. 2 and 3 |
| III-C | `case_b_underground_cable_network.jl` | the same with underground cables | Figs. 1, 4 and 5 |

## Stochastic hosting capacity (`shhc`)

| Subsection | Script | Problems | Tables and figures |
|:-----------|:-------|:---------|:-------------------|
| IV-A | `equivalence_of_the_methods.jl` | [`solve_shhc`](@ref) against [`solve_shhc_reduced`](@ref) and [`solve_shhc_calibrated`](@ref) | Table IV |
| IV-B | `levers_for_harmonic_recombination.jl` | the population of converters and cables at medium voltage | Fig. 4 |
| IV-C | `computational_tractability.jl` | solve times over the number of units, harmonics and networks | the solve times in the text |

Figs. 2 and 3 and Tables II and III of the paper are left out: they come from a
Monte Carlo study of converter models and the fit of its current angles, which is
not part of the package. The fitted angles are in `data/converter_angles.toml`.

## Robust hosting capacity (`rhhc`)

| Subsection | Script | Problems | Tables and figures |
|:-----------|:-------|:---------|:-------------------|
| Zero-sequence harmonics and transformer earthing | `zero_sequence_and_earthing.jl` | [`solve_rhhc`](@ref) without recombination, five earthing variants, [`register_lines`](@ref) | Fig. 1 |
| Harmonics with uncertain current angles | `risk_factor.jl` | the Cantelli and Gaussian bounds against the exact quantile | Fig. 2 |
| | `network_models.jl` | [`solve_rhhc`](@ref) for the network models (i) to (iv), with the computational tractability | Table II, Fig. 3 |
| | `frequency_scaling.jl` | the physical lines against the scaling of their 50 Hz parameters | Fig. 4 |

The scripts that run long, e.g., the RTE system or the Monte Carlo studies,
read their size from environment variables named in their headers.
