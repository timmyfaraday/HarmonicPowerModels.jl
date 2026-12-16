# Examples

The folder `examples` of the repository holds one subfolder per paper, with its
case-study scripts. Every script runs on v0.4.0. Each says in its header what
it changes in its input data, and how its results differ from the paper's,
which the scripts at tag
[v0.3.0](https://github.com/timmyfaraday/HarmonicPowerModels.jl/tree/v0.3.0/examples)
reproduce.

| Folder | Paper | Problems |
|:-------|:------|:---------|
| `hopf` | harmonic optimal power flow | [`solve_hpf`](@ref), [`solve_hopf`](@ref), voltage dependent magnetising current |
| `dhhc` | deterministic hosting capacity | [`solve_hhc`](@ref), industrial network and the RTE 1888-bus system |
| `dhhc_cables` | hosting capacity against IEEE 519 and IEC limits, overhead lines and cables | [`solve_hhc`](@ref), [`transfer_impedances`](@ref) |
| `shhc` | stochastic hosting capacity | [`solve_shhc`](@ref), [`solve_shhc_reduced`](@ref), [`solve_shhc_calibrated`](@ref) |
| `rhhc` | robust hosting capacity | [`solve_rhhc`](@ref), the LineCableModels extension |
| `rhhc-variants` | robust hosting capacity on physical cable and line data | [`solve_rhhc`](@ref), the LineCableModels extension |

The examples share `examples/common.jl`. The scripts that run long, e.g., the
RTE system or the Monte Carlo studies, read their size from environment
variables named in their headers.
