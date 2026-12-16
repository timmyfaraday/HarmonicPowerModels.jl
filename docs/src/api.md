# API

## Data

```@autodocs
Modules = [HarmonicPowerModels]
Pages   = ["io/case.jl", "io/harmonic_data.jl", "io/line_model.jl", "io/matpower.jl", "io/common.jl",
           "core/harmonic.jl", "core/limit.jl", "core/dimension.jl", "core/network.jl", "core/window.jl"]
Private = false
```

## Components

```@autodocs
Modules = [HarmonicPowerModels]
Pages   = ["comp/node/node.jl", "comp/edge/edge.jl", "comp/edge/branch/branch.jl",
           "comp/edge/transformer/transformer.jl", "comp/edge/transformer/excitation.jl",
           "comp/unit/unit.jl", "comp/unit/generator/generator.jl", "comp/unit/load/load.jl",
           "comp/unit/load/fixed_load.jl", "comp/unit/shunt/shunt.jl",
           "comp/unit/harmonic_source/harmonic_source.jl", "comp/unit/ideal_source/ideal_source.jl",
           "comp/unit/active_filter/active_filter.jl"]
Private = false
```

## Problems

```@autodocs
Modules = [HarmonicPowerModels]
Pages   = ["core/types.jl", "core/model.jl", "core/rebuild.jl", "core/fundamental.jl", "core/objective.jl",
           "core/solution.jl", "core/island.jl", "prob/lf.jl", "prob/opf.jl", "prob/hpf.jl", "prob/hopf.jl",
           "prob/hhc.jl", "prob/response.jl"]
Private = false
```

## Stochastic

```@autodocs
Modules = [HarmonicPowerModels]
Pages   = ["pce/basis.jl", "pce/moments.jl", "pce/chance.jl", "pce/uncertainty.jl", "prob/shhc.jl",
           "prob/reduction.jl"]
Private = false
```

## Robust

```@autodocs
Modules = [HarmonicPowerModels]
Pages   = ["robust/box.jl", "robust/evaluator.jl", "robust/dictionary.jl", "robust/cutting_set.jl"]
Private = false
```

## Internals

```@autodocs
Modules = [HarmonicPowerModels]
Public  = false
```
