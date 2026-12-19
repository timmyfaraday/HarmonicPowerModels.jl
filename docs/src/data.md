# Data

A study goes through two layers of data.

1. The **case**, read by [`read_case`](@ref) from a Matpower file: a `Dict`
   holding `"name"`, `"baseMVA"` and every table as a vector of rows, each row a
   `Dict` from column name to value. It is the one loosely shaped layer, on
   purpose: a script edits its input here, e.g., merges bus couplers or writes
   zero-sequence stand-ins, and every such edit stays visible in the script.
2. The **network data**, made by [`harmonic_data`](@ref): typed components
   posed over the harmonic orders. Nothing downstream reads the case again.

```julia
case = read_case("my_case.m")
case["bus"][3]["Pd"] *= 2                                  # an edit to the input
data = harmonic_data(case; harmonics = [1, 3, 5, 7, 11, 13])
```

## The case file

The tables `bus`, `gen`, `branch` and `gencost` are those of Matpower, with
their Matpower column names, e.g., `bus_i`, `Pd`, `Vmin` and `rateA`. Every
other table names its columns in a comment `%column_names%` on the line before
it, as PowerModels reads them.

| Table | One row per | Columns |
|:------|:------------|:--------|
| `bus_harmonics` | bus, in the order of `bus` | `standard` (the distortion limits, see [`ihd_limits`](@ref)), `ref_angle` [deg], `nh_<h>` (the spectrum, current at order `h` per unit of the fundamental), optionally `c_rating` [pu], `shunt_earthed` (1 where the bus shunt is earthed), `star_point` (1 for the common node of a three-winding unit modelled as two-winding transformers) and `source` (0 for a load that draws no harmonic current) |
| `gen_sc` | generator | `rsc`, `xsc` (subtransient impedance [pu]), optionally `rsc0`, `xsc0` (zero sequence) and `c_rating` |
| `gen_imp` | generator | `inf` (1 for an ideal source), `gsc`, `bsc` (subtransient admittance [pu]) |
| `xfmr` | transformer | `f_bus`, `t_bus`, `r1`, `r2`, `xsc`, `gsh`, optionally `bsh`, `vg` (vector group, e.g., `'YNd11'`), `gnd1`, `gnd2`, `re1`, `xe1`, `re2`, `xe2` (earthing), `rateA` [MVA], `status` |
| `shunt_filter` | passive filter | `bus`, `r`, `xl`, `xc` [pu at the fundamental], optionally `status`, `earthed` |
| `filter` | active filter | kind `'a'`, `bus`, optionally `c_rating` |

A bus of type 4 is a *clean bus*: a reference bus at the fundamental, and an
ideal source at zero voltage at the harmonics, which takes any harmonic current
that reaches it. A branch with a ratio, an angle or a vector group is a
transformer, as is every row of `xfmr`.

## From a case to a network

[`harmonic_data`](@ref) builds one network over the dimension `:harmonic`, see
[`harmonic_dimension`](@ref). What a component is at an order is data: a field
that depends on the order is a [`NetworkVector`](@ref), and a component that
exists at some orders only has a status per order. Its docstring has the full
table. In short:

- a **load** is in service at the fundamental, and a [`HarmonicSource`](@ref)
  takes its place at the harmonics;
- a **generator** is in service at the fundamental, and its subtransient
  impedance is a [`Shunt`](@ref) at the harmonics;
- a **branch** is the π-section of its line model at every order, see
  [Line models](@ref);
- a **transformer** has its leakage resistance scaled by `√h` and its reactance
  by `h`, its vector group shifts the positive and negative sequence, and a
  zero-sequence equivalent takes its place at the triplen harmonics;
- a **bus shunt** is a capacitor, `b h`, or a reactor, `b / h`, and a passive
  filter has the admittance `1 / (r + j(h xl − xc / h))`.

Missing zero-sequence data at a triplen harmonic are an error. A study that has
none writes stand-ins into its case, and says so.

## Limits

The ratings and standards of the case become limits, kept in the data, see
[`limits`](@ref):

| Limit | From |
|:------|:-----|
| [`VoltageRMSLimit`](@ref) | `Vmin` and `Vmax` of a bus |
| [`VoltageTHDLimit`](@ref) | the standard of a bus, see [`thd_limits`](@ref) |
| [`VoltageIHDLimit`](@ref) | the standard of a bus, see [`ihd_limits`](@ref) |
| [`CurrentRMSLimit`](@ref) | `rateA / Vmin` at every terminal of a branch or transformer, and the `c_rating` of a generator or harmonic source where the case gives one |

A limit whose bound is not finite is not built. A study that bounds fewer
quantities filters the vector, e.g., `filter!(l -> l isa VoltageIHDLimit, limits(data))`.

## Line models

The π-section of a branch at order `h` comes from its line model, `line_model`
for every branch or `line_models[e]` for branch `e`:

| Model | π-section at order `h` |
|:------|:-----------------------|
| [`LumpedLine`](@ref) | `r √h + j x h`, shunt `g + j b h`, with `g` the optional column `g` of the branch (the default) |
| [`ExactPiLine`](@ref) | the exact π-equivalent of the same per-unit totals |
| [`PerLengthLine`](@ref) | the exact π-equivalent of data per metre at `h f1`, e.g., from LineCableModels.jl |
| [`ScaledLine`](@ref) | another model with factors on `r`, `x`, `g` and `b` |

## Transformer magnetising current

A transformer with a core, see [`TransformerExcitation`](@ref) and
[`BHCurve`](@ref), draws its magnetising current as a fixed admittance by
default, [`FixedMagnetising`](@ref). The power flow and the optimal power flow
can instead take the current of the core's magnetisation curve,
[`VoltageDependentMagnetising`](@ref), which injects harmonic current at the
orders it names.
