# LineCableModels

The package extension for
[LineCableModels.jl](https://github.com/Electa-Git/LineCableModels.jl) loads
with both packages:

```julia
using HarmonicPowerModels, LineCableModels
```

It gives a method of [`UncertainLines`](@ref) whose line models are computed by
LineCableModels. Every uncertain branch names a function `problem(p, f)` that
returns a LineCableModels `LineParametersProblem` at the point `p` of the box
and the frequency `f` [Hz], its length [m], as a number or a function of `p`,
and its impedance base [Ω]:

```julia
lines = UncertainLines(Dict(e => (problem = cable_problem, len = 1e3 * km[e], zbase = 33.0^2 / 100)
                            for e in cables),
                       CoaxialFormulation(transposition = true), box)
```

The extension computes each problem with the formulation, transforms its
impedance and admittance matrices into sequences, and serves the sequence of
the order asked as a [`PerLengthLine`](@ref), the exact π-section of the branch
at its length. Branches with the same problem function share one table of
results, keyed by point and frequency, so a design shared by many cables is
computed once per point and frequency. A branch may name the coordinates of
the box its problem reads, `coordinates`, so that points that differ elsewhere
share its results.

## The register

[`register_lines`](@ref) builds the uncertain lines of a case from a register,
a folder of TOML files with the materials, the families of physical inputs with
their intervals, the products and the formations, see
`examples/rhhc/data/register`. It covers screened single-core cables in
touching trefoil and aluminium conductors steel reinforced on a tower under a
steel earth wire, in a homogeneous earth. A table of the case names the product,
the formation and the route length of every line, and the box is named by its
coordinates, `<input>_<FAMILY>`:

```julia
case  = read_case("examples/rhhc/data/ieee30_cables_mv.m")
lines = register_lines("examples/rhhc/data/register", case, case["branch_line"],
                       [:R20_U33, :eps_U33, :t_ins_U33, :rho_EARTH])
```

The scripts in `examples/rhhc` use the register on the IEEE 30-bus system of the
robust hosting capacity paper.
