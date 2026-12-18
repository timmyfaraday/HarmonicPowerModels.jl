# Data of the robust harmonic hosting capacity paper

- `ieee30_inductive.m`: the IEEE 30-bus system of the shhc paper without line
  charging, for `risk_factor.jl`.
- `ieee30_cables_mv.m`: the same with its 33 kV lines as underground cables and
  the table `branch_line`, the route length, product and formation of every
  line, for the other scripts.
- `converter_angles.toml`: the current angles of the diode and thyristor
  bridges up to the 25th harmonic, as in `examples/shhc/data`.
- `register/`: the line and cable register read by `register_lines`, see the
  LineCableModels page of the documentation. Its files cite their sources by
  the `origin` or the `register` id of every value. The register ids are rows
  of `register/inputs.csv`, which holds the sources and the basis of every
  interval, see `register/README.md`, and `register/derive.py` the arithmetic
  of every derived value.

The full set of cases and studies of the paper's development, `archive/lcm`, is
kept by Amauri Martins on the branch
[`feat/lcm-archive`](https://github.com/amaurigmartins/HarmonicPowerModels.jl/tree/feat/lcm-archive)
of his fork.
