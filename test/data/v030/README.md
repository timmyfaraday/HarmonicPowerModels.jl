# v0.3.0 reference data

One TOML file per case of `test/data/hpm`, written by HarmonicPowerModels.jl
v0.3.0 (tag `v0.3.0`, commit 7dc6dca) with

```julia
data = HarmonicPowerModels.parse_file(path)
data["zero_sequence_fallback"] = true
hdata = HarmonicPowerModels.replicate(data; H = [1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 15])
```

and, at the zero-sequence harmonics, `HarmonicPowerModels._zero_sequence_view` of
each harmonic network. `test/harmonic_data.jl` compares the harmonic data of
v0.4.0 against it, with the zero-sequence stand-ins that `zero_sequence_fallback`
took written into the case.

Each file holds an array `network`, one entry per harmonic order, with:

- `h`, `sequence` (`"positive"`, `"negative"` or `"zero"`);
- `branch`: `index`, `r`, `x`, `b_fr`, `b_to`, `tap`, `shift` [rad], `status`;
- `shunt`: `key`, `bus`, `gs`, `bs`;
- `gen`: `index`, `bus`, `gsc`, `bsc`;
- `load`: `index`, `bus`, `multiplier`, `ref_angle` [deg];
- `xfmr`: `index`, `r1`, `r2`, `xsc`, `tr`, `ti`, `gsh`;
- at the zero-sequence orders, `zero_sequence_view` with the tables `branch`,
  `shunt`, `gen` and `xfmr` of the view.
