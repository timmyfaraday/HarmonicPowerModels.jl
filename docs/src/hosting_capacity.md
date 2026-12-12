# Harmonic Hosting Capacity

## Goal of the Problem Formulation

The harmonic hosting capacity problem aims at determining the maximum amount of 
harmonic current that may be injected in order for a subset of the following 
technical limits not to be exceeded:
- individual harmonic voltage distortion limits
- total harmonic voltage distortion limits
- rms voltage limits
- rms current limits of the branches and transformers

## Selecting the Limits

The individual harmonic voltage distortion limits are always enforced. The
cross-harmonic limits can be switched off in the harmonic data, e.g., to keep
only the individual harmonic voltage distortion limits:

```julia
hdata["hhc_limits"] = Dict("voltage_rms" => false,
                           "voltage_thd" => false,
                           "current_rms" => false)
```

A limit that is switched off is not built at all, which keeps the model small
and well scaled. Every limit is on by default.

## Bus Couplers

Branches with a near-zero impedance, e.g., bus couplers, make the hosting
capacity model badly scaled, as their impedance can be several orders of
magnitude below that of the other branches. `merge_bus_couplers!` merges the
buses they join before the harmonic data is built:

```julia
data   = HarmonicPowerModels.parse_file(path)
merged = merge_bus_couplers!(data; zmax=1e-4)  # removed bus => merged bus
hdata  = replicate(data, H=H)
```
