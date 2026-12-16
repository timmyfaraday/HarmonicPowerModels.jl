################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Helpers shared by the example scripts.                                       #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the zero-sequence stand-ins every example documents (D3)            #
#          the source column of a study, source_study, by count or by bus     #
################################################################################

using HarmonicPowerModels

"the path of a harmonic case of the package's test data"
hpm_case(name::String) = joinpath(HarmonicPowerModels.BASE_DIR, "test", "data", "hpm", "$name.m")

"""
    zero_sequence_standins!(case)

Write the positive-sequence data into the zero-sequence columns of a case that
has none, as v0.3 did with `zero_sequence_fallback = true`: the branch columns
`r0`, `x0` and `b0` take `r`, `x` and `b`, the generator columns `rsc0` and
`xsc0` take `rsc` and `xsc`, and every bus shunt is earthed. Missing
zero-sequence data are an error in v0.4 (D3), so every script that calls this
says so in its header as a change to its input data.
"""
function zero_sequence_standins!(case::Dict{String,Any})
    for r in get(case, "branch", Dict{String,Any}[])
        r["r0"], r["x0"], r["b0"] = r["r"], r["x"], r["b"]
    end
    for r in get(case, "gen_sc", Dict{String,Any}[])
        r["rsc0"], r["xsc0"] = r["rsc"], r["xsc"]
    end
    haskey(case, "bus_harmonics") || (case["bus_harmonics"] = [Dict{String,Any}() for _ in case["bus"]])
    for r in case["bus_harmonics"]
        r["shunt_earthed"] = 1
    end
    return case
end

"the complex value of a solution entry with the fields `<key>_real` and `<key>_imag`"
phasor(entry::Dict{String,Any}, key::String) = complex(entry["$(key)_real"], entry["$(key)_imag"])

"the harmonic order of every network index of `data`"
orders(data) = Dict(n => harmonic_order(data, n) for n in nw_ids(data))

"the harmonic source of every node that has one, `node => unit id`"
sources_by_node(data) = Dict(u.node => u.id for u in values(units(network(data))) if u isa HarmonicSource)

"the buses of `case` with a load, in case order"
loaded_buses(case) = [Int(b["bus_i"]) for b in case["bus"] if b["Pd"] != 0 || b["Qd"] != 0]

"""
    source_study(case, N; harmonics, kwargs...) -> (; case, data, units, bus)
    source_study(case, buses; harmonics, kwargs...)

`case` over `harmonics` with a harmonic source at the first `N` loaded buses
only, or at the loaded `buses`, through the `source` column of `bus_harmonics`
(0 at the other loaded buses): `units` the harmonic sources in the order given
and `bus[u]` the bus of source `u`. `kwargs` go to `harmonic_data`, e.g., the
`line_models` of the branches.
"""
source_study(case, N::Int; kwargs...) = source_study(case, loaded_buses(case)[1:N]; kwargs...)

function source_study(case, buses::AbstractVector{<:Integer}; harmonics, kwargs...)
    case   = deepcopy(case)
    loaded = loaded_buses(case)
    issubset(buses, loaded) || throw(ArgumentError("a harmonic source needs a loaded bus, got $(setdiff(buses, loaded))"))
    haskey(case, "bus_harmonics") || (case["bus_harmonics"] = [Dict{String,Any}() for _ in case["bus"]])
    for i in loaded
        case["bus_harmonics"][findfirst(b -> Int(b["bus_i"]) == i, case["bus"])]["source"] = i in buses ? 1 : 0
    end
    data = harmonic_data(case; harmonics, kwargs...)
    at   = sources_by_node(data)
    return (; case, data, units = [at[i] for i in buses], bus = Dict(u => i for (i, u) in at))
end
