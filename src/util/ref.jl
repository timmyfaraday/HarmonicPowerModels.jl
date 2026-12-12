################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.2.1 - reviewed TVA                                                        #
################################################################################

# filter
""
function ref_add_filter!(ref::Dict{Symbol,<:Any}, data::Dict{String,<:Any})
    _PMs.apply_pm!(_ref_add_filter!, ref, data)
end
""
function _ref_add_filter!(ref::Dict{Symbol,<:Any}, data::Dict{String,<:Any})
    if !haskey(ref, :filter)
        ref[:filter] = Dict()
        ref[:bus_filters] = Dict((i, []) for (i,bus) in ref[:bus])
    else
        ref[:filter] = Dict(f for f in ref[:filter] if f.second["bus"] in keys(ref[:bus]))

        bus_filters = Dict((i, Int[]) for (i,bus) in ref[:bus])
        for (i,filter) in ref[:filter]
            push!(bus_filters[filter["bus"]], i)
        end
        ref[:bus_filters] = bus_filters
    end
end

# xfmr
""
function ref_add_xfmr!(ref::Dict{Symbol,<:Any}, data::Dict{String,<:Any})
    _PMs.apply_pm!(_ref_add_xfmr!, ref, data)
end
""
function _ref_add_xfmr!(ref::Dict{Symbol,<:Any}, data::Dict{String,<:Any})
    if !haskey(ref, :xfmr)
        ref[:xfmr] = Dict()
        ref[:xfmr_arcs_from] = Dict()
        ref[:xfmr_arcs_to] = Dict()
        ref[:xfmr_arcs] = Dict()
        ref[:bus_arcs_xfmr] = Dict((i, []) for (i,bus) in ref[:bus])
    else
        ref[:xfmr] = Dict(x for x in ref[:xfmr] if  x.second["f_bus"] in keys(ref[:bus]) &&
                                                    x.second["t_bus"] in keys(ref[:bus]))
        
        ref[:xfmr_arcs_from] = [(x,xfmr["f_bus"],xfmr["t_bus"]) for (x,xfmr) in ref[:xfmr]]
        ref[:xfmr_arcs_to]   = [(x,xfmr["t_bus"],xfmr["f_bus"]) for (x,xfmr) in ref[:xfmr]]
        ref[:xfmr_arcs] = [ref[:xfmr_arcs_from]; ref[:xfmr_arcs_to]]

        bus_arcs_xfmr = Dict((i, []) for (i,bus) in ref[:bus])
        for (x,i,j) in ref[:xfmr_arcs]
            push!(bus_arcs_xfmr[i], (x,i,j))
        end
        ref[:bus_arcs_xfmr] = bus_arcs_xfmr
    end
end
# zero sequence
"""
    ref_add_zero_sequence!(ref, data)

Replace, at every zero-sequence harmonic (`harmonic_sequence === :zero`), the branches,
generators and bus shunts of the reference by those of the zero-sequence view of the
network (`_zero_sequence_view` with `xfmr = false`), so the IV formulations use the same
zero-sequence network as the second-order cone program. `xfmr` records keep their own
winding constraints. Branches the view opens carry `zs_open`, winding pairs that earth one
side carry `earth_fr` or `earth_to`, and `constraint_branch` reads both. Bus shunts the
view drops (unearthed stars) leave `bus_shunts`. The data themselves are not changed: the
view holds copies. Missing zero-sequence data raise an error unless the data set
`zero_sequence_fallback = true` before `replicate`.
"""
function ref_add_zero_sequence!(ref::Dict{Symbol,<:Any}, data::Dict{String,<:Any})
    _PMs.apply_pm!(_ref_add_zero_sequence!, ref, data)
end

"""
    _ref_add_zero_sequence!(ref, data)

Single-network body of [`ref_add_zero_sequence!`](@ref).
"""
function _ref_add_zero_sequence!(ref::Dict{Symbol,<:Any}, data::Dict{String,<:Any})
    Symbol(get(data, "harmonic_sequence", :positive)) === :zero || return
    ntw = Dict{String,Any}(
        "harmonic_sequence"      => :zero,
        "zero_sequence_fallback" => get(data, "zero_sequence_fallback", false),
        "bus"    => data["bus"],
        "branch" => Dict{String,Any}(string(b) => br for (b, br) in ref[:branch]),
        "gen"    => Dict{String,Any}(string(g) => gen for (g, gen) in ref[:gen]),
        "shunt"  => Dict{String,Any}(string(s) => sh for (s, sh) in get(ref, :shunt, Dict())))
    view = _zero_sequence_view(ntw; xfmr = false)

    for (b, br) in view["branch"]; ref[:branch][parse(Int, b)] = br; end
    for (g, gen) in view["gen"];   ref[:gen][parse(Int, g)]    = gen; end
    ref[:shunt] = Dict{Int,Any}(parse(Int, s) => sh for (s, sh) in view["shunt"])
    bus_shunts = Dict{Int,Vector{Int}}(i => Int[] for i in keys(ref[:bus]))
    for (s, sh) in ref[:shunt]
        haskey(bus_shunts, sh["shunt_bus"]) && push!(bus_shunts[sh["shunt_bus"]], s)
    end
    ref[:bus_shunts] = bus_shunts
    return
end
