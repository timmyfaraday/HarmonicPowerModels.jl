################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/io/common.jl                                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
# v0.4.0 - tables, arrow and dashboard input and output cut                    #
################################################################################

################################################################################
# File input                                                                   #
################################################################################

"""
    parse_file(path)

Parse a network into a [`NetworkData`](@ref), choosing the reader from what
`path` is: a `.m` file is read by [`parse_matpower`](@ref).
"""
function parse_file(path::AbstractString)
    ext = lowercase(splitext(path)[2])
    ext == ".m" && return parse_matpower(path)

    throw(ArgumentError("no reader is available for a `$ext` file"))
end

"""
    component_types()

The component types known by name, as a `Dict{String,Type}`.

Read off the registries, so an edge or unit type an extension package registers
through [`register_edge_type!`](@ref) or [`register_unit_type!`](@ref) is
known the moment it exists.
"""
function component_types()
    types = Dict{String,Type}("Node" => Node)
    for T in edge_types()
        types[string(nameof(T))] = T
    end
    for T in unit_types()
        types[string(nameof(T))] = T
    end

    return types
end
