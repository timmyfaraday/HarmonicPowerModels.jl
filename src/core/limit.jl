################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the limits over the harmonics, data                                 #
################################################################################

export AbstractLimit, VoltageRMSLimit, VoltageTHDLimit, VoltageIHDLimit, CurrentRMSLimit
export TerminalCurrent, UnitCurrent
export limits

################################################################################
# Limits — data                                                                #
################################################################################
# A limit spans the harmonics of one quantity: the voltage of a node, or the
# current through a terminal or a unit. It is data, written by the parser from
# the ratings and the standards of a case, and stored with the network under
# `ext[:limits]`. A rating that is not finite writes no limit (D8). One module
# turns every limit into constraints, deterministic or as a chance constraint,
# so no component writes its own.

"""
    AbstractLimit

A limit on one quantity over the harmonics. See [`limits`](@ref).
"""
abstract type AbstractLimit end

"""
    VoltageRMSLimit(node, v_min, v_max)

The root mean square of the voltage of `node` over the fundamental and the
harmonics lies between `v_min` and `v_max` [pu].
"""
struct VoltageRMSLimit <: AbstractLimit
    node ::Int
    v_min::Float64
    v_max::Float64
end

"""
    VoltageTHDLimit(node, thd_max)

The total harmonic distortion of the voltage of `node`, i.e., the root mean
square of its harmonics relative to its fundamental, is at most `thd_max`
[pu/pu].
"""
struct VoltageTHDLimit <: AbstractLimit
    node   ::Int
    thd_max::Float64
end

"""
    VoltageIHDLimit(node, ihd_max)

The individual harmonic distortion of the voltage of `node` at order `h`, i.e.,
its magnitude relative to the fundamental, is at most `ihd_max[h]` [pu/pu], for
every order `h` that `ihd_max` holds.
"""
struct VoltageIHDLimit <: AbstractLimit
    node   ::Int
    ihd_max::Dict{Int,Float64}
end

"""
    TerminalCurrent(edge, terminal)

The current into terminal `terminal` of edge `edge`, at the network indices
where the edge is in service.
"""
struct TerminalCurrent
    edge    ::Int
    terminal::Int
end

"""
    UnitCurrent(unit)

The current of unit `unit`, at the network indices where the unit is in
service.
"""
struct UnitCurrent
    unit::Int
end

"""
    CurrentRMSLimit(name, terms, i_max)

The root mean square of one current over the fundamental and the harmonics is
at most `i_max` [pu]. At each network index the current is the sum of the
`terms` that are in service there. One physical current may be carried by more
than one component: a transformer winding by the transformer at the positive
and negative sequence and by its zero-sequence equivalent at the triplen
harmonics, see [`harmonic_data`](@ref).
"""
struct CurrentRMSLimit <: AbstractLimit
    name ::String
    terms::Vector{Union{TerminalCurrent,UnitCurrent}}
    i_max::Float64
end

"""
    limits(data)

The limits of a data set, see [`AbstractLimit`](@ref).
"""
limits(data::NetworkData)::Vector{AbstractLimit} = get(data.ext, :limits, AbstractLimit[])
