################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the ideal source of a clean bus                                     #
################################################################################

export IdealSource

################################################################################
# Ideal source — data                                                          #
################################################################################

"""
    IdealSource <: AbstractUnit

A unit `(u, i)` that injects whatever current its node needs: the sink of a
clean bus at the harmonics, where the bus is a reference node held at zero
voltage, see [`harmonic_data`](@ref). It has no equation in any problem, so
its current is the one the node balance leaves.

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the source is connected to.
- `status`: whether the source is in service, at the harmonics only for a
  clean bus.
- `ext`: free-form storage, `:clean_of` the clean bus.

A generator of zero power would do the same in a power flow, but its power
`p = vʳ iʳ + vⁱ iⁱ` is bilinear, which a hosting capacity problem, a convex
program, cannot hold.
"""
Base.@kwdef struct IdealSource <: AbstractUnit
    id    ::Int
    name  ::String                = ""
    node  ::Int
    status::NetworkQuantity{Bool} = true
    ext   ::Dict{Symbol,Any}      = Dict{Symbol,Any}()
end

"an ideal source sits on a reference node, it does not need its island to be supplied"
_draws(::IdealSource) = false

register_unit_type!(IdealSource)

################################################################################
# Ideal source — constraints                                                   #
################################################################################

"""
    fnct_unit(nm, IdealSource; nw)

An ideal source has no constraint: its current is free.
"""
fnct_unit(nm::NetworkModel{P,F}, ::Type{IdealSource}; nw::Int = nw_id_default(nm)
         ) where {P<:AbstractProblemType,F<:IVRFormulation} = nothing
