################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the active filter unit, data                                        #
################################################################################

export ActiveFilter

################################################################################
# Active filter — data                                                         #
################################################################################

"""
    ActiveFilter <: AbstractUnit

A unit `(u, i)` that injects a decided current at the harmonics without
drawing active power over the fundamental and the harmonics together.

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the filter is connected to.
- `i_max`: the limit on the root mean square of its current [pu]. `Inf` sets
  no limit.
- `status`: whether the filter is in service.
- `ext`: free-form storage.
"""
Base.@kwdef struct ActiveFilter <: AbstractUnit
    id    ::Int
    name  ::String                = ""
    node  ::Int
    i_max ::Float64               = Inf
    status::NetworkQuantity{Bool} = true
    ext   ::Dict{Symbol,Any}      = Dict{Symbol,Any}()

    function ActiveFilter(id, name, node, i_max, status, ext)
        i_max >= 0 || throw(ArgumentError("active filter $id has a negative or NaN rating"))
        return new(id, name, node, i_max, status, ext)
    end
end

"a filter injects, it does not need its island to be supplied"
_draws(::ActiveFilter) = false
