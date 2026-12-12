################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic source unit, data                                      #
################################################################################

export HarmonicSource

################################################################################
# Harmonic source — data                                                       #
################################################################################

"""
    HarmonicSource <: AbstractUnit

A unit `(u, i)` that injects a current at the harmonics, e.g., a converter. It is
in service at the harmonics only: its fundamental behaviour is that of the unit
it belongs to, its `host`, typically a [`FixedLoad`](@ref).

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the source is connected to.
- `host`: the unit whose fundamental current the spectrum is relative to.
- `i_magn_prop`: the spectrum, i.e., the magnitude of the harmonic current
  proportional to the fundamental current of `host` [pu/pu], per harmonic.
- `i_angl_set`: the angle of the harmonic current relative to the fundamental
  current of `host` [rad], per harmonic. The parser sets its sign by the
  sequence of the harmonic: kept in the positive, reversed in the negative and
  zero in the zero sequence (D7).
- `i_max`: the rating of the source, i.e., the limit on the root mean square of
  its current over the fundamental and the harmonics [pu]. `Inf` sets no limit.
- `status`: whether the source is in service, `false` at the fundamental.
- `ext`: free-form storage.

What the problem does with the spectrum is a method on the problem type: a
power flow injects it as given, a hosting capacity problem decides the
magnitude instead.
"""
Base.@kwdef struct HarmonicSource <: AbstractUnit
    id         ::Int
    name       ::String                   = ""
    node       ::Int
    host       ::Int
    i_magn_prop::NetworkQuantity{Float64} = 0.0
    i_angl_set ::NetworkQuantity{Float64} = 0.0
    i_max      ::Float64                  = Inf
    status     ::NetworkQuantity{Bool}    = true
    ext        ::Dict{Symbol,Any}         = Dict{Symbol,Any}()

    function HarmonicSource(id, name, node, host, i_magn_prop, i_angl_set, i_max, status, ext)
        all_nw(x -> isfinite(x) && x >= 0, i_magn_prop) ||
            throw(ArgumentError("harmonic source $id has a spectrum that is negative or not finite"))
        all_nw(isfinite, i_angl_set) ||
            throw(ArgumentError("harmonic source $id has a reference angle that is not finite"))
        i_max >= 0 ||
            throw(ArgumentError("harmonic source $id has a negative or NaN rating"))
        return new(id, name, node, host, i_magn_prop, i_angl_set, i_max, status, ext)
    end
end

"a harmonic source injects, it does not need its island to be supplied"
_draws(::HarmonicSource) = false
