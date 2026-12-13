################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the fundamental operating point as data                             #
################################################################################

export FundamentalPoint, fundamental_point

################################################################################
# Fundamental point                                                            #
################################################################################

"""
    FundamentalPoint(v, i_term, i_unit)

The operating point of a network at the fundamental, as data: the voltage of
every node `v[i]`, the current into every terminal `i_term[(e, t)]` and the
current every unit injects `i_unit[u]`, in pu, for the components in service
at the fundamental.

A hosting capacity problem decides the harmonics only (D9). It takes the
fundamental from a point like this one, see [`fundamental_point`](@ref), which
is what turns its limits into convex constraints, see [`fnct_limit`](@ref), and
what its [`LocalAngle`](@ref) reference measures the harmonic angles against.
"""
struct FundamentalPoint
    v     ::Dict{Int,ComplexF64}
    i_term::Dict{Tuple{Int,Int},ComplexF64}
    i_unit::Dict{Int,ComplexF64}
end

"""
    fundamental_point(nm)

The [`FundamentalPoint`](@ref) a model was given under `ext[:fundamental]`.
"""
function fundamental_point(nm::NetworkModel)
    haskey(nm.ext, :fundamental) ||
        throw(ArgumentError("the model holds no fundamental and was given no `FundamentalPoint`"))

    return nm.ext[:fundamental]::FundamentalPoint
end
