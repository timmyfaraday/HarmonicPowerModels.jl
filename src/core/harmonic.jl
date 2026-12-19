################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - harmonic problem and formulation types, the harmonic dimension      #
# v0.4.0 - the response problem of the reduced stochastic hosting capacity     #
################################################################################

export HarmonicIVRFormulation
export AbstractHostingCapacityProblem
export HarmonicPowerFlowProblem, HarmonicOptimalPowerFlowProblem
export HostingCapacityProblem, StochasticHostingCapacityProblem, RobustHostingCapacityProblem
export HarmonicResponseProblem
export AbstractSequence, PositiveSequence, NegativeSequence, ZeroSequence
export harmonic_dimension, harmonic_order, harmonic_sequence, harmonic_ids, fundamental_id
export is_fundamental

################################################################################
# Problem types                                                                #
################################################################################

"""
    HarmonicPowerFlowProblem <: LoadFlowProblem

Determine the voltages and currents of a network at the fundamental and at
every harmonic. The fundamental is a load flow. At a harmonic the harmonic
sources inject a fixed spectrum, relative to their own fundamental current, and
the network answers with its harmonic voltages. The objective is identically
zero.
"""
abstract type HarmonicPowerFlowProblem <: LoadFlowProblem end

"""
    HarmonicOptimalPowerFlowProblem <: OptimalPowerFlowProblem

Minimize the generation cost at the fundamental subject to the network physics
at the fundamental and at every harmonic, and to the limits on the voltage and
current distortion. The harmonic sources inject a fixed spectrum, relative to
their own fundamental current.
"""
abstract type HarmonicOptimalPowerFlowProblem <: OptimalPowerFlowProblem end

"""
    AbstractHostingCapacityProblem <: AbstractDispatchProblem

Root of the harmonic hosting capacity problems: find the largest harmonic
currents a set of harmonic sources may inject, allocated by a fairness
principle, such that no voltage or current limit is exceeded.
"""
abstract type AbstractHostingCapacityProblem <: AbstractDispatchProblem end

"""
    HostingCapacityProblem <: AbstractHostingCapacityProblem

Deterministic harmonic hosting capacity: the magnitude of the harmonic current
of every source is decided at the angle of its reference, around a fundamental
that is data, see [`solve_hhc`](@ref).
"""
abstract type HostingCapacityProblem <: AbstractHostingCapacityProblem end

"""
    StochasticHostingCapacityProblem <: AbstractHostingCapacityProblem

Stochastic harmonic hosting capacity: the harmonic currents of the sources are
random, expanded in polynomial chaos over the `:pce` dimension, and the limits
hold as chance constraints.
"""
abstract type StochasticHostingCapacityProblem <: AbstractHostingCapacityProblem end

"""
    RobustHostingCapacityProblem <: AbstractHostingCapacityProblem

Robust harmonic hosting capacity: the stochastic problem required to hold at
every point of a box of uncertain network parameters, solved by a cutting set
whose parameter points are coordinates of the `:scenario` dimension.
"""
abstract type RobustHostingCapacityProblem <: AbstractHostingCapacityProblem end

"""
    HarmonicResponseProblem <: AbstractHostingCapacityProblem

The response of every limited quantity at every harmonic to a unit current of
each harmonic source alone, around a fundamental that is data. A linear system:
the network equations of the hosting capacity, without its principle or
objective, read off as a [`ResponseSystem`](@ref). The reduced stochastic and
the robust hosting capacity are built from it, see [`limit_responses`](@ref).
"""
abstract type HarmonicResponseProblem <: AbstractHostingCapacityProblem end

################################################################################
# Formulation types                                                            #
################################################################################

"""
    HarmonicIVRFormulation <: IVRFormulation

The current-voltage formulation in rectangular coordinates, posed at the
fundamental and at every harmonic of the `:harmonic` dimension. The network
equations are those of [`IVRFormulation`](@ref), unchanged: what differs between
harmonics is data, i.e., the parameters and the status of the components.
"""
abstract type HarmonicIVRFormulation <: IVRFormulation end

################################################################################
# Sequences                                                                    #
################################################################################

"""
    AbstractSequence

The symmetrical component a harmonic order belongs to in a balanced three-phase
system: [`PositiveSequence`](@ref) for `h ≡ 1 (mod 3)`, [`NegativeSequence`](@ref)
for `h ≡ 2 (mod 3)` and [`ZeroSequence`](@ref) for `h ≡ 0 (mod 3)`.
"""
abstract type AbstractSequence end

"the positive sequence, harmonic orders `h ≡ 1 (mod 3)`"
struct PositiveSequence <: AbstractSequence end

"the negative sequence, harmonic orders `h ≡ 2 (mod 3)`"
struct NegativeSequence <: AbstractSequence end

"the zero sequence, harmonic orders `h ≡ 0 (mod 3)`, i.e., the triplen orders"
struct ZeroSequence <: AbstractSequence end

"""
    harmonic_sequence(h)

The [`AbstractSequence`](@ref) of the integer harmonic order `h`.
"""
function harmonic_sequence(h::Integer)
    h >= 1 || throw(ArgumentError("a harmonic order is a positive integer, got $h"))
    r = mod(h, 3)
    return r == 1 ? PositiveSequence() : r == 2 ? NegativeSequence() : ZeroSequence()
end

################################################################################
# The harmonic dimension                                                       #
################################################################################

"""
    harmonic_dimension(harmonics)

The `:harmonic` [`Dimension`](@ref) over the harmonic orders `harmonics`, which
must hold the fundamental `1` and be strictly increasing. Each coordinate carries
its order as the property `:h` and its [`AbstractSequence`](@ref) as `:sequence`.

# Examples
```julia
julia> dim = harmonic_dimension([1, 3, 5, 7]);

julia> dim_prop(dim, :harmonic, 2, :h)
3
```
"""
function harmonic_dimension(harmonics::AbstractVector{<:Integer})
    isempty(harmonics) && throw(ArgumentError("the harmonic orders are empty"))
    first(harmonics) == 1 ||
        throw(ArgumentError("the harmonic orders must start at the fundamental 1, got $(first(harmonics))"))
    all(diff(harmonics) .> 0) ||
        throw(ArgumentError("the harmonic orders must be strictly increasing, got $(harmonics)"))

    props = [Dict{Symbol,Any}(:h => Int(h), :sequence => harmonic_sequence(h)) for h in harmonics]
    return Dimension(:harmonic => props)
end

"the harmonic order `h` of network index `n`"
harmonic_order(dim::Dimension, n::Int) = dim_prop(dim, n, :harmonic, :h)::Int

"the [`AbstractSequence`](@ref) of network index `n`"
harmonic_sequence(dim::Dimension, n::Int) = dim_prop(dim, n, :harmonic, :sequence)::AbstractSequence

"whether network index `n` lies at the fundamental"
is_fundamental(dim::Dimension, n::Int) = harmonic_order(dim, n) == 1

"""
    harmonic_ids(dim, n)

The network indices that share every coordinate of `n` but the harmonic one, in
the order of the harmonics. These are the indices a limit over the harmonics of
one quantity sums over.
"""
harmonic_ids(dim::Dimension, n::Int) = similar_ids(dim, n; harmonic = 1:dim_length(dim, :harmonic))

"""
    fundamental_id(dim, n)

The network index of the fundamental that shares every other coordinate of `n`.
A window over the harmonics, as a hosting capacity problem poses, may hold no
fundamental, which is an error here: such a problem takes its fundamental as
data, see [`FundamentalPoint`](@ref).
"""
function fundamental_id(dim::Dimension, n::Int)
    c = findfirst(k -> dim_prop(dim, :harmonic, k, :h) == 1, 1:dim_length(dim, :harmonic))
    c === nothing &&
        throw(ArgumentError("the harmonic dimension holds no fundamental, it is data here, see `FundamentalPoint`"))

    return similar_id(dim, n; harmonic = c)
end

for f in (:harmonic_order, :harmonic_ids, :fundamental_id, :is_fundamental)
    @eval $f(net::Network, n::Int) = $f(net.dim, n)
    @eval $f(data::NetworkData, n::Int) = $f(data.net.dim, n)
    @eval $f(nm::NetworkModel, n::Int) = $f(dimension(nm), n)
end
harmonic_sequence(nm::NetworkModel, n::Int) = harmonic_sequence(dimension(nm), n)
harmonic_sequence(net::Network, n::Int) = harmonic_sequence(net.dim, n)
harmonic_sequence(data::NetworkData, n::Int) = harmonic_sequence(data.net.dim, n)
