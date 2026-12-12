################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/load/fixed_load.jl                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

export FixedLoad

################################################################################
# FixedLoad — data                                                             #
################################################################################

"""
    FixedLoad <: AbstractLoad

A unit `(u, i)` that withdraws a given active and reactive power from its node,
and, once it has prices, may give some of it up.

The demand is data: no problem type gives the model any say in it, unless the load
is given levels of curtailment. A demand that follows a profile is still a fixed
load — give `p_set` and `q_set` a [`NetworkVector`](@ref) and each network index
gets its own number. What makes a load *flexible* is that the model chooses the
number, see [`FlexibleLoad`](@ref).

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the load is connected to.
- `p_set`, `q_set`: the active and reactive power withdrawn [pu].
- `c_curt`: the price of one per unit curtailed at each level [currency/pu/h],
  non-negative and not falling. Empty, the default, is a load with no action.
- `p_curt_max`: the most each level may curtail [pu], one per price. `Inf`
  limits a level by `p_set` and nothing else, and so follows the demand; empty,
  the default, is `Inf` for every level.
- `status`: whether the load is in service.
- `ext`: free-form storage.

A demand that is not finite is refused. A negative one is not: it is a load that
injects, which is what a net position is, and has nothing to curtail, so a load
with levels and a demand below zero at any network index is refused.

# Curtailment

In a dispatch problem a load with levels withdraws its demand less what it gives
up, `p^{\\text{d}}_{u} = p^{\\text{set}}_{u} - \\sum_{l} p^{\\text{curt}}_{u,l}`, with
each level between zero and the smaller of its limit and `p_set`, and pays
`\\sum_{l} c^{\\text{curt}}_{u,l} p^{\\text{curt}}_{u,l}` for it. What is not served
takes its reactive power with it at the nominal ratio, `q^{\\text{set}}_{u} /
p^{\\text{set}}_{u}`, so that curtailing a load does not silently change what it does
to voltages; a load with no active demand keeps its reactive one. A power flow
decides nothing and withdraws `p_set` and `q_set`. A curtailable load is no island
source: it puts no power into the island it is in.

In a [`RedispatchProblem`](@ref) the market serves `p_set`, and a curtailment is the
volume of load shed to relieve the network, priced at `c_curt` and held equal across
the contingencies where it is preventive.
"""
Base.@kwdef struct FixedLoad <: AbstractLoad
    id    ::Int
    name  ::String                   = ""
    node  ::Int
    p_set     ::NetworkQuantity{Float64}         = 0.0
    q_set     ::NetworkQuantity{Float64}         = 0.0
    c_curt    ::NetworkQuantity{Vector{Float64}} = Float64[]
    p_curt_max::NetworkQuantity{Vector{Float64}} = Float64[]
    status    ::NetworkQuantity{Bool}            = true
    ext       ::Dict{Symbol,Any}                 = Dict{Symbol,Any}()

    function FixedLoad(id, name, node, p_set, q_set, c_curt, p_curt_max, status, ext)
        all_nw(isfinite, p_set) && all_nw(isfinite, q_set) ||
            throw(ArgumentError("load $id has a demand that is not finite"))
        _has_levels(c_curt) && !all_nw(>=(0), p_set) &&
            throw(ArgumentError("load $id has levels of curtailment and a demand below zero, " *
                                "which is an injection and has nothing to curtail"))

        p_curt_max = _curtailment_limits(c_curt, p_curt_max)
        _check_curtailment("load $id", p_set, c_curt, p_curt_max)

        return new(id, name, node, p_set, q_set, c_curt, p_curt_max, status, ext)
    end
end

register_unit_type!(FixedLoad)

"""
    _ratio_columns(::Type{FixedLoad})

A load is read from a table with a share of its demand in place of a limit: `f_curt`,
one per level, is read as `p_curt_max = f_curt * p_set`. See [`parse_tables`](@ref).
"""
_ratio_columns(::Type{FixedLoad}) = (:f_curt => (:p_curt_max, :p_set),)

demand(::NetworkModel, ld::FixedLoad, ::Int; nw::Int) = (ld.p_set, ld.q_set)

################################################################################
# FixedLoad — curtailment                                                      #
################################################################################

"""
    variable_unit(nm, FixedLoad; nw)

The volume each in-service load with levels curtails, one variable per level. A
power flow creates nothing, and nor does a load without levels.
"""
variable_unit(nm::NetworkModel{P,F}, ::Type{FixedLoad}; nw::Int = nw_id_default(nm)
             ) where {P<:AbstractDispatchProblem,F<:AbstractFormulationType} =
    _variable_curtailment!(nm, FixedLoad; nw)

function demand(nm::NetworkModel{P,F}, ld::FixedLoad, u::Int; nw::Int
               ) where {P<:AbstractDispatchProblem,F<:AbstractFormulationType}
    isempty(ld.c_curt) && return (ld.p_set, ld.q_set)

    curtailed = _curtailment_volume(nm, ld, u; nw)
    ratio     = iszero(ld.p_set) ? 0.0 : ld.q_set / ld.p_set

    return (ld.p_set - curtailed, ld.q_set - ratio * curtailed)
end

"""
    dispatch_cost(nm, FixedLoad, u; nw)
    redispatch_cost(nm, FixedLoad, u; nw)

What load `u` pays at network index `nw` for what it curtails, as a JuMP expression
or `0.0`. The same in both problems: the load has no cost of consuming, and in a
redispatch every per unit it gives up is the intervention itself.
"""
dispatch_cost(nm::NetworkModel, ::Type{FixedLoad}, u::Int; nw::Int) =
    _curtailment_cost(nm, unit(nm, u; nw)::FixedLoad, u; nw)

redispatch_cost(nm::NetworkModel, ::Type{FixedLoad}, u::Int; nw::Int) =
    _curtailment_cost(nm, unit(nm, u; nw)::FixedLoad, u; nw)

"""
    redispatch_controls(nm, FixedLoad)

The volume of a **preventive** curtailment, held equal across the contingencies, and
nothing where no load has levels: a load is a measure only if it curtails, and one
that does not must stay free to be lost in a contingency.
"""
redispatch_controls(nm::NetworkModel, ::Type{FixedLoad}) =
    any(ld -> ld isa FixedLoad && _has_levels(ld.c_curt), values(units(network(nm)))) ? (:p_curt,) : ()
