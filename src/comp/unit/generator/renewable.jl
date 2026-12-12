################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/generator/renewable.jl                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

export Renewable

################################################################################
# Renewable — data                                                             #
################################################################################

"""
    Renewable <: AbstractGenerator

A unit `(u, i)` that injects a given time series and may give some of it up at a
price.

Where a [`Generator`](@ref) decides its output within a capability, a renewable
has none to decide: its output is what the weather offers, `p_set`, and the only
thing the model chooses is how much of it to curtail. That is what a wind farm, a
solar plant or a run-of-river inflow is to a dispatch, and it is the whole
difference between this type and a generator whose `p_max` is the same series. A
generator that may back off is paid nothing for the output it did not need, and
is held to a capability that moves with the series; a renewable pays a price per
level for what it gives up, and is bounded by the series by construction.

The output, with `p^{\\text{curt}}_{u,l}` the volume of level `l`, is

```math
p_{u} = p^{\\text{set}}_{u} - \\sum_{l} p^{\\text{curt}}_{u,l}, \\qquad
0 \\le p^{\\text{curt}}_{u,l} \\le \\min(p^{\\text{curt,max}}_{u,l}, p^{\\text{set}}_{u}),
```

and what it pays is `\\sum_{l} c^{\\text{curt}}_{u,l} p^{\\text{curt}}_{u,l}`.

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the unit is connected to.
- `p_set`: the output the weather offers [pu], non-negative. It is the market
  schedule of a [`RedispatchProblem`](@ref) and the output a [`LoadFlowProblem`](@ref)
  holds. May vary over the network index, which is how a profile arrives.
- `q_set`: the reactive output a load flow holds [pu].
- `q_min`, `q_max`: the reactive limits [pu] of a dispatch in a formulation that
  has reactive power. `-Inf` and `Inf`, the defaults, leave it unlimited.
- `c_curt`: the price of one per unit curtailed at each level [currency/pu/h],
  non-negative and not falling. Empty, the default, is a unit with no action.
- `p_curt_max`: the most each level may curtail [pu], one per price. `Inf`
  limits a level by `p_set` and nothing else, and so follows the series; empty,
  the default, is `Inf` for every level.
- `status`: whether the unit is in service.
- `ext`: free-form storage.

# Per problem
- A **load flow** holds the output at `p_set` and creates no curtailment: it
  decides nothing. This holds at the reference node too, where the unit never
  closes the balance.
- An **optimal power flow** chooses the volume of each level.
- A **redispatch** takes `p_set` as the market schedule and a curtailment as a
  move down: the unit has no way up, and every per unit it gives up is the
  intervention itself, priced at `c_curt`.

The number of levels is one number for the unit over the whole network index,
and the prices, the limits and the output are checked against each other at
every index when the unit is built. See [`Redispatch`](@ref) for which
curtailments are held across contingencies.
"""
Base.@kwdef struct Renewable <: AbstractGenerator
    id        ::Int
    name      ::String                           = ""
    node      ::Int
    p_set     ::NetworkQuantity{Float64}         = 0.0
    q_set     ::NetworkQuantity{Float64}         = 0.0
    q_min     ::NetworkQuantity{Float64}         = -Inf
    q_max     ::NetworkQuantity{Float64}         = Inf
    c_curt    ::NetworkQuantity{Vector{Float64}} = Float64[]
    p_curt_max::NetworkQuantity{Vector{Float64}} = Float64[]
    status    ::NetworkQuantity{Bool}            = true
    ext       ::Dict{Symbol,Any}                 = Dict{Symbol,Any}()

    function Renewable(id, name, node, p_set, q_set, q_min, q_max, c_curt, p_curt_max,
                       status, ext)
        all_nw(isfinite, p_set) && all_nw(>=(0), p_set) ||
            throw(ArgumentError("renewable $id has a p_set that is negative or not finite"))
        all_nw(isfinite, q_set) ||
            throw(ArgumentError("renewable $id has a q_set that is not finite"))
        all(x -> all_nw(!isnan, x), (q_min, q_max)) ||
            throw(ArgumentError("renewable $id has a reactive limit that is NaN"))
        all_nw(<=, q_min, q_max) ||
            throw(ArgumentError("renewable $id has q_min above q_max"))

        p_curt_max = _curtailment_limits(c_curt, p_curt_max)
        _check_curtailment("renewable $id", p_set, c_curt, p_curt_max)

        return new(id, name, node, p_set, q_set, q_min, q_max, c_curt, p_curt_max, status, ext)
    end
end

register_unit_type!(Renewable)

"""
    structure_gates(r)

A renewable is given a bound on its reactive output only where the limit is
finite, so those fields decide the shape of its model. The levels do not: a limit
that is `Inf` follows the output rather than leaving the volume unbounded.
See [`structure_gates`](@ref).
"""
structure_gates(::Renewable) = (:q_min, :q_max)

"""
    _ratio_columns(::Type{Renewable})

A renewable is read from a table with a share of its output in place of a limit:
`f_curt`, one per level, is read as `p_curt_max = f_curt * p_set`. See
[`parse_tables`](@ref).
"""
_ratio_columns(::Type{Renewable}) = (:f_curt => (:p_curt_max, :p_set),)

################################################################################
# Renewable — variables and constraints                                        #
################################################################################

# A renewable is a generator in every sense the model asks about except the
# ones below, and each method of a generator that would otherwise take it, which
# reads a capability it does not have, is written out again here with the same
# signature. A method with a more general signature in either argument would be
# ambiguous with the generator's rather than the more specific, which is why this
# is a loop over the six signatures and not a method on the abstract problem or
# formulation.
#
# `variable_unit` creates the curtailment of every in-service renewable and, in a
# formulation that has reactive power, its reactive output. There is no `p_gen` to
# decide: the output is `p_set` less what is curtailed, an expression, and a load
# flow creates nothing, so a renewable sits at its output.
#
# `fnct_unit` links that output to what the unit injects. A load flow injects
# `p_set`, whatever the node, and `q_set` where there is reactive power; a dispatch
# injects `p_set` less the curtailed volume, and a reactive power that is free
# within `[q_min, q_max]`.

for P in (:AbstractPowerFlowProblem, :AbstractDispatchProblem, :RedispatchProblem),
    F in (:IVRFormulation, :LPFFormulation)
    @eval begin
        variable_unit(nm::NetworkModel{P,F}, ::Type{Renewable}; nw::Int = nw_id_default(nm)
                     ) where {P<:$P,F<:$F} = _variable_renewable(nm, nw)

        fnct_unit(nm::NetworkModel{P,F}, ::Type{Renewable}; nw::Int = nw_id_default(nm)
                 ) where {P<:$P,F<:$F} = _constraint_renewable(nm, nw)
    end
end

_variable_renewable(::NetworkModel{<:AbstractPowerFlowProblem}, nw::Int) = nothing

function _variable_renewable(nm::NetworkModel{<:AbstractDispatchProblem,<:IVRFormulation}, nw::Int)
    variable_container!(nm, :q_gen; nw)

    for u in ids(nm, Renewable; nw)
        r = unit(nm, u; nw)::Renewable
        variable!(nm, :q_gen, u; nw, start = r.q_set, lower = r.q_min, upper = r.q_max)
    end

    return _variable_curtailment!(nm, Renewable; nw)
end

_variable_renewable(nm::NetworkModel{<:AbstractDispatchProblem,<:LPFFormulation}, nw::Int) =
    _variable_curtailment!(nm, Renewable; nw)

function _constraint_renewable(nm::NetworkModel{<:AbstractPowerFlowProblem,<:IVRFormulation}, nw::Int)
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_power)

    for u in ids(nm, Renewable; nw)
        r = unit(nm, u; nw)::Renewable
        power[u] = fnct_unit_power!(nm, u, r.p_set, r.q_set; nw)
    end

    return nothing
end

function _constraint_renewable(nm::NetworkModel{<:AbstractPowerFlowProblem,<:LPFFormulation}, nw::Int)
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_injection)

    for u in ids(nm, Renewable; nw)
        r = unit(nm, u; nw)::Renewable
        power[u] = fnct_unit_injection!(nm, u, r.p_set; nw)
    end

    return nothing
end

function _constraint_renewable(nm::NetworkModel{<:AbstractDispatchProblem,<:IVRFormulation}, nw::Int)
    isempty(ids(nm, Renewable; nw)) && return nothing

    q_gen = var(nm, :q_gen; nw)
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_power)

    for u in ids(nm, Renewable; nw)
        r = unit(nm, u; nw)::Renewable
        p = r.p_set - _curtailment_volume(nm, r, u; nw)
        power[u] = fnct_unit_power!(nm, u, p, q_gen[u]; nw)
    end

    return nothing
end

function _constraint_renewable(nm::NetworkModel{<:AbstractDispatchProblem,<:LPFFormulation}, nw::Int)
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_injection)

    for u in ids(nm, Renewable; nw)
        r = unit(nm, u; nw)::Renewable
        p = r.p_set - _curtailment_volume(nm, r, u; nw)
        power[u] = fnct_unit_injection!(nm, u, p; nw)
    end

    return nothing
end

"""
    fnct_unit_coupling(nm, T)

A renewable couples no network indices, and has no energy limit to hold a period
to.
"""
fnct_unit_coupling(::NetworkModel{P,F}, ::Type{Renewable}
                  ) where {P<:AbstractDispatchProblem,F<:AbstractFormulationType} = nothing

################################################################################
# Renewable — cost                                                             #
################################################################################

"""
    dispatch_cost(nm, T, u; nw)
    redispatch_cost(nm, T, u; nw)

What renewable `u` pays at network index `nw` for what it curtails,
see `_curtailment_cost`, as a JuMP expression or `0.0`.

The same in both problems: the unit has no cost of generating, and in a
redispatch it has no market schedule to move away from but the output itself,
so every per unit it gives up is the intervention.
"""
dispatch_cost(nm::NetworkModel, ::Type{Renewable}, u::Int; nw::Int) =
    _curtailment_cost(nm, unit(nm, u; nw)::Renewable, u; nw)

redispatch_cost(nm::NetworkModel, ::Type{Renewable}, u::Int; nw::Int) =
    _curtailment_cost(nm, unit(nm, u; nw)::Renewable, u; nw)

"a preventive renewable holds one volume per level across every contingency"
redispatch_controls(::NetworkModel, ::Type{Renewable}) = (:p_curt,)

################################################################################
# Renewable — solution                                                         #
################################################################################

"""
    solution_unit!(sol, nm, T, u, nw)

The output of renewable `u` under `"p_gen"`, and, where the problem gave it a
level, what it curtailed under `"p_curt"` and `"p_curt_1"`, `"p_curt_2"`, ...

In a redispatch the keys of a generator are given too, so a report that reads
the volumes moved off the market schedule reads them off a renewable the same
way: `"p_gen_mkt"` is `p_set`, `"p_gen_up"` is zero and `"p_gen_dn"` is what was
curtailed.
"""
function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel{P,F}, ::Type{Renewable},
                        u::Int, nw::Int) where {P<:AbstractProblemType,F<:AbstractACFormulation}
    _solution_renewable!(sol, nm, u, nw)
    sol["q_gen"] = sol["q_unit"]

    return nothing
end

function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel{P,F}, ::Type{Renewable},
                        u::Int, nw::Int) where {P<:AbstractProblemType,F<:LPFFormulation}
    _solution_renewable!(sol, nm, u, nw)

    return nothing
end

function _solution_renewable!(sol::Dict{String,Any}, nm::NetworkModel, u::Int, nw::Int)
    sol["p_gen"] = sol["p_unit"]
    curtailed    = _solution_curtailment!(sol, nm, u, nw)

    if nm isa NetworkModel{<:RedispatchProblem}
        sol["p_gen_mkt"] = unit(nm, u; nw).p_set
        sol["p_gen_up"]  = 0.0
        sol["p_gen_dn"]  = curtailed === nothing ? 0.0 : curtailed
    end

    return nothing
end
