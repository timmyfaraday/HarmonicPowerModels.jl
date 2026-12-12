################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/node/node.jl                                                      #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

export Node, NodeType, PQ, PV, REF, ISOLATED, reference_nodes
export active_nodal_price, reactive_nodal_price, nodal_prices
export variable_node_voltage
export fnct_node_balance, fnct_node_voltage_reference
export fnct_node_voltage_anchor
export fnct_node_voltage_setpoint, fnct_node_voltage_limit
export solution_node

################################################################################
# Node — data                                                                  #
################################################################################

"""
    NodeType

The role a node plays in a load flow: `PQ` (active and reactive power fixed by
its units), `PV` (voltage magnitude and generator active power fixed), `REF`
(complex voltage fixed, generator power free) or `ISOLATED`.
"""
@enum NodeType PQ = 1 PV = 2 REF = 3 ISOLATED = 4

"""
    Node <: AbstractNode

A node `i ∈ I` of the extended graph, i.e., an electrical busbar.

# Fields
- `id`: the identifier of the node.
- `name`: a human readable label.
- `type`: the [`NodeType`](@ref).
- `v_magn_set`, `v_angl_set`: the voltage magnitude [pu] and angle [rad] setpoint, used by `REF`
  and `PV` nodes and as a solution report reference elsewhere.
- every field but `id`, `name`, `v_base_kv`, `area`, `zone` and `ext` may be given
  as a [`NetworkVector`](@ref) to make it vary over the network index.
- `v_magn_min`, `v_magn_max`: the voltage magnitude limits [pu].
- `v_base_kv`: the voltage base [kV].
- `area`, `zone`: bookkeeping identifiers carried through from the input data.
- `status`: whether the node is in service.
- `ext`: free-form storage; `:v_real_init` and `:v_imag_init` override the flat start.

A node with `v_magn_min` below 0 or above `v_magn_max`, a `v_base_kv` below 0, or a setpoint or
limit that is NaN, is refused: no model can use it. A `v_base_kv` of 0 stands for
unknown, which is what Matpower gives a bus it has no voltage level for.
"""
Base.@kwdef struct Node <: AbstractNode
    id        ::Int
    name      ::String                    = ""
    type      ::NetworkQuantity{NodeType} = PQ
    v_magn_set::NetworkQuantity{Float64}  = 1.0
    v_angl_set::NetworkQuantity{Float64}  = 0.0
    v_magn_min::NetworkQuantity{Float64}  = 0.9
    v_magn_max::NetworkQuantity{Float64}  = 1.1
    v_base_kv ::Float64                   = 1.0
    area      ::Int                       = 1
    zone      ::Int                       = 1
    status    ::NetworkQuantity{Bool}     = true
    ext       ::Dict{Symbol,Any}          = Dict{Symbol,Any}()

    function Node(id, name, type, v_magn_set, v_angl_set, v_magn_min, v_magn_max, v_base_kv, area, zone, status, ext)
        _check_node(id, v_magn_set, v_angl_set, v_magn_min, v_magn_max, v_base_kv)
        return new(id, name, type, v_magn_set, v_angl_set, v_magn_min, v_magn_max, v_base_kv, area, zone, status, ext)
    end
end

function _check_node(id, v_magn_set, v_angl_set, v_magn_min, v_magn_max, v_base_kv)
    all_nw(isfinite, v_magn_set) && all_nw(isfinite, v_angl_set) ||
        throw(ArgumentError("node $id has a voltage setpoint that is not finite"))
    all_nw(>=(0), v_magn_min) ||
        throw(ArgumentError("node $id has a v_magn_min that is negative or NaN"))
    all_nw(<=, v_magn_min, v_magn_max) ||
        throw(ArgumentError("node $id has v_magn_min above v_magn_max, or a v_magn_max that is NaN"))
    isfinite(v_base_kv) && v_base_kv >= 0 ||
        throw(ArgumentError("node $id has a v_base_kv that is negative or not finite, " *
                            "0 stands for unknown"))

    return nothing
end

"sorted identifiers of the in-service reference nodes at network index `nw`"
reference_nodes(nm::NetworkModel; nw::Int = nw_id_default(nm)) =
    [i for i in ids(nm, Node; nw) if node(nm, i; nw).type == REF]

################################################################################
# Node — variables                                                             #
################################################################################

"""
    variable_node_voltage(nm; nw)

The node voltage variables at network index `nw`.

In an [`IVRFormulation`](@ref) the voltage is written in rectangular
coordinates, `:v_real` and `:v_imag`. Whether they are bounded is decided by the problem
type: a load flow has a determinate solution and is left unbounded so that the
solver is not steered away from it, whereas a dispatch problem bounds each
component by the voltage magnitude limit of its node and adds the magnitude
limits themselves in [`fnct_node_voltage_limit`](@ref).
"""
function variable_node_voltage end

variable_node_voltage(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                     ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation} =
    _variable_node_voltage_rectangular(nm, nw, false)

variable_node_voltage(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                     ) where {P<:AbstractDispatchProblem,F<:IVRFormulation} =
    _variable_node_voltage_rectangular(nm, nw, true)

function _variable_node_voltage_rectangular(nm::NetworkModel, nw::Int, bounded::Bool)
    I = ids(nm, Node; nw)

    vr = variables!(nm, :v_real, I; nw,
                    start = i -> get(node(nm, i; nw).ext, :v_real_init, 1.0))
    vi = variables!(nm, :v_imag, I; nw,
                    start = i -> get(node(nm, i; nw).ext, :v_imag_init, 0.0))

    for i in I
        v_magn_max = bounded ? node(nm, i; nw).v_magn_max : nothing
        bound!(vr[i]; lower = bounded ? -v_magn_max : nothing, upper = v_magn_max)
        bound!(vi[i]; lower = bounded ? -v_magn_max : nothing, upper = v_magn_max)
    end

    return nothing
end

################################################################################
# Node — constraints                                                           #
################################################################################

"""
    fnct_node_balance(nm; nw)

Kirchhoff's current law at every in-service node `i ∈ I`,

```math
\\sum_{a \\in A(i)} i_{a} = \\sum_{u \\in U(i)} i_{u},
```

where `A(i)` are the arcs incident to node `i`, `c_a` is the current flowing
from the node into the corresponding edge terminal, and `c_u` is the current
injected into the node by unit `u`.

Every unit — generator, load or shunt — contributes to the same sum through the
shared `:i_unit_real` and `:i_unit_imag` variables, so the balance does not need to know which
kinds of unit exist. This is what makes the extended graph worth having.
"""
function fnct_node_balance(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                ) where {P<:AbstractProblemType,F<:IVRFormulation}
    i_term_real, i_term_imag = var(nm, :i_term_real; nw), var(nm, :i_term_imag; nw)
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)

    balance = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_balance)

    for i in ids(nm, Node; nw)
        A, U = node_arcs(nm, i; nw), node_units(nm, i; nw)

        balance[i] = (
            constrain!(nm, :cstr_node_balance, (i, :real), JuMP.@build_constraint(
                sum(i_term_real[a] for a in A; init = 0.0) == sum(i_unit_real[u] for u in U; init = 0.0)); nw),
            constrain!(nm, :cstr_node_balance, (i, :imag), JuMP.@build_constraint(
                sum(i_term_imag[a] for a in A; init = 0.0) == sum(i_unit_imag[u] for u in U; init = 0.0)); nw))
    end

    return nothing
end

"""
    fnct_node_voltage_reference(nm; nw)

Anchor the voltage at every reference node.

A load flow fixes the complex voltage outright, `v_i = v^{\\text{m}}_i
\\angle v^{\\text{a}}_i`, since the reference generator absorbs the mismatch. A
dispatch problem fixes the angle only, leaving the magnitude free within its
limits.

An island that has a source but no reference node is anchored as well, see
[`fnct_node_voltage_anchor`](@ref).
"""
function fnct_node_voltage_reference end

function fnct_node_voltage_reference(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                          ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation}
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    reference = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_reference)
    for i in reference_nodes(nm; nw)
        nd = node(nm, i; nw)
        reference[i] = (
            constrain!(nm, :cstr_node_voltage_reference, (i, :real),
                       JuMP.@build_constraint(v_real[i] == nd.v_magn_set * cos(nd.v_angl_set)); nw),
            constrain!(nm, :cstr_node_voltage_reference, (i, :imag),
                       JuMP.@build_constraint(v_imag[i] == nd.v_magn_set * sin(nd.v_angl_set)); nw))
    end

    fnct_node_voltage_anchor(nm; nw)

    return nothing
end

function fnct_node_voltage_reference(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                          ) where {P<:AbstractDispatchProblem,F<:IVRFormulation}
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    reference = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_reference)
    for i in reference_nodes(nm; nw)
        v_angl_set = node(nm, i; nw).v_angl_set
        reference[i] = (
            constrain!(nm, :cstr_node_voltage_reference, (i, :angl),
                       JuMP.@build_constraint(sin(v_angl_set) * v_real[i] - cos(v_angl_set) * v_imag[i] == 0.0); nw),
            constrain!(nm, :cstr_node_voltage_reference, (i, :side),
                       JuMP.@build_constraint(cos(v_angl_set) * v_real[i] + sin(v_angl_set) * v_imag[i] >= 0.0); nw))
    end

    fnct_node_voltage_anchor(nm; nw)

    return nothing
end

"""
    fnct_node_voltage_setpoint(nm; nw)

Fix the voltage magnitude of every `PV` node, `(v^{\\text{r}}_i)^2 +
(v^{\\text{i}}_i)^2 = (v^{\\text{m}}_i)^2`. Only a load flow has such a
setpoint; a dispatch problem lets the magnitude float within its limits.
"""
function fnct_node_voltage_setpoint(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                         ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation}
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    setpoint = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_setpoint)
    for i in ids(nm, Node; nw)
        nd = node(nm, i; nw)
        nd.type == PV || continue
        setpoint[i] = constrain!(nm, :cstr_node_voltage_setpoint, i,
                       JuMP.@build_constraint(v_real[i]^2 + v_imag[i]^2 == nd.v_magn_set^2); nw)
    end

    return nothing
end

"""
    fnct_node_voltage_limit(nm; nw)

Bound the voltage magnitude of every node between `v_magn_min` and `v_magn_max`.
"""
function fnct_node_voltage_limit(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                       ) where {P<:AbstractDispatchProblem,F<:IVRFormulation}
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    limits = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_limit)
    for i in ids(nm, Node; nw)
        nd = node(nm, i; nw)
        limits[i] = (
            constrain!(nm, :cstr_node_voltage_limit, (i, :min),
                       JuMP.@build_constraint(v_real[i]^2 + v_imag[i]^2 >= nd.v_magn_min^2); nw),
            constrain!(nm, :cstr_node_voltage_limit, (i, :max),
                       JuMP.@build_constraint(v_real[i]^2 + v_imag[i]^2 <= nd.v_magn_max^2); nw))
    end

    return nothing
end

################################################################################
# Node — the linearized formulation                                            #
################################################################################

"""
    variable_node_voltage(nm; nw)

Under a [`LPFFormulation`](@ref) the voltage magnitude is one by assumption, so
the only voltage variable a node has is its angle.

The angle is left unbounded whatever the problem: there is no magnitude to
limit, and the angle differences that matter are bounded on the edges that span
them.
"""
function variable_node_voltage(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                              ) where {P<:AbstractProblemType,F<:LPFFormulation}
    I = ids(nm, Node; nw)

    variables!(nm, :v_angl, I; nw,
               start = i -> get(node(nm, i; nw).ext, :v_angl_init, 0.0))

    return nothing
end

"""
    fnct_node_balance(nm; nw)

Active power balance at every in-service node,

```math
\\sum_{a \\in A(i)} p_{a} = \\sum_{u \\in U(i)} p_{u} .
```

The same statement as in the current based formulation, in active power alone:
the arcs incident to a node against the units connected to it, with neither side
needing to know what the other contains.
"""
function fnct_node_balance(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                ) where {P<:AbstractProblemType,F<:LPFFormulation}
    p_term, p_unit = var(nm, :p_term; nw), var(nm, :p_unit; nw)

    balance = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_balance)
    for i in ids(nm, Node; nw)
        A, U = node_arcs(nm, i; nw), node_units(nm, i; nw)

        balance[i] = constrain!(nm, :cstr_node_balance, i, JuMP.@build_constraint(
            sum(p_term[a] for a in A; init = 0.0) == sum(p_unit[u] for u in U; init = 0.0)); nw)
    end

    return nothing
end

"""
    fnct_node_voltage_reference(nm; nw)

Fix the angle of every reference node, `v^{\\text{a}}_{i} = v^{\\text{a,set}}_{i}`.

Unlike the current based formulation this does not depend on the problem: the
angle is the only thing a reference node has to give, so a power flow and a
dispatch problem anchor it the same way.
"""
function fnct_node_voltage_reference(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                          ) where {P<:AbstractProblemType,F<:LPFFormulation}
    v_angl = var(nm, :v_angl; nw)

    reference = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_reference)
    for i in reference_nodes(nm; nw)
        reference[i] = constrain!(nm, :cstr_node_voltage_reference, i,
            JuMP.@build_constraint(v_angl[i] == node(nm, i; nw).v_angl_set); nw)
    end

    fnct_node_voltage_anchor(nm; nw)

    return nothing
end

"""
    fnct_node_voltage_anchor(nm; nw)

Fix the angle of the lowest node of every island that has a source but no
reference node, see [`islands`](@ref).

Such an island has no angle of its own to be measured against. Every angle in it
can move by the same amount without changing a flow or a balance, and in a
current based formulation so can the phase of every voltage, which leaves the
solver a direction to wander along. Pinning one node removes that direction and
moves nothing else. An island that has a reference node is left to it, and an
island without a source is refused when the model is instantiated.

The angle is set to zero: only differences matter inside the island.
"""
function fnct_node_voltage_anchor end

function fnct_node_voltage_anchor(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                       ) where {P<:AbstractProblemType,F<:IVRFormulation}
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    anchor = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_anchor)
    for i in anchor_nodes(nm; nw)
        anchor[i] = (
            constrain!(nm, :cstr_node_voltage_anchor, (i, :angl),
                       JuMP.@build_constraint(v_imag[i] == 0.0); nw),
            constrain!(nm, :cstr_node_voltage_anchor, (i, :side),
                       JuMP.@build_constraint(v_real[i] >= 0.0); nw))
    end

    return nothing
end

function fnct_node_voltage_anchor(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                       ) where {P<:AbstractProblemType,F<:LPFFormulation}
    v_angl = var(nm, :v_angl; nw)

    anchor = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_anchor)
    for i in anchor_nodes(nm; nw)
        anchor[i] = constrain!(nm, :cstr_node_voltage_anchor, i,
            JuMP.@build_constraint(v_angl[i] == 0.0); nw)
    end

    return nothing
end

"""
    fnct_node_voltage_setpoint(nm; nw)
    fnct_node_voltage_limit(nm; nw)

Nothing to do: a linearized formulation has no voltage magnitude to hold at a
setpoint or between limits. The methods exist so that a problem builder can call
them without asking which formulation it is building.
"""
fnct_node_voltage_setpoint(::NetworkModel{P,F}; nw::Int = 0
                                ) where {P<:AbstractPowerFlowProblem,F<:LPFFormulation} = nothing

fnct_node_voltage_limit(::NetworkModel{P,F}; nw::Int = 0
                              ) where {P<:AbstractDispatchProblem,F<:LPFFormulation} = nothing

################################################################################
# Node — the price of a node                                                   #
################################################################################

"""
    active_nodal_price(nm, i; nw)

The marginal cost of one more per unit **withdrawn** at node `i` at network
index `nw` [currency/pu/h], or `nothing` where the solve provided no duals.

This is the nodal price — the locational marginal price of an
[`OptimalPowerFlowProblem`](@ref), and under a [`RedispatchProblem`](@ref) the
marginal cost of relieving one more per unit of withdrawal with the measures
that problem is allowed to take. Both are the same question asked of a different
objective, which is why this reads the objective's dual rather than knowing
anything about either.

# The sign

[`fnct_node_balance`](@ref) is written as *what leaves the node equals
what its units inject into it*, so raising the right hand side of that row by one
is one more per unit **injected** at the node — and an extra per unit injected
*lowers* the cost by the price of the node. The dual the solver reports is
therefore the negative of the price an operator means, and the negation is here
rather than left to the caller.

# Where the balance is in current

Under an [`IVRFormulation`](@ref) the balance is Kirchhoff's current law, so its
two duals price a per unit of **current** rather than of energy — see
[`nodal_prices`](@ref) for how the active and reactive price are recovered from
them. `active_nodal_price` returns the active one either way, so it means the same thing
in both formulations, and [`reactive_nodal_price`](@ref) returns the other half, which
a linearized formulation cannot produce at all.

# When there is none

`nothing` where [`JuMP.has_duals`](https://jump.dev/JuMP.jl/stable/api/JuMP/#JuMP.has_duals)
is false: a model that has not been solved, a solve that failed, or a problem
whose relaxation is not what was solved — a mixed integer program has no duals
at all, and returning a number there would be inventing one. `dual_status` in
the result of [`build_solution`](@ref) says which case a result is in.

Note that a [`LoadFlowProblem`](@ref) has a zero objective, so every price in one
is zero. That is correct and says only that nothing was being minimized.
"""
function active_nodal_price end

function active_nodal_price(nm::NetworkModel{P,F}, i::Int; nw::Int = nw_id_default(nm)
                           ) where {P,F<:LPFFormulation}
    JuMP.has_duals(nm.model) || return nothing

    balance = get(con(nm; nw), :cstr_node_balance, nothing)
    (balance === nothing || !haskey(balance, i)) && return nothing

    return _balance_price(balance[i])
end

function active_nodal_price(nm::NetworkModel{P,F}, i::Int; nw::Int = nw_id_default(nm)
                           ) where {P,F<:IVRFormulation}
    λ = nodal_prices(nm, i; nw)

    return λ === nothing ? nothing : first(λ)
end

function active_nodal_price(::NetworkModel{P,F}, ::Int; nw::Int = 0) where {P,F}
    error("`active_nodal_price` is not defined for formulation `$F`; it needs a node " *
          "balance whose duals resolve into a price for active power, and `$F` writes none.")
end

"""
    reactive_nodal_price(nm, i; nw)

The marginal cost of one more per unit of **reactive** power withdrawn at node
`i` at network index `nw`, or `nothing` where the solve provided no duals.

The other half of [`nodal_prices`](@ref), and something only a formulation
that carries reactive power has: a [`LPFFormulation`](@ref) drops it, so there is
nothing there to price and asking says so rather than answering zero.
"""
function reactive_nodal_price end

function reactive_nodal_price(nm::NetworkModel{P,F}, i::Int; nw::Int = nw_id_default(nm)
                             ) where {P,F<:IVRFormulation}
    λ = nodal_prices(nm, i; nw)

    return λ === nothing ? nothing : last(λ)
end

reactive_nodal_price(::NetworkModel{P,F}, ::Int; nw::Int = 0
                    ) where {P,F<:AbstractLinearizedFormulation} =
    error("reactive power plays no part in a linearized formulation, so a node has no " *
          "reactive price in one; `active_nodal_price` gives the one it does have.")

reactive_nodal_price(::NetworkModel{P,F}, ::Int; nw::Int = 0) where {P,F} =
    error("`reactive_nodal_price` is not defined for formulation `$F`; it needs a node " *
          "balance in which reactive power appears.")

"""
    nodal_prices(nm, i; nw)

Both prices of node `i` as the pair `(active, reactive)`, recovered from the two duals
of the current balance, or `nothing` where they cannot be.

The balance of an [`IVRFormulation`](@ref) is in current, so what its rows price
is a per unit of real and of imaginary **current**. Those are not nodal prices
and are one rotation away from being them. A unit injecting a current
``i^{\\text{r}} + j i^{\\text{i}}`` at a node holding
``v^{\\text{r}} + j v^{\\text{i}}`` injects

```math
p = v^{\\text{r}} i^{\\text{r}} + v^{\\text{i}} i^{\\text{i}},
\\qquad
q = v^{\\text{i}} i^{\\text{r}} - v^{\\text{r}} i^{\\text{i}},
```

see [`fnct_unit_power!`](@ref), so the two current prices are the two power
prices projected onto the current axes,

```math
\\lambda^{\\text{r}} = v^{\\text{r}} \\lambda^{\\text{p}} + v^{\\text{i}} \\lambda^{\\text{q}},
\\qquad
\\lambda^{\\text{i}} = v^{\\text{i}} \\lambda^{\\text{p}} - v^{\\text{r}} \\lambda^{\\text{q}} ,
```

and inverting that rotation gives both back:

```math
\\lambda^{\\text{p}} = \\frac{v^{\\text{r}} \\lambda^{\\text{r}}
                        + v^{\\text{i}} \\lambda^{\\text{i}}}{|v|^{2}},
\\qquad
\\lambda^{\\text{q}} = \\frac{v^{\\text{i}} \\lambda^{\\text{r}}
                        - v^{\\text{r}} \\lambda^{\\text{i}}}{|v|^{2}} .
```

Reading ``\\lambda^{\\text{r}}`` as the nodal price is the mistake this exists to
prevent, and it is a plausible looking one: it is the price scaled by
``v^{\\text{r}}`` with a bleed of the reactive price, so at a magnitude near one
it lands near the right answer without being it.

It needs the solved **voltage** as well as the duals, so it is `nothing` wherever
either is missing, and at a node whose voltage solved to zero, where the rotation
has nothing to rotate about.
"""
function nodal_prices(nm::NetworkModel{P,F}, i::Int; nw::Int = nw_id_default(nm)
                     ) where {P,F<:IVRFormulation}
    (JuMP.has_duals(nm.model) && JuMP.has_values(nm.model)) || return nothing

    balance = get(con(nm; nw), :cstr_node_balance, nothing)
    (balance === nothing || !haskey(balance, i)) && return nothing
    real, imag = balance[i]

    return _rotate_price(_balance_price(real), _balance_price(imag),
                         JuMP.value(var(nm, :v_real, i; nw)), JuMP.value(var(nm, :v_imag, i; nw)))
end

nodal_prices(::NetworkModel{P,F}, ::Int; nw::Int = 0
            ) where {P,F<:AbstractLinearizedFormulation} =
    error("a linearized formulation carries no reactive power, so a node has only the " *
          "one price in one; `active_nodal_price` gives it.")

nodal_prices(::NetworkModel{P,F}, ::Int; nw::Int = 0) where {P,F} =
    error("`nodal_prices` is not defined for formulation `$F`; it needs a node balance " *
          "in which both active and reactive power appear.")

"""
    _balance_price(ref)

The price a node balance row carries, which is minus the dual reported for it.

One place for the sign, so that [`active_nodal_price`](@ref) and
[`solution_node`](@ref) cannot drift apart on it.
"""
_balance_price(ref) = -JuMP.dual(ref)

"""
    _rotate_price(lr, li, vr, vi)

The active and reactive price behind the real and imaginary current prices `lr`
and `li` at a node holding the voltage `vr + j vi`, or `nothing` where that
voltage is zero.

One place for the rotation, so that [`nodal_prices`](@ref) and
[`solution_node`](@ref) cannot drift apart on it.
"""
function _rotate_price(lr, li, vr, vi)
    vm2 = vr^2 + vi^2
    iszero(vm2) && return nothing

    return ((vr * lr + vi * li) / vm2, (vi * lr - vr * li) / vm2)
end

################################################################################
# Node — solution                                                              #
################################################################################

"the node part of the solution at network index `nw`, of the nodes `only` asks for: `true` for all, `false` for none, or a `Set` of identifiers"
function solution_node(nm::NetworkModel{P,F}, nw::Int; only::Union{Bool,Set{Int}} = true
                      ) where {P<:AbstractProblemType,F<:IVRFormulation}
    sol   = Dict{String,Any}()
    only === false && return sol
    balance = get(con(nm; nw), :cstr_node_balance, nothing)
    duals   = JuMP.has_duals(nm.model) && balance !== nothing

    is = _asked(ids(nm, Node; nw), only)
    isempty(is) && return sol
    sizehint!(sol, length(is))
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    for i in is
        vr = JuMP.value(v_real[i])
        vi = JuMP.value(v_imag[i])
        entry = Dict{String,Any}()
        entry["v_real"] = vr
        entry["v_imag"] = vi
        entry["v_magn"] = hypot(vr, vi)
        entry["v_angl"] = atan(vi, vr)
        sol[string(i)] = entry

        # the balance is in current here, so `dual_node_balance_real` and `dual_node_balance_imag` price
        # a per unit of current; `dual_node_balance_p` and `dual_node_balance_q` are the power prices
        # behind them, see `nodal_prices`
        duals && haskey(balance, i) || continue
        real, imag = balance[i]
        lr, li = _balance_price(real), _balance_price(imag)
        entry["dual_node_balance_real"] = lr
        entry["dual_node_balance_imag"] = li

        λ = _rotate_price(lr, li, vr, vi)
        λ === nothing && continue
        entry["dual_node_balance_p"]   = first(λ)
        entry["dual_node_balance_q"] = last(λ)
    end

    return sol
end

"the node part of the solution under a linearized formulation"
function solution_node(nm::NetworkModel{P,F}, nw::Int; only::Union{Bool,Set{Int}} = true
                      ) where {P<:AbstractProblemType,F<:LPFFormulation}
    sol     = Dict{String,Any}()
    only === false && return sol
    balance = get(con(nm; nw), :cstr_node_balance, nothing)
    duals   = JuMP.has_duals(nm.model) && balance !== nothing

    is = _asked(ids(nm, Node; nw), only)
    isempty(is) && return sol
    sizehint!(sol, length(is))
    v_angl = var(nm, :v_angl; nw)

    for i in is
        entry = Dict{String,Any}()
        entry["v_angl"] = JuMP.value(v_angl[i])
        entry["v_magn"] = 1.0
        sol[string(i)] = entry

        duals && haskey(balance, i) || continue
        entry["dual_node_balance_p"] = _balance_price(balance[i])
    end

    return sol
end
