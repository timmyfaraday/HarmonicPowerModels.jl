################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the limits over the harmonics, data                                 #
# v0.4.0 - their equations                                                     #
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

################################################################################
# Limits — constraints                                                         #
################################################################################

export fnct_limit

"""
    fnct_limit(nm)

Write every limit of the data, see [`limits`](@ref), once for every index `n₁`
of the fundamental, over the indices of [`harmonic_ids`](@ref) that share every
other coordinate of `n₁`. A limit spans the harmonics of one node, edge or
unit, so a problem builder calls this once, outside its loop over network
indices. Each limit type is a method of [`fnct_limit!`](@ref).
"""
function fnct_limit(nm::NetworkModel)
    for n1 in nw_ids(nm)
        fundamental_id(nm, n1) == n1 || continue
        ns = harmonic_ids(nm, n1)
        for lim in limits(nm.data)
            fnct_limit!(nm, lim, n1, ns)
        end
    end

    return nothing
end

"""
    fnct_limit!(nm, limit, n₁, ns)

Write `limit` at the index `n₁` of the fundamental over the indices `ns` of its
harmonics, `n₁` included.
"""
function fnct_limit! end

"the squared magnitude of the voltage of node `i` at `n`, `nothing` where the node is out of service"
function _voltage_sq(nm::NetworkModel, i::Int, n::Int)
    is_active(dimension(nm), network(nm).node[i], n) || return nothing
    vr, vi = var(nm, :v_real, i; nw = n), var(nm, :v_imag, i; nw = n)

    return JuMP.@expression(nm.model, vr^2 + vi^2)
end

"the squared voltages of node `i` at the indices `ns` where it is in service"
_voltages_sq(nm::NetworkModel, i::Int, ns) =
    [v for v in (_voltage_sq(nm, i, n) for n in ns) if v !== nothing]

"""
    fnct_limit!(nm, lim::VoltageRMSLimit, n₁, ns)

```math
\\left(v^{\\text{min}}_{i}\\right)^{2} \\le \\sum_{n} |v_{i,n}|^{2} \\le \\left(v^{\\text{max}}_{i}\\right)^{2}.
```

A lower bound of zero writes no row.
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::VoltageRMSLimit, n1::Int, ns
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    rms = sum(_voltages_sq(nm, lim.node, ns))
    constrain!(nm, :cstr_node_rms, (lim.node, :max),
               JuMP.@build_constraint(rms <= lim.v_max^2); nw = n1)
    lim.v_min > 0 && constrain!(nm, :cstr_node_rms, (lim.node, :min),
                                JuMP.@build_constraint(rms >= lim.v_min^2); nw = n1)

    return nothing
end

"""
    fnct_limit!(nm, lim::VoltageTHDLimit, n₁, ns)

```math
\\sum_{n \\neq n_{1}} |v_{i,n}|^{2} \\le \\left(\\text{THD}^{\\text{max}}_{i}\\right)^{2} |v_{i,n_{1}}|^{2}.
```
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::VoltageTHDLimit, n1::Int, ns
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    v1 = _voltage_sq(nm, lim.node, n1)
    vh = _voltages_sq(nm, lim.node, filter(!=(n1), ns))
    (v1 === nothing || isempty(vh)) && return nothing
    constrain!(nm, :cstr_node_thd, lim.node,
               JuMP.@build_constraint(sum(vh) <= lim.thd_max^2 * v1); nw = n1)

    return nothing
end

"""
    fnct_limit!(nm, lim::VoltageIHDLimit, n₁, ns)

At every index `n` of order `h` that the limit holds,

```math
|v_{i,n}|^{2} \\le \\left(\\text{IHD}^{\\text{max}}_{i,h}\\right)^{2} |v_{i,n_{1}}|^{2}.
```
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::VoltageIHDLimit, n1::Int, ns
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    v1 = _voltage_sq(nm, lim.node, n1)
    v1 === nothing && return nothing
    for n in ns
        h = harmonic_order(nm, n)
        (n == n1 || !haskey(lim.ihd_max, h)) && continue
        vh = _voltage_sq(nm, lim.node, n)
        vh === nothing && continue
        constrain!(nm, :cstr_node_ihd, (lim.node, h),
                   JuMP.@build_constraint(vh <= lim.ihd_max[h]^2 * v1); nw = n1)
    end

    return nothing
end

"the real and imaginary current of a term at `n`, `nothing` where its component is out of service"
function _current(nm::NetworkModel, t::TerminalCurrent, n::Int)
    is_active(dimension(nm), network(nm).edge[t.edge], n) || return nothing
    a = edge_arcs(nm, t.edge; nw = n)[t.terminal]

    return var(nm, :i_term_real, a; nw = n), var(nm, :i_term_imag, a; nw = n)
end

function _current(nm::NetworkModel, t::UnitCurrent, n::Int)
    is_active(dimension(nm), network(nm).unit[t.unit], n) || return nothing

    return var(nm, :i_unit_real, t.unit; nw = n), var(nm, :i_unit_imag, t.unit; nw = n)
end

"""
    fnct_limit!(nm, lim::CurrentRMSLimit, n₁, ns)

With `i_n` the sum of the terms of the limit that are in service at `n`,

```math
\\sum_{n} |i_{n}|^{2} \\le \\left(i^{\\text{max}}\\right)^{2}.
```
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::CurrentRMSLimit, n1::Int, ns
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    sq = Any[]
    for n in ns
        terms = [c for c in (_current(nm, t, n) for t in lim.terms) if c !== nothing]
        isempty(terms) && continue
        ir = sum(first, terms)
        ii = sum(last, terms)
        push!(sq, JuMP.@expression(nm.model, ir^2 + ii^2))
    end
    isempty(sq) && return nothing
    constrain!(nm, :cstr_lim_current_rms, lim.name,
               JuMP.@build_constraint(sum(sq) <= lim.i_max^2); nw = n1)

    return nothing
end
