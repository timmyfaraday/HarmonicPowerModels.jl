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
# v0.4.0 - the fundamental as data                                             #
# v0.4.0 - one sum of squares per limit, deterministic or a chance constraint  #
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

export fnct_limit, limit_ids

"""
    fnct_limit(nm)

Write every limit of the data, see [`limits`](@ref), once for every group of
network indices one limit spans, see [`limit_ids`](@ref). A limit spans the
harmonics of one node, edge or unit, so a problem builder calls this once,
outside its loop over network indices. The rows are registered at the first
index of the group.

The fundamental of a group is an index of the model, as in a power flow, or
data, the [`FundamentalPoint`](@ref) of a hosting capacity problem, which
decides the harmonics only. Every limit is one sum of squares over the
harmonics against a bound that holds the fundamental, see `_limit_sum_sq!`:
a quadratic constraint where the fundamental is a decision, a convex one, a
cone, where it is data, and a chance constraint where the harmonics are random.
Each limit type is a method of [`fnct_limit!`](@ref).
"""
function fnct_limit(nm::NetworkModel)
    for n in nw_ids(nm)
        ns = limit_ids(nm, n)
        first(ns) == n || continue
        fund = _fundamental(nm, ns)
        hs   = filter(m -> !is_fundamental(nm, m), ns)
        for lim in limits(nm.data)
            fnct_limit!(nm, lim, fund, hs; nw = n)
        end
    end

    return nothing
end

"""
    limit_ids(dim, n)

The network indices one limit spans from `n`: those that share every coordinate
of `n` but the harmonic one, and the `:pce` one where the harmonics are random,
see [`StochasticHostingCapacityProblem`](@ref).
"""
function limit_ids(dim::Dimension, n::Int)
    spans = Dict(name => 1:dim_length(dim, name) for name in (:harmonic, :pce) if has_dim(dim, name))

    return similar_ids(dim, n; spans...)
end

limit_ids(nm::NetworkModel, n::Int) = limit_ids(dimension(nm), n)

"the fundamental of the indices `ns`: its index where the model holds it, its point otherwise"
function _fundamental(nm::NetworkModel, ns)
    k = findfirst(n -> is_fundamental(nm, n), ns)

    return k === nothing ? fundamental_point(nm) : ns[k]
end

"""
    _limit_sum_sq!(nm, name, key, xs, rhs; nw)

Write that the sum of the squared magnitudes of `xs` is at most `rhs`, and
register the row as `name`, `key` at `nw`. `xs` holds a pair `n => (r, i)` per
network index `n`, with `r` and `i` the real and imaginary part of the quantity
there, and `rhs` holds what the fundamental leaves, data or a decision.

The method is the problem's: a deterministic problem writes the sum as it is,

```math
\\sum_{n} \\left(r_{n}^{2} + i_{n}^{2}\\right) \\le \\text{rhs},
```

a stochastic one a chance constraint on it, see
[`StochasticHostingCapacityProblem`](@ref).

Both sides are divided by a positive `rhs` that is data, as the limits of one
network can lie orders of magnitude apart, e.g., the current limits of a line
without a rating and of a small transformer, on which a conic solver stalls.
"""
function _limit_sum_sq!(nm::NetworkModel, name::Symbol, key, xs, rhs; nw::Int)
    s = rhs isa Real && rhs > 0 ? 1 / rhs : 1.0
    constrain!(nm, name, key, JuMP.@build_constraint(s * _sum_sq(nm, xs) <= s * rhs); nw)

    return nothing
end

"the sum of the squared magnitudes of `xs`, pairs `n => (r, i)`"
_sum_sq(nm::NetworkModel, xs) =
    JuMP.@expression(nm.model, sum((r^2 + i^2 for (_, (r, i)) in xs); init = 0.0))

"""
    fnct_limit!(nm, limit, fund, hs; nw)

Write `limit` over the indices `hs` of the harmonics, with `fund` the
fundamental, an index of the model or a [`FundamentalPoint`](@ref), and
register its rows at `nw`.
"""
function fnct_limit! end

"the real and imaginary voltage of node `i` at `n`, `nothing` where the node is out of service"
function _voltage(nm::NetworkModel, i::Int, n::Int)
    is_active(dimension(nm), network(nm).node[i], n) || return nothing

    return var(nm, :v_real, i; nw = n), var(nm, :v_imag, i; nw = n)
end

"the voltages of node `i` at the indices `ns` where it is in service, pairs `n => (r, i)`"
_voltages(nm::NetworkModel, i::Int, ns) =
    [n => v for (n, v) in ((n, _voltage(nm, i, n)) for n in ns) if v !== nothing]

"the squared magnitude of a pair of a real and an imaginary part, `nothing` for `nothing`"
_sq(nm::NetworkModel, (r, i)) = JuMP.@expression(nm.model, r^2 + i^2)
_sq(nm::NetworkModel, ::Nothing) = nothing

"the squared voltage of node `i` at the fundamental, a decision at an index or data at a point"
_voltage_sq(nm::NetworkModel, i::Int, n::Int) = _sq(nm, _voltage(nm, i, n))
_voltage_sq(::NetworkModel, i::Int, fp::FundamentalPoint) =
    haskey(fp.v, i) ? abs2(fp.v[i]) : nothing

"whether a fundamental quantity is a decision of the model rather than data or absent"
_decided(x) = x isa JuMP.AbstractJuMPScalar

"""
    _exceeds(x, bound, what)

Warn where the fundamental point alone takes a quantity past its bound, which
leaves the harmonics no room. A decision is never warned about.
"""
_exceeds(x::Real, bound::Real, what) =
    x > bound * (1 + 1e-9) && @warn "the fundamental point takes $what past its limit, " *
                                    "the harmonics have no room left there" maxlog = 10
_exceeds(x, bound, what) = nothing

"""
    fnct_limit!(nm, lim::VoltageRMSLimit, fund, hs; nw)

```math
\\left(v^{\\text{min}}_{i}\\right)^{2} \\le |v_{i,1}|^{2} + \\sum_{n} |v_{i,n}|^{2} \\le \\left(v^{\\text{max}}_{i}\\right)^{2}.
```

A lower bound of zero writes no row, nor does a lower bound where the
fundamental is data: the harmonics only add to the root mean square, so the row
holds where the point holds it and cannot be written as a convex constraint.
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::VoltageRMSLimit, fund, hs; nw::Int
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    v1 = _voltage_sq(nm, lim.node, fund)
    vh = _voltages(nm, lim.node, hs)
    _exceeds(v1, lim.v_max^2, "the voltage of node $(lim.node)")
    isempty(vh) && !_decided(v1) && return nothing

    _limit_sum_sq!(nm, :cstr_node_rms, (lim.node, :max), vh, lim.v_max^2 - something(v1, 0.0); nw)
    lim.v_min > 0 && _decided(v1) &&
        constrain!(nm, :cstr_node_rms, (lim.node, :min),
                   JuMP.@build_constraint(_sum_sq(nm, vh) + v1 >= lim.v_min^2); nw)

    return nothing
end

"""
    fnct_limit!(nm, lim::VoltageTHDLimit, fund, hs; nw)

```math
\\sum_{n} |v_{i,n}|^{2} \\le \\left(\\text{THD}^{\\text{max}}_{i}\\right)^{2} |v_{i,1}|^{2}.
```
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::VoltageTHDLimit, fund, hs; nw::Int
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    v1 = _voltage_sq(nm, lim.node, fund)
    vh = _voltages(nm, lim.node, hs)
    (v1 === nothing || isempty(vh)) && return nothing
    _limit_sum_sq!(nm, :cstr_node_thd, lim.node, vh, lim.thd_max^2 * v1; nw)

    return nothing
end

"""
    fnct_limit!(nm, lim::VoltageIHDLimit, fund, hs; nw)

For every order `h` that the limit holds, over the indices `n` of that order,

```math
\\sum_{n : h_{n} = h} |v_{i,n}|^{2} \\le \\left(\\text{IHD}^{\\text{max}}_{i,h}\\right)^{2} |v_{i,1}|^{2},
```

one index per order in a deterministic problem, one per coefficient of the
expansion in a stochastic one.
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::VoltageIHDLimit, fund, hs; nw::Int
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    v1 = _voltage_sq(nm, lim.node, fund)
    v1 === nothing && return nothing
    for h in sort!(unique(harmonic_order(nm, n) for n in hs))
        haskey(lim.ihd_max, h) || continue
        vh = _voltages(nm, lim.node, filter(n -> harmonic_order(nm, n) == h, hs))
        isempty(vh) && continue
        _limit_sum_sq!(nm, :cstr_node_ihd, (lim.node, h), vh, lim.ihd_max[h]^2 * v1; nw)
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

"the current of a term at a fundamental point, zero where its component is out of service"
_current(fp::FundamentalPoint, t::TerminalCurrent) = get(fp.i_term, (t.edge, t.terminal), 0.0im)
_current(fp::FundamentalPoint, t::UnitCurrent)     = get(fp.i_unit, t.unit, 0.0im)

"the current of a limit at `n`, the sum of its terms in service there, or `nothing`"
function _current(nm::NetworkModel, lim::CurrentRMSLimit, n::Int)
    terms = [c for c in (_current(nm, t, n) for t in lim.terms) if c !== nothing]
    isempty(terms) && return nothing

    return sum(first, terms), sum(last, terms)
end

"the currents of a limit at the indices `ns` where any of its terms is in service, pairs `n => (r, i)`"
_currents(nm::NetworkModel, lim::CurrentRMSLimit, ns) =
    [n => c for (n, c) in ((n, _current(nm, lim, n)) for n in ns) if c !== nothing]

"the squared current of a limit at the fundamental, a decision at an index or data at a point"
_current_sq(nm::NetworkModel, lim::CurrentRMSLimit, n::Int) = _sq(nm, _current(nm, lim, n))
_current_sq(::NetworkModel, lim::CurrentRMSLimit, fp::FundamentalPoint) =
    abs2(sum(t -> _current(fp, t), lim.terms))

"""
    fnct_limit!(nm, lim::CurrentRMSLimit, fund, hs; nw)

With `i_n` the sum of the terms of the limit that are in service at `n`,

```math
|i_{1}|^{2} + \\sum_{n} |i_{n}|^{2} \\le \\left(i^{\\text{max}}\\right)^{2}.
```
"""
function fnct_limit!(nm::NetworkModel{P,F}, lim::CurrentRMSLimit, fund, hs; nw::Int
                    ) where {P<:AbstractProblemType,F<:IVRFormulation}
    i1 = _current_sq(nm, lim, fund)
    ih = _currents(nm, lim, hs)
    _exceeds(i1, lim.i_max^2, "the current of $(lim.name)")
    isempty(ih) && !_decided(i1) && return nothing

    _limit_sum_sq!(nm, :cstr_lim_current_rms, lim.name, ih, lim.i_max^2 - something(i1, 0.0); nw)

    return nothing
end
