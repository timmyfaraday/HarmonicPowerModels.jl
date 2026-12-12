################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/curtailment.jl                                               #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

# What the units that curtail have in common. A unit that takes a time series,
# the output of a [`Renewable`](@ref) or the demand of a [`FixedLoad`](@ref),
# has one action, which is to give some of it up, and gives it up at levels: the
# first `p_curt_max[1]` per unit at `c_curt[1]`, the next `p_curt_max[2]` at
# `c_curt[2]`, and so on. That is a convex piecewise linear cost with a limit per
# piece, and what a bid curve, a contract that releases demand in blocks, and a
# penalty that steepens with the volume all come to.
#
# This file holds what does not depend on which side of the node balance the unit
# is on: the checks of the three fields, the volume variables with their bounds,
# the cost, and the solution. The sign, and what a unit does with the volume it
# does not curtail, belongs to the unit.

################################################################################
# Curtailment — the fields                                                     #
################################################################################

"""
    _check_curtailment(label, p_set, c_curt, p_curt_max)

Refuse prices and limits no model can use: a price that is negative or not
finite, prices that fall, a number of levels that changes over the network
index, a limit that is not one per price, negative or NaN, or finite and above
the time series it is taken from.

The prices come cheap to dear because the model takes them as a convex cost and
fills the cheap level first; a list that falls would be read by the solver as
what it is not, a dear level that is used before a cheap one. A limit that is
`Inf` is not compared: it says the level is what the time series leaves, which
is what `_curtailment_cap` resolves it to. The number of levels is one
number for the unit because a variable that exists at one network index and not
at another is the shape of the model, see [`structure_gates`](@ref).
"""
function _check_curtailment(label::AbstractString, p_set, c_curt, p_curt_max)
    all_nw(c -> all(x -> isfinite(x) && x >= 0, c), c_curt) ||
        throw(ArgumentError("$label has a curtailment price that is negative or not finite"))
    all_nw(issorted, c_curt) ||
        throw(ArgumentError("$label has curtailment prices that fall; the levels come cheap to dear"))
    c_curt isa NetworkVector && !allequal(length(c) for c in c_curt.data) &&
        throw(ArgumentError("$label has a number of curtailment levels that changes over the network index"))
    all_nw((c, m) -> length(m) == length(c), c_curt, p_curt_max) ||
        throw(ArgumentError("$label needs one `p_curt_max` per entry of `c_curt`"))
    all_nw(m -> all(x -> !isnan(x) && x >= 0, m), p_curt_max) ||
        throw(ArgumentError("$label has a `p_curt_max` that is negative or NaN"))
    all_nw((m, p) -> all(x -> isinf(x) || x <= p, m), p_curt_max, p_set) ||
        throw(ArgumentError("$label has a `p_curt_max` above its `p_set`, which is all there is to curtail"))

    return nothing
end

"whether a unit has a level at all, at any network index"
_has_levels(c_curt::AbstractVector) = !isempty(c_curt)
_has_levels(c_curt::NetworkVector)  = any(!isempty, c_curt.data)

"""
    _curtailment_limits(c_curt, p_curt_max)

`p_curt_max`, or one `Inf` per level of `c_curt` where none was given.

A level with no limit of its own is limited by the time series itself, which
is the same for every level and says nothing, so it need not be written out.
"""
_curtailment_limits(c::AbstractVector, m::AbstractVector) = isempty(m) ? fill(Inf, length(c)) : m
_curtailment_limits(c::NetworkVector, m::AbstractVector) =
    NetworkVector([_curtailment_limits(x, m) for x in c.data])
_curtailment_limits(c::AbstractVector, m::NetworkVector) =
    NetworkVector([_curtailment_limits(c, x) for x in m.data])
function _curtailment_limits(c::NetworkVector, m::NetworkVector)
    length(c) == length(m) ||
        throw(ArgumentError("`c_curt` and `p_curt_max` have unequal lengths over the network index"))

    return NetworkVector([_curtailment_limits(x, y) for (x, y) in zip(c.data, m.data)])
end

"""
    _curtailment_cap(p_curt_max, p_set)

The most one level may curtail at a network index, `min(p_curt_max, p_set)`.

A limit of `Inf` follows the time series, so that a level without a limit of its
own is bounded by what there is to take at each network index and never by
infinity. The cap is resolved where it is read and never stored, so a time
series that changes does not leave a limit behind that no longer fits it.
"""
_curtailment_cap(p_curt_max::Real, p_set::Real) = min(p_curt_max, p_set)

"""
    _dearest_level(c_curt, p_curt_max, p_set)

The price of the dearest level a unit can reach at any network index, or `0.0`
where it can reach none. The arguments are the fields of the unit, as they are
stored.

A level is reached only where the levels before it cannot take all of `p_set`:
prices ascend, so the cheap levels fill first, and a first level with no limit
of its own takes the whole series and leaves the dearer ones idle. It is the
lowest price the node can be pushed to by this unit, which is what a storage unit
that may burn energy is warned against.
"""
function _dearest_level(c_curt, p_curt_max, p_set)
    at(x, k) = x isa NetworkVector ? x.data[k] : x
    n        = maximum((length(x) for x in (c_curt, p_curt_max, p_set) if x isa NetworkVector); init = 1)

    dearest = 0.0
    for k in 1:n
        c, m, p = at(c_curt, k), at(p_curt_max, k), at(p_set, k)
        room    = 0.0
        for l in eachindex(c)
            room < p || break
            dearest = max(dearest, c[l])
            room   += min(m[l], p)
        end
    end

    return dearest
end

################################################################################
# Curtailment — variables and constraints                                      #
################################################################################

"""
    _variable_curtailment!(nm, T; nw)

The volume each in-service unit of type `T` curtails, one variable per level and
unit, keyed by `(u, l)`.

Each is non-negative and bounded by `_curtailment_cap`, so a volume is
never free; a unit with more than one level also gets a row, see
`_constrain_curtailment!`. Nothing is created where no unit of the type
has a level, which is what leaves a load flow, and a unit that was given no
price, with nothing to decide.
"""
function _variable_curtailment!(nm::NetworkModel, ::Type{T}; nw::Int) where {T<:AbstractUnit}
    us = [u for u in ids(nm, T; nw) if !isempty(unit(nm, u; nw).c_curt)]
    isempty(us) && return nothing

    variable_container!(nm, :p_curt; nw, idtype = Tuple{Int,Int})

    for u in us
        x = unit(nm, u; nw)::T
        for l in eachindex(x.c_curt)
            variable!(nm, :p_curt, (u, l); nw, start = 0.0, lower = 0.0,
                      upper = _curtailment_cap(x.p_curt_max[l], x.p_set))
        end
    end

    _constrain_curtailment!(nm, T, us; nw)

    return nothing
end

"""
    _constrain_curtailment!(nm, T, us; nw)

Hold the levels of every unit of `us` that has more than one together to the
time series,

```math
\\sum_{l} p^{\\text{curt}}_{u,l} \\le p^{\\text{set}}_{u} ,
```

since each level is bounded by the time series alone and several of them can
add up to more than there is. A unit with one level needs no row, its bound is
the row.
"""
function _constrain_curtailment!(nm::NetworkModel, ::Type{T}, us; nw::Int) where {T<:AbstractUnit}
    p_curt = var(nm, :p_curt; nw)

    for u in us
        x = unit(nm, u; nw)::T
        length(x.c_curt) > 1 || continue
        constrain!(nm, :cstr_unit_limit, u, JuMP.@build_constraint(
            sum(p_curt[(u, l)] for l in eachindex(x.c_curt)) <= x.p_set); nw)
    end

    return nothing
end

"""
    _curtailment_volume(nm, x, u; nw)

What unit `u` curtails at network index `nw`, the sum over its levels, as a JuMP
expression, or `0.0` where it has none.
"""
function _curtailment_volume(nm::NetworkModel, x::AbstractUnit, u::Int; nw::Int)
    isempty(x.c_curt) && return 0.0
    p_curt = var(nm, :p_curt; nw)

    return JuMP.@expression(nm.model, sum(p_curt[(u, l)] for l in eachindex(x.c_curt)))
end

################################################################################
# Curtailment — cost                                                           #
################################################################################

"""
    _curtailment_cost(nm, x, u; nw)

What unit `u` pays for what it curtails at network index `nw`,

```math
\\sum_{l} c^{\\text{curt}}_{u,l} \\, p^{\\text{curt}}_{u,l} ,
```

as a JuMP expression, or `0.0` where it has no level. It is linear, so a
curtailment never raises the degree of the objective it enters.
"""
function _curtailment_cost(nm::NetworkModel, x::AbstractUnit, u::Int; nw::Int)
    isempty(x.c_curt) && return 0.0
    p_curt = var(nm, :p_curt; nw)

    return JuMP.@expression(nm.model, sum(x.c_curt[l] * p_curt[(u, l)] for l in eachindex(x.c_curt)))
end

################################################################################
# Curtailment — solution                                                       #
################################################################################

"""
    _solution_curtailment!(sol, nm, u, nw)

Add what unit `u` curtailed to its solution, the total under `"p_curt"` and each
level under `"p_curt_1"`, `"p_curt_2"`, ..., and return the total, or `nothing`
where the unit has no level.
"""
function _solution_curtailment!(sol::Dict{String,Any}, nm::NetworkModel, u::Int, nw::Int)
    haskey(var(nm; nw), :p_curt) || return nothing
    p_curt = var(nm, :p_curt; nw)
    haskey(p_curt, (u, 1)) || return nothing

    total = 0.0
    l     = 1
    while haskey(p_curt, (u, l))
        volume = JuMP.value(p_curt[(u, l)])
        sol["p_curt_$l"] = volume
        total += volume
        l += 1
    end
    sol["p_curt"] = total

    return total
end
