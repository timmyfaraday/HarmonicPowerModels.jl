################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the active filter unit, data                                        #
# v0.4.0 - its equations                                                       #
# v0.4.0 - refused in a hosting capacity problem                               #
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
- `status`: whether the filter is in service.
- `ext`: free-form storage.

A rating of the filter is a [`CurrentRMSLimit`](@ref) on it, see
[`limits`](@ref).
"""
Base.@kwdef struct ActiveFilter <: AbstractUnit
    id    ::Int
    name  ::String                = ""
    node  ::Int
    status::NetworkQuantity{Bool} = true
    ext   ::Dict{Symbol,Any}      = Dict{Symbol,Any}()

end

"a filter injects, it does not need its island to be supplied"
_draws(::ActiveFilter) = false

register_unit_type!(ActiveFilter)

################################################################################
# Active filter — constraints                                                  #
################################################################################

"""
    fnct_unit(nm, ActiveFilter; nw)

A power flow decides nothing, so there an active filter injects no current. In
a dispatch problem its current is a decision, constrained across the harmonics
in [`fnct_unit_coupling`](@ref), and it has no constraint within one index.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{ActiveFilter}; nw::Int = nw_id_default(nm)
                  ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation}
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)
    for u in ids(nm, ActiveFilter; nw)
        bound!(i_unit_real[u]; fix = 0.0)
        bound!(i_unit_imag[u]; fix = 0.0)
    end

    return nothing
end

fnct_unit(nm::NetworkModel{P,F}, ::Type{ActiveFilter}; nw::Int = nw_id_default(nm)
         ) where {P<:AbstractDispatchProblem,F<:IVRFormulation} = nothing

"""
    fnct_unit_coupling(nm, ActiveFilter)

An active filter `u` at node `i` draws no active power at the fundamental, nor
over the harmonics together, i.e., at the index `n₁` of the fundamental and
over the other indices `n` of [`harmonic_ids`](@ref) where it is in service,

```math
\\Re\\left(v_{i,n_{1}} \\overline{i_{u,n_{1}}}\\right) = 0,
\\qquad
\\sum_{n \\neq n_{1}} \\Re\\left(v_{i,n} \\overline{i_{u,n}}\\right) = 0.
```

What it exchanges at the harmonics it takes from the harmonics, and its
reactive power at the fundamental is free.
"""
function fnct_unit_coupling(nm::NetworkModel{P,F}, ::Type{ActiveFilter}
                           ) where {P<:AbstractDispatchProblem,F<:IVRFormulation}
    p(u, n) = (i = unit(nm, u; nw = n).node;
               var(nm, :v_real, i; nw = n) * var(nm, :i_unit_real, u; nw = n) +
               var(nm, :v_imag, i; nw = n) * var(nm, :i_unit_imag, u; nw = n))
    any(c -> c isa ActiveFilter, values(units(network(nm)))) || return nothing

    for n1 in nw_ids(nm)
        fundamental_id(nm, n1) == n1 || continue
        harmonics = filter(!=(n1), harmonic_ids(nm, n1))

        for u in ids(nm, ActiveFilter; nw = n1)
            constrain!(nm, :cstr_unit_power, (u, :fund), JuMP.@build_constraint(p(u, n1) == 0.0); nw = n1)
            active = [n for n in harmonics if u in ids(nm, ActiveFilter; nw = n)]
            isempty(active) && continue
            constrain!(nm, :cstr_unit_power, (u, :harm), JuMP.@build_constraint(
                sum(p(u, n) for n in active) == 0.0); nw = n1)
        end
    end

    return nothing
end

"""
    fnct_unit_coupling(nm::NetworkModel{<:AbstractHostingCapacityProblem}, ActiveFilter)

A hosting capacity problem takes the fundamental as data and is a convex
program, so it cannot hold the balance of active power of an active filter,
which is bilinear and spans the fundamental: a filter in its data is an error.
"""
function fnct_unit_coupling(nm::NetworkModel{P,F}, ::Type{ActiveFilter}
                           ) where {P<:AbstractHostingCapacityProblem,F<:IVRFormulation}
    any(c -> c isa ActiveFilter, values(units(network(nm)))) &&
        throw(ArgumentError("a hosting capacity problem cannot hold an active filter, " *
                            "take it out of the data or set its status to false"))

    return nothing
end
