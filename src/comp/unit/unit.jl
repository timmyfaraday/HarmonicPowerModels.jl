################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/unit.jl                                                      #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
################################################################################

export register_unit_type!, unit_types
export variable_unit, variable_unit_injection
export variable_unit_injection_current, variable_unit_injection_power
export fnct_unit, fnct_unit_coupling
export fnct_unit_injection!, fnct_unit_power!
export solution_unit, solution_unit!
export time_step, require_time_dimension

################################################################################
# Unit — registry                                                              #
################################################################################

const _UNIT_TYPES = DataType[]
const _UNIT_TYPES_LOCK = ReentrantLock()

"""
    register_unit_type!(T)

Record the concrete unit type `T` so that [`variable_unit`](@ref),
[`fnct_unit`](@ref) and [`solution_unit`](@ref) visit it. See
[`register_edge_type!`](@ref) for the rationale.
"""
function register_unit_type!(::Type{T}) where {T<:AbstractUnit}
    lock(_UNIT_TYPES_LOCK) do
        T in _UNIT_TYPES || push!(_UNIT_TYPES, T)
    end
    return nothing
end

"the registered concrete unit types"
unit_types() = copy(_UNIT_TYPES)

################################################################################
# Unit — variables                                                             #
################################################################################

"""
    variable_unit_injection_current(nm; nw)

The current a unit injects into its node, one variable pair per in-service unit,
shared by every unit type.

A generator injects, a load and a shunt withdraw; the sign lives in the
constraints of the individual unit type, not in the node balance. That is what
lets [`fnct_node_balance`](@ref) sum over `U(i)` without knowing what kind
of unit each `u` is.
"""
function variable_unit_injection_current(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                        ) where {P<:AbstractProblemType,F<:IVRFormulation}
    U = ids(nm, AbstractUnit; nw)

    variables!(nm, :i_unit_real, U; nw)
    variables!(nm, :i_unit_imag, U; nw)

    return nothing
end

"""
    variable_unit_injection(nm; nw)

The injection variables every unit has, whichever formulation is being built:
currents under a [`IVRFormulation`](@ref), active power under a
[`LPFFormulation`](@ref).
"""
function variable_unit_injection end

variable_unit_injection(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                       ) where {P<:AbstractProblemType,F<:IVRFormulation} =
    variable_unit_injection_current(nm; nw)

variable_unit_injection(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                       ) where {P<:AbstractProblemType,F<:LPFFormulation} =
    variable_unit_injection_power(nm; nw)

"""
    variable_unit_injection_power(nm; nw)

The active power a unit injects into its node, one variable per in-service unit,
shared by every unit type. The linearized counterpart of
[`variable_unit_injection_current`](@ref), and what makes
[`fnct_node_balance`](@ref) a sum over `U(i)` here too.
"""
function variable_unit_injection_power(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                      ) where {P<:AbstractProblemType,F<:LPFFormulation}
    U = ids(nm, AbstractUnit; nw)

    variables!(nm, :p_unit, U; nw)

    return nothing
end

"""
    variable_unit(nm; nw)
    variable_unit(nm, T; nw)

The unit variables at network index `nw`: the shared injection currents,
followed by the internal variables of each registered unit type.
"""
function variable_unit(nm::NetworkModel; nw::Int = nw_id_default(nm))
    variable_unit_injection(nm; nw)
    for T in _UNIT_TYPES
        variable_unit(nm, T; nw)
    end

    return nothing
end

variable_unit(nm::NetworkModel, ::Type{T}; nw::Int = nw_id_default(nm)) where {T<:AbstractUnit} =
    nothing

################################################################################
# Unit — constraints                                                           #
################################################################################

"""
    fnct_unit(nm; nw)
    fnct_unit(nm, T; nw)

The behaviour of every registered unit type at network index `nw`.
"""
function fnct_unit(nm::NetworkModel; nw::Int = nw_id_default(nm))
    for T in _UNIT_TYPES
        fnct_unit(nm, T; nw)
    end

    return nothing
end

function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P,F,T<:AbstractUnit}
    isempty(ids(nm, T; nw)) && return nothing
    error("no constraints are defined for unit type `$T` under problem `$P` with formulation `$F`")
end

"""
    fnct_unit_power!(nm, u, p, q; nw)

Link the power a unit exchanges with its node to the current it injects,

```math
p = v^{\\text{r}}_{i} i^{\\text{r}}_{u} + v^{\\text{i}}_{i} i^{\\text{i}}_{u},
\\qquad
q = v^{\\text{i}}_{i} i^{\\text{r}}_{u} - v^{\\text{r}}_{i} i^{\\text{i}}_{u}.
```

`p` and `q` are injections, so a load hands in the negative of what it
withdraws. They may be numbers, variables or expressions, which is what lets one
implementation serve a generator whose power is a decision, a fixed load whose
power is data, and a flexible load whose power is a decision within an envelope.
"""
function fnct_unit_power!(nm::NetworkModel, u::Int, p, q; nw::Int)
    i                        = node(unit(nm, u; nw))
    v_real, v_imag           = var(nm, :v_real;      nw), var(nm, :v_imag;      nw)
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)

    return (
        constrain!(nm, :cstr_unit_power, (u, :p),
                   JuMP.@build_constraint(p == v_real[i] * i_unit_real[u] + v_imag[i] * i_unit_imag[u]); nw),
        constrain!(nm, :cstr_unit_power, (u, :q),
                   JuMP.@build_constraint(q == v_imag[i] * i_unit_real[u] - v_real[i] * i_unit_imag[u]); nw))
end

"""
    fnct_unit_injection!(nm, u, p; nw)

Fix the active power unit `u` injects into its node, the linearized counterpart
of [`fnct_unit_power!`](@ref). `p` is an injection, so a load hands in the
negative of what it withdraws.
"""
fnct_unit_injection!(nm::NetworkModel, u::Int, p; nw::Int) =
    constrain!(nm, :cstr_unit_injection, u,
               JuMP.@build_constraint(var(nm, :p_unit, u; nw) == p); nw)

################################################################################
# Unit — constraints across network indices                                    #
################################################################################

"""
    fnct_unit_coupling(nm)
    fnct_unit_coupling(nm, T)

The constraints of every registered unit type that tie network indices to one
another, rather than holding within one.

A problem builder calls this once, outside its loop over network indices,
because a constraint that spans indices cannot be written from inside it. The
energy limit of a [`Generator`](@ref) lives here; a unit without such a
constraint needs no method.
"""
function fnct_unit_coupling(nm::NetworkModel)
    for T in _UNIT_TYPES
        fnct_unit_coupling(nm, T)
    end

    return nothing
end

fnct_unit_coupling(::NetworkModel, ::Type{T}) where {T<:AbstractUnit} = nothing

"""
    time_step(nm, n)

The duration of the time step at network index `n`, taken from the `:duration`
property of its coordinate along `:time` and defaulting to one hour.

```julia
Dimension(:time => [Dict{Symbol,Any}(:duration => 0.25) for _ in 1:96])
```
"""
time_step(nm::NetworkModel, n::Int) =
    has_dim(nm, :time) ? dim_prop(nm, n, :time, :duration, 1.0) : 1.0

"""
    require_time_dimension(nm, T)

Raise an informative error when a component type that couples network indices
along `:time` is used in a problem that has no such dimension.
"""
function require_time_dimension(nm::NetworkModel, ::Type{T}) where {T<:AbstractComponent}
    has_dim(nm, :time) && return nothing

    throw(ArgumentError("`$T` couples network indices along `:time`, but this problem has " *
                        "no such dimension; give it one with " *
                        "`set_dimension(data, Dimension(:time => n))`"))
end

################################################################################
# Unit — solution                                                              #
################################################################################

"""
    solution_unit(nm, nw; only = true)

The unit part of the solution at network index `nw`: for every unit the injected
current and the active and reactive power it injects into its node. Unit types
add their own entries through [`solution_unit`](@ref) methods.

`only` is `true` for every unit, `false` for none, or the `Set` of the identifiers
of the units to hold.
"""
function solution_unit(nm::NetworkModel{P,F}, nw::Int; only::Union{Bool,Set{Int}} = true
                      ) where {P<:AbstractProblemType,F<:IVRFormulation}
    sol = Dict{String,Any}()
    only === false && return sol
    sizehint!(sol, _room(length(topology(nm; nw).unit), only))
    for T in _UNIT_TYPES
        us = _asked(ids(nm, T; nw), only)
        isempty(us) && continue

        type                     = string(nameof(T))
        v_real, v_imag           = var(nm, :v_real;      nw), var(nm, :v_imag;      nw)
        i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)
        for u in us
            i   = node(unit(nm, u; nw))
            vr  = JuMP.value(v_real[i])
            vi  = JuMP.value(v_imag[i])
            i_real = JuMP.value(i_unit_real[u])
            i_imag = JuMP.value(i_unit_imag[u])

            entry         = Dict{String,Any}()
            entry["type"] = type
            entry["node"] = i
            entry["i_unit_real"]  = i_real
            entry["i_unit_imag"]  = i_imag
            entry["p_unit"]    = vr * i_real + vi * i_imag
            entry["q_unit"]    = vi * i_real - vr * i_imag
            solution_unit!(entry, nm, T, u, nw)
            sol[string(u)] = entry
        end
    end

    return sol
end

"add the type specific entries of unit `u` to its solution dictionary"
solution_unit!(::Dict{String,Any}, ::NetworkModel, ::Type{T}, ::Int, ::Int) where {T<:AbstractUnit} =
    nothing

"the unit part of the solution under a linearized formulation"
function solution_unit(nm::NetworkModel{P,F}, nw::Int; only::Union{Bool,Set{Int}} = true
                      ) where {P<:AbstractProblemType,F<:LPFFormulation}
    sol = Dict{String,Any}()
    only === false && return sol
    sizehint!(sol, _room(length(topology(nm; nw).unit), only))
    for T in _UNIT_TYPES
        us = _asked(ids(nm, T; nw), only)
        isempty(us) && continue

        type   = string(nameof(T))
        p_unit = var(nm, :p_unit; nw)
        for u in us
            entry         = Dict{String,Any}()
            entry["type"] = type
            entry["node"] = node(unit(nm, u; nw))
            entry["p_unit"]    = JuMP.value(p_unit[u])
            solution_unit!(entry, nm, T, u, nw)
            sol[string(u)] = entry
        end
    end

    return sol
end
