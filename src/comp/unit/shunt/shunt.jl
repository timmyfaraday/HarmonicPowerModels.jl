################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/shunt/shunt.jl                                               #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

export AbstractShunt, Shunt

################################################################################
# Shunt — data                                                                 #
################################################################################

"""
    AbstractShunt <: AbstractUnit

A unit that draws a current proportional to the voltage of its node, i.e., a
constant impedance.

Constant impedance, not "reactive power", is what distinguishes a shunt. Its
admittance `y = g + jb` has a conductance as well as a susceptance, and that
conductance draws *active* power in proportion to the square of the voltage
magnitude. What makes a shunt cheap in a current based formulation is that
`c = -y v` is linear, where the constant power of a [`FixedLoad`](@ref) is not.
"""
abstract type AbstractShunt <: AbstractUnit end

"""
    Shunt <: AbstractShunt

A unit `(u, i)` of constant admittance.

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the shunt is connected to.
- `g`, `b`: the conductance and susceptance of the shunt admittance
  `y^{\\text{s}}_u = g^{\\text{s}}_u + j b^{\\text{s}}_u` [pu].
- `status`: whether the shunt is in service.
- `ext`: free-form storage.

`g`, `b` and `status` may be given as a [`NetworkVector`](@ref); a switched
capacitor bank is a `b` that varies over the network index. An admittance that is
not finite is refused; a negative `b` is an inductor, and is not.
"""
Base.@kwdef struct Shunt <: AbstractShunt
    id    ::Int
    name  ::String                   = ""
    node  ::Int
    g     ::NetworkQuantity{Float64} = 0.0
    b     ::NetworkQuantity{Float64} = 0.0
    status::NetworkQuantity{Bool}    = true
    ext   ::Dict{Symbol,Any}         = Dict{Symbol,Any}()

    function Shunt(id, name, node, g, b, status, ext)
        all_nw(isfinite, g) && all_nw(isfinite, b) ||
            throw(ArgumentError("shunt $id has an admittance that is not finite"))
        return new(id, name, node, g, b, status, ext)
    end
end

register_unit_type!(Shunt)

################################################################################
# Shunt — constraints                                                          #
################################################################################

"""
    fnct_unit(nm, T; nw)

Fix the current a shunt injects into its node at `c_u = -y^{\\text{s}}_u v_i`,
i.e.,

```math
i^{\\text{r}}_{u} = -\\left(g^{\\text{s}}_{u} v^{\\text{r}}_{i} - b^{\\text{s}}_{u} v^{\\text{i}}_{i}\\right),
\\qquad
i^{\\text{i}}_{u} = -\\left(g^{\\text{s}}_{u} v^{\\text{i}}_{i} + b^{\\text{s}}_{u} v^{\\text{r}}_{i}\\right).
```
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:AbstractProblemType,F<:IVRFormulation,T<:AbstractShunt}
    v_real, v_imag           = var(nm, :v_real;      nw), var(nm, :v_imag;      nw)
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)
    current                  = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_shnt_current)

    for u in ids(nm, T; nw)
        sh = unit(nm, u; nw)::T
        i  = sh.node
        current[u] = (
            constrain!(nm, :cstr_shnt_current, (u, :real),
                       JuMP.@build_constraint(i_unit_real[u] == -(sh.g * v_real[i] - sh.b * v_imag[i])); nw),
            constrain!(nm, :cstr_shnt_current, (u, :imag),
                       JuMP.@build_constraint(i_unit_imag[u] == -(sh.g * v_imag[i] + sh.b * v_real[i])); nw))
    end

    return nothing
end

################################################################################
# Shunt — solution                                                             #
################################################################################

function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel, ::Type{T}, u::Int, nw::Int
                       ) where {T<:AbstractShunt}
    sh = unit(nm, u; nw)::T
    sol["g"] = sh.g
    sol["b"] = sh.b

    return nothing
end

################################################################################
# Shunt — the linearized formulation                                           #
################################################################################

"""
    fnct_unit(nm, T; nw)

A shunt withdraws a constant active power under a [`LPFFormulation`](@ref),

```math
p_{u} = -g^{\\text{s}}_{u} ,
```

because with the voltage magnitude fixed at one the current it draws is fixed
too. Its susceptance is reactive and plays no part.

The conductance is kept rather than dropped along with the susceptance: it is a
real active withdrawal, and keeping it costs nothing, since it is a constant in
the node balance. Note that `Gs` is zero throughout the Matpower cases in the
test suite, so this choice makes no difference there.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:AbstractProblemType,F<:LPFFormulation,T<:AbstractShunt}
    current = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_injection)

    for u in ids(nm, T; nw)
        current[u] = fnct_unit_injection!(nm, u, -(unit(nm, u; nw)::T).g; nw)
    end

    return nothing
end
