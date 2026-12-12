################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/generator/generator.jl                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

export AbstractGenerator, Generator
export generation_cost, marginal_cost, redispatch_price

################################################################################
# Generator — data                                                             #
################################################################################

"""
    AbstractGenerator <: AbstractUnit

A unit whose injection is a decision bounded by its capability.

That, rather than the sign of the power, is what separates a generator from a
load: a generator says how much it *could* deliver and the model chooses within
that, whereas a [`FixedLoad`](@ref) states what it takes. Both exchange reactive
power, and either may take a negative value of it.
"""
abstract type AbstractGenerator <: AbstractUnit end

"""
    Generator <: AbstractGenerator

A unit `(u, i)` that injects active and reactive power into its node.

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the generator is connected to.
- `p_set`, `q_set`: the active and reactive power setpoint [pu], used by a load flow,
  and the **market dispatch** a [`RedispatchProblem`](@ref) moves away from.
- `p_min`, `p_max`, `q_min`, `q_max`: the operating limits [pu], used by a dispatch
  problem.
- `v_magn_set`: the voltage magnitude setpoint [pu] carried through from the input data;
  the setpoint that is actually enforced is the one on the node.
- `e_per_max`: the most energy the generator may produce in one
  period [pu·h], see [`period_ids`](@ref). `Inf`, the default, leaves it bounded
  only by `p_max` at each step.
- `e_per_init`: the energy already produced [pu·h] in the period the first step belongs to, `0` by
  default. A rolling horizon fills it from the window before, which cut that period, see
  [`initial_state`](@ref); a problem that starts part way through a period gives it.
- `c`: the coefficients of the generation cost polynomial in **ascending**
  order and in per unit, so that the cost is
  `sum(cost[k] * pg^(k-1) for k in eachindex(cost))` [currency/h].
- `c_up`, `c_dn`: the price of moving one per unit up and down in a
  [`RedispatchProblem`](@ref) [currency/pu/h]. `NaN`, the default, means the
  marginal generation cost at the market dispatch, see
  [`redispatch_price`](@ref).
- `status`: whether the generator is in service.
- `ext`: free-form storage.

Every field but `id`, `name`, `node`, `e_per_max`, `e_per_init` and `ext` may be
given as a [`NetworkVector`](@ref). The energy limit is one number per period
rather than one per network index, so it is not among them, and neither is what has been produced of it. Note that a network dependent `c` is a
`NetworkVector{Vector{Float64}}`: the plain `Vector{Float64}` is the polynomial,
not a profile.

A generator with `p_min` above `p_max` or `q_min` above `q_max`, a limit that is NaN,
a setpoint or a cost coefficient that is not finite, or a negative energy limit
is refused, as is an energy already produced that is negative or not finite: no model can
use it. A limit of `-Inf` or `Inf` is how a bound is left out, and `c_up` and `c_dn` may be NaN.
"""
Base.@kwdef struct Generator <: AbstractGenerator
    id        ::Int
    name      ::String                           = ""
    node      ::Int
    p_set     ::NetworkQuantity{Float64}         = 0.0
    q_set     ::NetworkQuantity{Float64}         = 0.0
    p_min     ::NetworkQuantity{Float64}         = 0.0
    p_max     ::NetworkQuantity{Float64}         = Inf
    q_min     ::NetworkQuantity{Float64}         = -Inf
    q_max     ::NetworkQuantity{Float64}         = Inf
    v_magn_set::NetworkQuantity{Float64}         = 1.0
    e_per_max ::Float64                          = Inf
    e_per_init::Float64                          = 0.0
    c         ::NetworkQuantity{Vector{Float64}} = [0.0]
    c_up      ::NetworkQuantity{Float64}         = NaN
    c_dn      ::NetworkQuantity{Float64}         = NaN
    status    ::NetworkQuantity{Bool}            = true
    ext       ::Dict{Symbol,Any}                 = Dict{Symbol,Any}()

    function Generator(id, name, node, p_set, q_set, p_min, p_max, q_min, q_max, v_magn_set,
                       e_per_max, e_per_init, c, c_up, c_dn, status, ext)
        _check_generator(id, p_set, q_set, p_min, p_max, q_min, q_max, v_magn_set, e_per_max,
                         e_per_init, c)
        return new(id, name, node, p_set, q_set, p_min, p_max, q_min, q_max, v_magn_set,
                   e_per_max, e_per_init, c, c_up, c_dn, status, ext)
    end
end

function _check_generator(id, p_set, q_set, p_min, p_max, q_min, q_max, v_magn_set, e_per_max,
                          e_per_init, c)
    e_per_max >= 0 ||
        throw(ArgumentError("generator $id has a negative energy limit"))
    isfinite(e_per_init) && e_per_init >= 0 ||
        throw(ArgumentError("generator $id has an energy already produced that is negative or not finite"))
    all_nw(isfinite, p_set) && all_nw(isfinite, q_set) && all_nw(isfinite, v_magn_set) ||
        throw(ArgumentError("generator $id has a setpoint that is not finite"))
    all(x -> all_nw(!isnan, x), (p_min, p_max, q_min, q_max)) ||
        throw(ArgumentError("generator $id has a limit that is NaN"))
    all_nw(<=, p_min, p_max) ||
        throw(ArgumentError("generator $id has p_min above p_max"))
    all_nw(<=, q_min, q_max) ||
        throw(ArgumentError("generator $id has q_min above q_max"))
    all_nw(x -> all(isfinite, x), c) ||
        throw(ArgumentError("generator $id has a cost coefficient that is not finite"))

    return nothing
end

register_unit_type!(Generator)

"""
    structure_gates(g)

A generator is given a bound only where the limit is finite — and in a
[`RedispatchProblem`](@ref) the bounds on its volumes follow the same two — so
its capability decides the shape of its model. See [`structure_gates`](@ref).
"""
structure_gates(::AbstractGenerator) = (:p_min, :p_max, :q_min, :q_max)

"""
    generation_cost(g, p_gen)

The generation cost of `g` at an active power `p_gen`, as a JuMP expression or a
number.

Coefficients that are zero are skipped, and the linear and quadratic terms are
written as products rather than powers. Both matter: a cost vector padded with
zeros — which is what Matpower writes for a quadratic cost declared with `ncost`
above three — would otherwise put `p_gen^3` and `p_gen^4` into the objective and make
the whole model nonlinear, when it is in fact quadratic. A
[`LPFFormulation`](@ref) is a linear program or a quadratic one, and stays that
way only if nothing needlessly raises its objective's degree.
"""
function generation_cost(g::AbstractGenerator, p_gen)
    c = g.c
    isempty(c) && return 0.0

    total = c[1]
    for k in 2:length(c)
        iszero(c[k]) && continue
        total += k == 2 ? c[k] * p_gen :
                 k == 3 ? c[k] * p_gen * p_gen :
                          c[k] * p_gen^(k - 1)
    end

    return total
end

"""
    dispatch_cost(nm, T, u; nw)

What generator `u` costs at network index `nw`, its
[`generation_cost`](@ref) at the active power it was dispatched to. This is what
an [`OptimalPowerFlowProblem`](@ref) minimizes.
"""
dispatch_cost(nm::NetworkModel, ::Type{T}, u::Int; nw::Int) where {T<:AbstractGenerator} =
    generation_cost(unit(nm, u; nw)::T, var(nm, :p_gen, u; nw))

################################################################################
# Generator — variables                                                        #
################################################################################

"""
    variable_unit(nm, T; nw)

The active and reactive power of every in-service generator.

Whether they are bounded is decided by the problem type: a load flow fixes them
at their setpoint in [`fnct_unit`](@ref) and leaves them free where the
network has to determine them, whereas a dispatch problem bounds them by the
operating limits of the generator.
"""
function variable_unit end

variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
             ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation,T<:AbstractGenerator} =
    _variable_generator_power(nm, T, nw, false)

variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
             ) where {P<:AbstractDispatchProblem,F<:IVRFormulation,T<:AbstractGenerator} =
    _variable_generator_power(nm, T, nw, true)

function _variable_generator_power(nm::NetworkModel, ::Type{T}, nw::Int, bounded::Bool
                                  ) where {T<:AbstractGenerator}
    variable_container!(nm, :p_gen, :q_gen; nw)

    for u in ids(nm, T; nw)
        g = unit(nm, u; nw)::T
        variable!(nm, :p_gen, u; nw, start = g.p_set,
                  lower = bounded ? g.p_min : nothing, upper = bounded ? g.p_max : nothing)
        variable!(nm, :q_gen, u; nw, start = g.q_set,
                  lower = bounded ? g.q_min : nothing, upper = bounded ? g.q_max : nothing)
    end

    return nothing
end

################################################################################
# Generator — constraints                                                      #
################################################################################

"""
    fnct_unit(nm, T; nw)

Link the power of every in-service generator to the current it injects, and, for
a load flow only, fix that power at its setpoint.

The setpoint follows the role of the node the generator sits on. At a `REF` node
both are free: the reference generator closes the system balance. At a `PV` node
the active power is fixed and the reactive power follows from the voltage
magnitude setpoint. At a `PQ` node both are fixed. Where several generators
share a `PV` or `REF` node their split of the free quantity is not determined by
the model; the solver returns one of the admissible splits.
"""
function fnct_unit end

function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation,T<:AbstractGenerator}
    _constraint_generator_power(nm, T, nw)

    p_gen, q_gen = var(nm, :p_gen; nw), var(nm, :q_gen; nw)
    for u in ids(nm, T; nw)
        g  = unit(nm, u; nw)::T
        nd = node(nm, g.node; nw)
        bound!(p_gen[u]; fix = nd.type == REF ? nothing : g.p_set)
        bound!(q_gen[u]; fix = nd.type == PQ  ? g.q_set : nothing)
    end

    return nothing
end

fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
               ) where {P<:AbstractDispatchProblem,F<:IVRFormulation,T<:AbstractGenerator} =
    _constraint_generator_power(nm, T, nw)

function _constraint_generator_power(nm::NetworkModel, ::Type{T}, nw::Int) where {T<:AbstractGenerator}
    p_gen, q_gen = var(nm, :p_gen; nw), var(nm, :q_gen; nw)
    power        = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_power)

    for u in ids(nm, T; nw)
        power[u] = fnct_unit_power!(nm, u, p_gen[u], q_gen[u]; nw)
    end

    return nothing
end

################################################################################
# Generator — constraints across network indices                               #
################################################################################

"""
    fnct_unit_coupling(nm, T)

Hold every generator that carries one to its energy limit, once per period,

```math
\\sum_{n \\in \\mathcal{P}} \\Delta t_{n} \\, p^{\\text{g}}_{u,n}
    \\le E^{\\text{max}}_{u} ,
```

with the period `𝒫` running over the `:time` coordinates grouped with the index,
see [`period_ids`](@ref), and every other coordinate held fixed — so a problem
posed over contingencies gets one limit per period *per contingency*, and a
`:time` dimension with no grouping gives one limit over the whole horizon.

This is what a fuel allocation, a water licence or an emissions allowance looks
like once it reaches the model: a bound on the *energy* of a period that says
nothing about how the generator spends it within one. `p_max` cannot express it —
a plant that may run flat out for four hours of a day and not at all for the
other twenty has the same `p_max` as one that may run all day.

The sum is over the net output, so a generator with a negative `p_min` has what it
absorbs counted against what it produced. A limit of infinity — the default — is
the absence of a row rather than a row with an infinite right hand side.

The first period of a problem is held to what is left of the limit after `e_per_init`, which is what
a rolling horizon hands to a window that cuts a period, see [`initial_state`](@ref).
"""
function fnct_unit_coupling(nm::NetworkModel{P,F}, ::Type{T}
                                 ) where {P<:AbstractDispatchProblem,F<:AbstractFormulationType,
                                          T<:AbstractGenerator}
    any(c -> c isa T && isfinite(c.e_per_max), values(units(network(nm)))) ||
        return nothing
    require_time_dimension(nm, T)

    for n in nw_ids(nm)
        is_first_period_id(nm, n, :time) || continue
        window = period_ids(nm, n, :time)

        for u in ids(nm, T; nw = n)
            g = unit(nm, u; nw = n)::T
            isfinite(g.e_per_max) || continue

            left = is_first_id(nm, n, :time) ? g.e_per_max - g.e_per_init : g.e_per_max
            constrain!(nm, :cstr_gen_energy, u, JuMP.@build_constraint(
                sum(time_step(nm, m) * var(nm, :p_gen, u; nw = m)
                    for m in window if haskey(var(nm, :p_gen; nw = m), u); init = 0.0) <=
                max(left, 0.0)); nw = n)
        end
    end

    return nothing
end

################################################################################
# Generator — across windows                                                   #
################################################################################

"""
    _with(g; kwargs...)

The generator `g` with the fields in `kwargs` replaced and every other field copied by name.
"""
function _with(g::Generator; kwargs...)
    names  = fieldnames(Generator)
    fields = NamedTuple{names}(Tuple(getfield(g, f) for f in names))

    return Generator(; merge(fields, NamedTuple(kwargs))...)
end

"""
    initial_state(g, nm, n)

The generator `g` starting from the energy it has produced in the period of network index `n` of the
solved model `nm`, up to `n`.

A window that is cut in the middle of a period would otherwise hand the next one the whole of the limit
again, and a generator allowed `e_per_max` over a day would be allowed it again at every cut. What
carries over is the energy of the steps of that period in `nm` up to `n`, with what `nm` itself started
the period with: whether the next window continues the period is for the window to say, see
[`window`](@ref), which starts a period of its own with nothing produced. A generator with no
limit, and a model that is not a dispatch problem, carry nothing.
"""
function initial_state(g::Generator, nm::NetworkModel, n::Int)
    isfinite(g.e_per_max) && nm isa NetworkModel{<:AbstractDispatchProblem} || return g

    here  = period_id(nm, n, :time)
    first = similar_id(nm, n; time = 1)
    made  = 0.0
    for k in 1:coordinates(nm, n).time
        m = similar_id(nm, n; time = k)
        period_id(nm, m, :time) == here || continue
        p = get(var(nm; nw = m), :p_gen, nothing)
        p === nothing && continue
        haskey(p, g.id) && (made += time_step(nm, m) * JuMP.value(p[g.id]))
    end
    before = period_id(nm, first, :time) == here ? unit(nm, g.id; nw = first).e_per_init : 0.0

    return _with(g; e_per_init = before + made)
end

"""
    _slice(g, dim, indices)

The generator `g` over the network indices `indices` of `dim`, for [`window`](@ref): a window that starts
at the first step of a period of its own starts it with nothing produced, and one that starts part way
through a period keeps what was produced of it.
"""
function _slice(g::Generator, dim::Dimension, indices::Vector{Int})
    sliced = invoke(_slice, Tuple{AbstractComponent,Dimension,Vector{Int}}, g, dim, indices)
    iszero(g.e_per_init) && return sliced
    has_dim(dim, :time) || return sliced

    n = first(indices)
    (coordinates(dim, n).time > 1 && is_first_period_id(dim, n, :time)) || return sliced

    return _with(sliced; e_per_init = 0.0)
end

################################################################################
# Generator — solution                                                         #
################################################################################

function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel{P,F}, ::Type{T},
                        u::Int, nw::Int) where {P<:AbstractProblemType,F<:AbstractACFormulation,T<:AbstractGenerator}
    sol["p_gen"] = JuMP.value(var(nm, :p_gen, u; nw))
    sol["q_gen"] = JuMP.value(var(nm, :q_gen, u; nw))
    _solution_generator_redispatch!(sol, nm, u, nw)

    return nothing
end

function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel{P,F}, ::Type{T},
                        u::Int, nw::Int) where {P<:AbstractProblemType,F<:LPFFormulation,T<:AbstractGenerator}
    sol["p_gen"] = JuMP.value(var(nm, :p_gen, u; nw))
    _solution_generator_redispatch!(sol, nm, u, nw)

    return nothing
end

################################################################################
# Generator — the linearized formulation                                       #
################################################################################

"""
    variable_unit(nm, T; nw)

The active power of every in-service generator. There is no reactive power in a
linearized formulation, so `q_gen` is not created and the generator's reactive
limits play no part.
"""
variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
             ) where {P<:AbstractPowerFlowProblem,F<:LPFFormulation,T<:AbstractGenerator} =
    _variable_generator_active(nm, T, nw, false)

variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
             ) where {P<:AbstractDispatchProblem,F<:LPFFormulation,T<:AbstractGenerator} =
    _variable_generator_active(nm, T, nw, true)

function _variable_generator_active(nm::NetworkModel, ::Type{T}, nw::Int, bounded::Bool
                                   ) where {T<:AbstractGenerator}
    variable_container!(nm, :p_gen; nw)

    for u in ids(nm, T; nw)
        g = unit(nm, u; nw)::T
        variable!(nm, :p_gen, u; nw, start = g.p_set,
                  lower = bounded ? g.p_min : nothing, upper = bounded ? g.p_max : nothing)
    end

    return nothing
end

"""
    fnct_unit(nm, T; nw)

Link the active power of every in-service generator to what it injects, and, for
a load flow, fix it at its setpoint everywhere but the reference node.

The `PV` and `PQ` distinction disappears here: with no reactive power and no
voltage magnitude, both hold their active setpoint and nothing else.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:AbstractPowerFlowProblem,F<:LPFFormulation,T<:AbstractGenerator}
    _constraint_generator_active(nm, T, nw)

    p_gen = var(nm, :p_gen; nw)
    for u in ids(nm, T; nw)
        g = unit(nm, u; nw)::T
        bound!(p_gen[u]; fix = node(nm, g.node; nw).type == REF ? nothing : g.p_set)
    end

    return nothing
end

fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
               ) where {P<:AbstractDispatchProblem,F<:LPFFormulation,T<:AbstractGenerator} =
    _constraint_generator_active(nm, T, nw)

function _constraint_generator_active(nm::NetworkModel, ::Type{T}, nw::Int) where {T<:AbstractGenerator}
    p_gen = var(nm, :p_gen; nw)
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_injection)

    for u in ids(nm, T; nw)
        power[u] = fnct_unit_injection!(nm, u, p_gen[u]; nw)
    end

    return nothing
end

################################################################################
# Generator — the redispatch problem                                           #
################################################################################

"""
    marginal_cost(g, p_gen)

The derivative of the generation cost of `g` with respect to its active power,
`sum(k * c[k+1] * p_gen^(k-1) for k)`, as a JuMP expression or a number.

Zero coefficients are skipped for the same reason they are in
[`generation_cost`](@ref): a Matpower cost vector padded with zeros would
otherwise raise the degree of whatever this enters.
"""
function marginal_cost(g::AbstractGenerator, p_gen)
    c = g.c
    length(c) < 2 && return 0.0

    total = c[2]
    for k in 3:length(c)
        iszero(c[k]) && continue
        total += k == 3 ? (k - 1) * c[k] * p_gen : (k - 1) * c[k] * p_gen^(k - 2)
    end

    return total
end

"""
    redispatch_price(g)

The price of moving `g` one per unit up and one per unit down, as a pair
`(c↑, c↓)` [currency/pu/h].

Where `c_up` or `c_dn` is `NaN` — the default — the marginal generation
cost at the market dispatch stands in for it. That default prices a redispatch
by the volume it moves weighted by what the generator's own cost curve says a
unit of its output is worth, which is the usual proxy when no bid prices are
available; both directions cost, since both are an intervention. Give the fields
explicitly to price a real balancing bid, and note that a *downward* price is
what it costs the system to have the generator back off, not the fuel it saves.
"""
function redispatch_price(g::AbstractGenerator)
    mc = marginal_cost(g, g.p_set)

    return (isnan(g.c_up) ? mc : g.c_up,
            isnan(g.c_dn) ? mc : g.c_dn)
end

"""
    variable_unit(nm, T; nw)

The power of every in-service generator, bounded by its capability, plus the
volumes it moved away from the market dispatch.

The volumes are bounded by the headroom that is left in each direction,
`p^{\\uparrow}_{u} \\le p^{\\text{max}}_{u} - p^{\\text{g}}_{u}` and
`p^{\\downarrow}_{u} \\le p^{\\text{g}}_{u} - p^{\\text{min}}_{u}`, clipped at
zero so that a market dispatch outside the capability can still be brought back
into it rather than making the problem infeasible.
"""
function variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                      ) where {P<:RedispatchProblem,F<:IVRFormulation,T<:AbstractGenerator}
    _variable_generator_power(nm, T, nw, true)
    _variable_generator_redispatch(nm, T, nw)

    return nothing
end

function variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                      ) where {P<:RedispatchProblem,F<:LPFFormulation,T<:AbstractGenerator}
    _variable_generator_active(nm, T, nw, true)
    _variable_generator_redispatch(nm, T, nw)

    return nothing
end

function _variable_generator_redispatch(nm::NetworkModel, ::Type{T}, nw::Int
                                       ) where {T<:AbstractGenerator}
    variable_container!(nm, :p_gen_up, :p_gen_dn; nw)

    for u in ids(nm, T; nw)
        g = unit(nm, u; nw)::T

        variable!(nm, :p_gen_up, u; nw, start = 0.0,
                  lower = 0.0, upper = isfinite(g.p_max) ? max(g.p_max - g.p_set, 0.0) : nothing)
        variable!(nm, :p_gen_dn, u; nw, start = 0.0,
                  lower = 0.0, upper = isfinite(g.p_min) ? max(g.p_set - g.p_min, 0.0) : nothing)
    end

    return nothing
end

"""
    fnct_unit(nm, T; nw)

Link the power of every in-service generator to what it injects, and split that
power into the market dispatch and the volumes moved away from it,

```math
p^{\\text{g}}_{u} = p^{\\text{g,mkt}}_{u} + p^{\\uparrow}_{u} - p^{\\downarrow}_{u} .
```

The market dispatch is the setpoint `p_set` the generator already carries — the
same field a load flow holds it at. A redispatch over a horizon therefore takes
its market schedule from a `p_set` that varies over `:time`, see
[`NetworkVector`](@ref).

The two volumes are separate non-negative variables because they are priced
separately. Nothing forbids both from being non-zero at once, and with positive
prices on both it is never worth doing.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:RedispatchProblem,F<:IVRFormulation,T<:AbstractGenerator}
    _constraint_generator_power(nm, T, nw)
    _constraint_generator_redispatch(nm, T, nw)

    return nothing
end

function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:RedispatchProblem,F<:LPFFormulation,T<:AbstractGenerator}
    _constraint_generator_active(nm, T, nw)
    _constraint_generator_redispatch(nm, T, nw)

    return nothing
end

function _constraint_generator_redispatch(nm::NetworkModel, ::Type{T}, nw::Int
                                         ) where {T<:AbstractGenerator}
    p_gen    = var(nm, :p_gen;    nw)
    p_gen_up = var(nm, :p_gen_up; nw)
    p_gen_dn = var(nm, :p_gen_dn; nw)
    split = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_gen_redispatch)

    for u in ids(nm, T; nw)
        g = unit(nm, u; nw)::T
        split[u] = constrain!(nm, :cstr_gen_redispatch, u,
                       JuMP.@build_constraint(p_gen[u] == g.p_set + p_gen_up[u] - p_gen_dn[u]); nw)
    end

    return nothing
end

"""
    redispatch_cost(nm, T, u; nw)

What generator `u` costs at network index `nw`,
`c^{\\uparrow}_{u} p^{\\uparrow}_{u} + c^{\\downarrow}_{u} p^{\\downarrow}_{u}`,
with the prices [`redispatch_price`](@ref) gives.
"""
function redispatch_cost(nm::NetworkModel, ::Type{T}, u::Int; nw::Int) where {T<:AbstractGenerator}
    cup, cdn = redispatch_price(unit(nm, u; nw)::T)

    return JuMP.@expression(nm.model,
        cup * var(nm, :p_gen_up, u; nw) + cdn * var(nm, :p_gen_dn, u; nw))
end

"a preventive generator holds one redispatch volume across every contingency"
redispatch_controls(::NetworkModel, ::Type{T}) where {T<:AbstractGenerator} = (:p_gen_up, :p_gen_dn)

"add the redispatch volumes of generator `u` to its solution, where the problem has them"
function _solution_generator_redispatch!(sol::Dict{String,Any}, nm::NetworkModel,
                                         u::Int, nw::Int)
    haskey(var(nm; nw), :p_gen_up) || return nothing

    sol["p_gen_mkt"] = unit(nm, u; nw).p_set
    sol["p_gen_up"]      = JuMP.value(var(nm, :p_gen_up, u; nw))
    sol["p_gen_dn"]      = JuMP.value(var(nm, :p_gen_dn, u; nw))

    return nothing
end
