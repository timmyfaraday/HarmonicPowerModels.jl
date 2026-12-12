################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/core/redispatch.jl                                                     #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

################################################################################
# Redispatch — the setup                                                       #
################################################################################

"""
    OverloadPrice(; c_ener, c_peak)

What exceeding the rating of a monitored edge costs: per per-unit of excess at
one network index, and per per-unit of the worst excess of a period.

Giving a [`Redispatch`](@ref) one of these turns the rating from a bound the
problem may not cross into a quantity the problem pays for: an infeasible
congestion becomes an expensive one, and the volume of the overload becomes an
output rather than the reason a solve failed. Leaving it `nothing` keeps the
hard rating.

The price is on the setup rather than on the edge because it is not a property
of a line. A conductor has a rating; what it costs to run past it is a statement
about how the question is being asked, like `monitored`, and the same network
priced two ways is two questions about one set of data.

# Fields
- `c_ener`: the cost of one per-unit of overload at one network index, which
  the objective weights like any other per-index cost — so with a `:weight` of
  the step duration it is a cost per per-unit-hour.
- `c_peak`: the cost of one per-unit of the **worst** overload of a period,
  charged once per period per state of the world. Zero, the default, writes no
  peak at all.

The two price different things and are meant to be used together or apart. An
overload that is small but constant and one that is brief but severe cost the
same per energy and are not the same event; a peak charge is what says so. It is
a cost that spans network indices, so it is paid through
[`horizon_cost`](@ref) rather than [`network_cost`](@ref) — unweighted by the
duration of a step, since a peak is not a rate, and weighted by the probability
of the contingency it occurs in, see [`period_weight`](@ref).

A non-zero `c_peak` needs a `:time` dimension to hold the periods, and the
periods themselves are declared on that dimension, see [`period_ids`](@ref).
With no grouping declared there is one period spanning the whole horizon, and a
peak charge is then a charge on the worst overload of the problem.
"""
Base.@kwdef struct OverloadPrice
    c_ener::Float64
    c_peak::Float64 = 0.0

    function OverloadPrice(c_ener, c_peak)
        for (name, price) in ((:c_ener, c_ener), (:c_peak, c_peak))
            price >= 0 ||
                throw(ArgumentError("an overload price of $price is negative, which pays the problem to overload an edge"))
            isfinite(price) ||
                throw(ArgumentError("an overload price of $price is not a way to write a hard rating, leave `overload` at `nothing` for that"))
        end
        return new(c_ener, c_peak)
    end
end

function Base.show(io::IO, op::OverloadPrice)
    print(io, "OverloadPrice(", op.c_ener, " per pu")
    iszero(op.c_peak) || print(io, ", ", op.c_peak, " per pu of peak")
    print(io, ")")
end

"""
    Redispatch(; monitored, control, exception, overload)

The choices a [`RedispatchProblem`](@ref) needs beyond the data: *which edges
are watched for congestion*, *which measures have to be decided before the
contingency rather than after it*, and *whether a rating is a bound or a price*.

Neither is a property of a component, which is why neither is a field on one. A
line is monitored because the operator watches it, and a generator acts
preventively because of how the problem is posed; the same network, redispatched
against a different set of monitored edges or a different split of preventive and
corrective measures, is a different question about the same data.

# Fields
- `monitored`: the identifiers of the edges whose rating is enforced, or
  `nothing` — the default — for every edge. Only the *rating* is affected; the
  angle difference limits of an edge hold whether it is monitored or not, since
  those are not congestion.
- `control`: the control mode every measure has unless `exception` says
  otherwise, either `:preventive` or `:corrective`.
- `exception`: the control mode of individual components, keyed by the
  `(family, id)` pairs [`switchable`](@ref) also uses, e.g.
  `(:unit, 3) => :corrective`.
- `overload`: an [`OverloadPrice`](@ref) making the rating of every monitored
  edge a priced slack, or `nothing` — the default — for a hard rating.

A **preventive** measure takes one value that has to serve every contingency: it
is set before anything happens and cannot be changed once it has. A
**corrective** measure is free per contingency: it is what the operator would do
*after* the outage, and it is the cheaper of the two precisely because it never
has to pay for a contingency that does not occur. See
[`fnct_rd_control`](@ref) for what the distinction adds to the
model.

Both are silent in a problem without a `:contingency` dimension: with a single
state there is nothing to be preventive about.

# Examples
```julia
julia> Redispatch(; monitored = [3, 7, 11])

julia> Redispatch(; control = :corrective,
                    exception = Dict((:unit, 1) => :preventive))

julia> Redispatch(; monitored = [3, 7], overload = OverloadPrice(; c_ener = 500.0))
```
"""
struct Redispatch
    monitored::Union{Nothing,Vector{Int}}
    control  ::Symbol
    exception::Dict{Tuple{Symbol,Int},Symbol}
    overload ::Union{Nothing,OverloadPrice}
end

function Redispatch(; monitored::Union{Nothing,AbstractVector{<:Integer}} = nothing,
                      control::Symbol = :preventive,
                      exception::AbstractDict{Tuple{Symbol,Int},Symbol} =
                          Dict{Tuple{Symbol,Int},Symbol}(),
                      overload::Union{Nothing,OverloadPrice,Real} = nothing)
    _check_control(control)
    for ((family, id), mode) in exception
        family in (:node, :edge, :unit) ||
            throw(ArgumentError("`$family` is not a component family, expected `:node`, `:edge` or `:unit`"))
        _check_control(mode)
    end

    return Redispatch(monitored === nothing ? nothing : sort!(unique(Int.(monitored))),
                      control, Dict{Tuple{Symbol,Int},Symbol}(exception),
                      overload isa Real ? OverloadPrice(; c_ener = overload) : overload)
end

_check_control(mode::Symbol) =
    mode in (:preventive, :corrective) ||
        throw(ArgumentError("`$mode` is not a control mode, expected `:preventive` or `:corrective`"))

function Base.show(io::IO, rd::Redispatch)
    print(io, "Redispatch(", rd.monitored === nothing ? "every edge monitored" :
                             "$(length(rd.monitored)) edge(s) monitored",
          ", ", rd.control)
    isempty(rd.exception) || print(io, " with $(length(rd.exception)) exception(s)")
    if rd.overload !== nothing
        print(io, ", overload at ", rd.overload.c_ener, " per pu")
        iszero(rd.overload.c_peak) ||
            print(io, " and ", rd.overload.c_peak, " per pu of peak")
    end
    print(io, ")")
end

"""
    redispatch_setup(nm)

The [`Redispatch`](@ref) of a model, taken from `nm.ext[:redispatch]` and
defaulting to `Redispatch()`.

Put one there through the `ext` keyword of [`instantiate_model`](@ref), or hand
one to [`solve_rd`](@ref).
"""
redispatch_setup(nm::NetworkModel) = get!(() -> Redispatch(), nm.ext, :redispatch)::Redispatch

################################################################################
# Redispatch — monitored edges                                                 #
################################################################################

"""
    is_monitored(nm, e)

Whether the rating of edge `e` is enforced.

Every edge is monitored in every problem but a [`RedispatchProblem`](@ref), and
there too unless its [`Redispatch`](@ref) names a subset. This is the one hook
the shared rating helpers consult, so restricting the monitored set restricts it
for every edge type and both formulations at once.
"""
is_monitored(::NetworkModel, ::Int) = true

function is_monitored(nm::NetworkModel{P,F}, e::Int
                     ) where {P<:RedispatchProblem,F<:AbstractFormulationType}
    set = redispatch_setup(nm).monitored

    return set === nothing || insorted(e, set)
end

"the identifiers of the in-service edges of `nm` whose rating is enforced at network index `nw`"
monitored_edges(nm::NetworkModel; nw::Int = nw_id_default(nm)) =
    [e for e in topology(nm; nw).edge if is_monitored(nm, e)]

"""
    overload_price(nm)

The [`OverloadPrice`](@ref) the rating of a monitored edge is relaxed against,
or `nothing` where the rating is a hard bound.

The companion of [`is_monitored`](@ref): that one says *whether* a rating is
enforced, this one says *how*. Both are consulted by the shared rating helpers,
so a price set once applies to every edge type and both formulations.

A rating and a price are not two ways of writing the same constraint — one is a
bound the solver may not cross, the other is a variable it pays for — so a model
holds one shape or the other, chosen here rather than by making the price
infinite. There is no infinite price a solver can be handed.
"""
overload_price(::NetworkModel) = nothing

overload_price(nm::NetworkModel{P,F}) where {P<:RedispatchProblem,F<:AbstractFormulationType} =
    redispatch_setup(nm).overload

################################################################################
# Redispatch — preventive and corrective measures                              #
################################################################################

"""
    control_mode(nm, family, id)

The control mode of component `id` of `family`, either `:preventive` or
`:corrective`. See [`Redispatch`](@ref).
"""
function control_mode(nm::NetworkModel, family::Symbol, id::Int)
    rd = redispatch_setup(nm)

    return get(rd.exception, (family, id), rd.control)
end

"whether a component has to take one setting that serves every contingency"
is_preventive(nm::NetworkModel, family::Symbol, id::Int) =
    control_mode(nm, family, id) === :preventive

"whether a component may take a different setting per contingency"
is_corrective(nm::NetworkModel, family::Symbol, id::Int) =
    control_mode(nm, family, id) === :corrective

"""
    is_held(nm, family, id; nw)

Whether component `id` of `family` takes, at network index `nw`, the setting it
takes in the base case: it is preventive, `nw` is not itself the base case, and
the component is in service in the base case too. Always `false` where there is
no redispatch, or only one contingency.

A held measure is tied to the base case by [`fnct_rd_control`](@ref),
so every row that only restricts its setting is already implied there. A
component builds none of them again at a network index where this is `true`:
written twice, such rows are dependent, which a solver can stop on.

A measure that is a binary variable is not tied at all: the component reuses the
variable of the base case, since a copy tied to it is one more variable for a
mixed-integer solver to branch on, for the same decision.
"""
is_held(::NetworkModel, ::Symbol, ::Int; nw::Int) = false

function is_held(nm::NetworkModel{P}, family::Symbol, id::Int; nw::Int
                ) where {P<:RedispatchProblem}
    has_dim(nm, :contingency) && dim_length(nm, :contingency) > 1 || return false
    is_first_id(nm, nw, :contingency) && return false
    is_preventive(nm, family, id) || return false

    return insorted(id, getproperty(topology(nm; nw = first_id(nm, nw, :contingency)), family))
end

"""
    redispatch_controls(nm, T)

The variable keys of component type `T` that a **preventive** measure holds
equal across the contingencies, as a tuple of symbols, and `()` for a type that
is no measure at all.

This is the single dispatch point [`fnct_rd_control`](@ref) walks,
so an extension package that adds a controllable component gets it into the
preventive-corrective split by giving it one method. The keys depend on the
formulation as well as on the type: a [`Transformer`](@ref) carries the ratio of a
winding as `(:t_magn, :t_real, :t_imag)` in the current based formulation and as `(:t_angl,)` in
the linearized one.

A key may name a variable that belongs to one terminal of an edge, registered
under an [`Arc`](@ref); each of those is held on its own.
"""
redispatch_controls(::NetworkModel, ::Type{T}) where {T<:AbstractComponent} = ()

################################################################################
# Redispatch — the price of a measure                                          #
################################################################################

"""
    redispatch_cost(nm, T, id; nw)

What moving component `id` of type `T` away from its market schedule costs at
network index `nw`, as a JuMP expression or a number.

Zero unless the type says otherwise, which is what makes a measure *non-costly*:
a [`Transformer`](@ref) is free to move and simply has no method here, while an
[`AbstractGenerator`](@ref) and an [`AbstractStorage`](@ref) price the volumes
they moved. [`objective_redispatch_cost`](@ref) sums this over every registered
edge and unit type.
"""
redispatch_cost(::NetworkModel, ::Type{T}, ::Int; nw::Int) where {T<:AbstractComponent} = 0.0
