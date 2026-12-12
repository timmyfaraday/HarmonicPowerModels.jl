################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/core/model.jl                                                          #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

################################################################################
# NetworkModel                                                                 #
################################################################################

"""
    NetworkModel{P,F}

An optimization model of a power system, parameterized by a problem type
`P <: AbstractProblemType` and a formulation type `F <: AbstractFormulationType`.

The pair `(P, F)` is what selects the variables, the constraints and the
objective: every variable, constraint and objective function in this package is
a method that dispatches on `NetworkModel{P,F}`. `P` decides *which question is
asked* — which degrees of freedom are free and which are fixed, what is
minimized — and `F` decides *in which variables the physics are written*.

# Fields
- `data`: the [`NetworkData`](@ref) the model is built from.
- `model`: the `JuMP.Model`.
- `var`, `con`, `expr`: the variables, constraints and expressions of the model,
  keyed first by network index and then by name.
- `sol`: the solution, populated by [`optimize_model!`](@ref).
- `nws`: the sorted network indices of `data`.
- `ext`: free-form storage, the caller's: what an extension keeps in a model,
  and the [`Redispatch`](@ref) a redispatch problem is posed with. Nothing else
  in the package writes into it.
- `registered`: the constraints [`constrain!`](@ref) has added, keyed by network
  index, name and id, see [`registered_constraints`](@ref).
- `building`: whether [`instantiate_model`](@ref) is building the model for the
  first time, which is when [`constrain!`](@ref) refuses an id it has already
  been given.
- `debug_mode`: whether the variables and the constraints are given names, see
  [`instantiate_model`](@ref).
"""
mutable struct NetworkModel{P<:AbstractProblemType,F<:AbstractFormulationType}
    data ::NetworkData
    model::JuMP.Model
    var  ::Dict{Int,Dict{Symbol,Any}}
    con  ::Dict{Int,Dict{Symbol,Any}}
    expr ::Dict{Int,Dict{Symbol,Any}}
    sol  ::Dict{String,Any}
    nws  ::Vector{Int}
    ext  ::Dict{Symbol,Any}
    registered::Dict{Tuple{Int,Symbol,Any},Tuple{JuMP.ConstraintRef,JuMP.ScalarConstraint}}
    building::Bool
    debug_mode::Bool
end

"the problem type of a network model"
problem_type(::NetworkModel{P,F}) where {P,F} = P

"the formulation type of a network model"
formulation_type(::NetworkModel{P,F}) where {P,F} = F

function Base.show(io::IO, nm::NetworkModel{P,F}) where {P,F}
    print(io, "NetworkModel{$P, $F}(", nm.data.name, ", ", length(nm.nws),
          " network ", length(nm.nws) == 1 ? "index" : "indices", ")")
end

################################################################################
# Model registry                                                               #
################################################################################

const _MODELS = Vector{Tuple{Any,Any}}()
const _MODELS_LOCK = ReentrantLock()

"""
    register_model!(P, F)

Record that a [`build_model!`](@ref) method exists for problem type `P` and
formulation type `F`, so that an unsupported combination can report what is
available.
"""
function register_model!(P, F)
    lock(_MODELS_LOCK) do
        (P, F) in _MODELS || push!(_MODELS, (P, F))
    end
    return nothing
end

"the `(problem, formulation)` combinations that have a model builder"
implemented_models() = copy(_MODELS)

################################################################################
# Accessors                                                                    #
################################################################################

"the sorted network indices of a model, optionally filtered by coordinates"
nw_ids(nm::NetworkModel; kwargs...) = isempty(kwargs) ? nm.nws : nw_ids(nm.data; kwargs...)

"the default network index of a model, i.e., its first one"
nw_id_default(nm::NetworkModel) = first(nm.nws)

"the system power base, in MVA"
s_base_mva(nm::NetworkModel) = nm.data.s_base_mva

for f in (:dim_names, :has_dim, :dim_position, :coordinates, :dim_prop, :dim_meta,
          :similar_ids, :similar_id, :first_id, :last_id, :is_first_id, :is_last_id,
          :prev_id, :next_id, :prev_ids, :next_ids,
          :period_id, :period_ids, :is_first_period_id, :is_last_period_id,
          :period_count,
          :nw_value, :nw_values, :nw_vector, :nw_component)
    @eval $f(nm::NetworkModel, args...; kwargs...) = $f(dimension(nm), args...; kwargs...)
end
dim_length(nm::NetworkModel, args...) = dim_length(dimension(nm), args...)

"the extended graph of a model, of which there is one however many network indices"
network(nm::NetworkModel) = nm.data.net

"the [`Dimension`](@ref) of a model"
dimension(nm::NetworkModel) = nm.data.net.dim

"the components of a model, as stored, which may hold [`NetworkVector`](@ref) fields"
nodes(nm::NetworkModel) = nodes(network(nm))
edges(nm::NetworkModel) = edges(network(nm))
units(nm::NetworkModel) = units(network(nm))

# a component of the model, resolved at network index `nw`, see `node(net, i; nw)`
for f in (:node, :edge, :unit)
    @eval $f(nm::NetworkModel, i::Int; nw::Int = nw_id_default(nm)) = $f(network(nm), i; nw)
end

for f in (:node_arcs, :node_units, :edge_arcs)
    @eval $f(nm::NetworkModel, i::Int; nw::Int = nw_id_default(nm)) = $f(network(nm), i; nw)
end

"the [`Topology`](@ref) of a model at network index `nw`"
topology(nm::NetworkModel; nw::Int = nw_id_default(nm)) = topology(network(nm); nw)

"the [`islands`](@ref) of a model at network index `nw`"
islands(nm::NetworkModel; kwargs...) = islands(network(nm); kwargs...)

"the arcs of a model at network index `nw`"
arcs(nm::NetworkModel; nw::Int = nw_id_default(nm)) = arcs(network(nm); nw)

"sorted identifiers of the in-service components of type `T` at network index `nw`"
ids(nm::NetworkModel, ::Type{T}; nw::Int = nw_id_default(nm)) where {T<:AbstractComponent} =
    ids(network(nm), T; nw)

"sorted arcs of the in-service edges of type `T` at network index `nw`"
arcs(nm::NetworkModel, ::Type{T}; nw::Int = nw_id_default(nm)) where {T<:AbstractEdge} =
    arcs(network(nm), T; nw)

"""
    var(nm[, key[, idx]]; nw)
    con(nm[, key[, idx]]; nw)
    expr(nm[, key[, idx]]; nw)

The variables, constraints and expressions of `nm` at network index `nw`: the
whole dictionary, the container registered under `key`, or a single entry of it.

Assign a container by writing into the dictionary, e.g.,
`var(nm; nw = n)[:v_real] = ...`.
"""
function var end

"see [`var`](@ref)"
function con end

"see [`var`](@ref)"
function expr end

for (f, fld) in ((:var, :var), (:con, :con), (:expr, :expr))
    @eval begin
        $f(nm::NetworkModel; nw::Int = nw_id_default(nm)) = nm.$fld[nw]
        $f(nm::NetworkModel, key::Symbol; nw::Int = nw_id_default(nm)) = nm.$fld[nw][key]
        $f(nm::NetworkModel, key::Symbol, idx; nw::Int = nw_id_default(nm)) = nm.$fld[nw][key][idx]
    end
end

"the solution of a model, populated by [`optimize_model!`](@ref)"
solution(nm::NetworkModel) = nm.sol

"""
    _value(x)

The value of a quantity that may be a number or something JuMP has solved for.

Component data reaches the solution builder either as a number, when the problem
fixed it, or as a variable, when the problem chose it. A tap ratio and the demand
of a flexible load are both.
"""
_value(x::Real) = float(x)
_value(x) = JuMP.value(x)

################################################################################
# Pipeline                                                                     #
################################################################################

"""
    instantiate_model(data, P, F; jump_model = JuMP.Model(), build = true,
                      ext = Dict{Symbol,Any}(), islanding = :error, schedule = true,
                      debug_mode = false)

Create a [`NetworkModel`](@ref) for problem type `P` and formulation type `F`,
and build it unless `build = false`.

`data` may be a [`NetworkData`](@ref) or the path of a file that
[`parse_file`](@ref) understands.

Before it builds, the model refuses a network it cannot pose a sensible problem
over, see [`check_islands`](@ref): an island that has load but nothing to supply
it, and, unless `islanding = :allow`, a free switch whose opening would split an
island. It refuses storage that holds more than it can, see
[`check_storage`](@ref), and, in a redispatch, a market schedule the unit cannot
follow; `schedule = false` leaves the schedule unchecked, as a window of a
rolling horizon does, which starts from what the window before it left and not
from where the schedule starts. A network with none of that is built as before.

`ext` is **copied**, not held: a model may write into its own, as an extension
does, and two models handed the same dictionary would write over each other.
That is not hypothetical; it is what a rolling horizon does, building one model
per window from one setup.

In `debug_mode` the variables and the constraints are named from their network
index, key and id, `1_p_gen[3]` and `2_i_term_real[4,1]`, an id that is a tuple
flattened, which a solver log, `print(model)` and an LP file show. By default
nothing is named and `jump_model` is set to build no names, whatever it was
given with: on a real step-3 window of a rolling redispatch, 249,118 variables and
274,523 constraints, that is 29 % off the time to build the model and 44 % off what
it allocates. `debug_mode = true` sets it to build them. Every solve takes it, as it
takes `jump_model`: `solve_model`, `solve_lf`, `solve_opf`, `solve_rd`,
`solve_rolling_horizon` and `solve_zorba`.

# Examples
```julia
julia> nm = instantiate_model("case14.m", LoadFlowProblem, IVRFormulation);
```
"""
function instantiate_model(data::NetworkData, ::Type{P}, ::Type{F};
                           jump_model::JuMP.Model = JuMP.Model(),
                           build::Bool = true,
                           ext::Dict{Symbol,Any} = Dict{Symbol,Any}(),
                           islanding::Symbol = :error,
                           schedule::Bool = true,
                           debug_mode::Bool = false
                          ) where {P<:AbstractProblemType,F<:AbstractFormulationType}
    build && check_islands(data; islanding, decide = _decides(P))
    build && check_storage(data; dispatch = P <: AbstractDispatchProblem,
                           schedule = schedule && P <: RedispatchProblem)
    JuMP.set_string_names_on_creation(jump_model, debug_mode)

    nws = nw_ids(data)
    nm  = NetworkModel{P,F}(data, jump_model,
                            Dict(n => Dict{Symbol,Any}() for n in nws),
                            Dict(n => Dict{Symbol,Any}() for n in nws),
                            Dict(n => Dict{Symbol,Any}() for n in nws),
                            Dict{String,Any}(), nws, copy(ext),
                            Dict{Tuple{Int,Symbol,Any},
                                 Tuple{JuMP.ConstraintRef,JuMP.ScalarConstraint}}(), false,
                            debug_mode)
    if build
        nm.building = true
        try
            build_model!(nm)
        finally
            nm.building = false
        end
    end

    return nm
end

instantiate_model(file::AbstractString, P::Type, F::Type; kwargs...) =
    instantiate_model(parse_file(file), P, F; kwargs...)

"""
    build_model!(nm)

Populate the JuMP model of `nm` with the variables, constraints and objective
selected by its problem type and formulation type.

Methods live in `src/prob/`, one per problem type, and are registered with
[`register_model!`](@ref).
"""
function build_model!(nm::NetworkModel{P,F}) where {P,F}
    available = isempty(_MODELS) ? "    (none)" :
        join(("    $p with $f" for (p, f) in _MODELS), "\n")
    error("""
          HarmonicPowerModels has no model builder for
              problem type     : $P
              formulation type : $F
          Implemented combinations are:
          $available
          """)
end

"""
    optimize_model!(nm, optimizer; solution_processors = [], solution_indices = nw_ids(nm), report = (;))

Attach `optimizer`, solve the model, and store the solution in `nm.sol`.

`solution_indices` are the network indices the solution is built for, all of
them by default, and `report` the components it holds, all of them by default,
see [`build_solution`](@ref).

A solved model is handed to [`refine!`](@ref), and solved again for as long as it
changes, at most eight times: a storage unit that asks to be kept from charging and
discharging at once, see [`Exclusion`](@ref), is kept from it where the solution
did. `solve_time` is the whole of it, and the solution has a `"relaxation_gap"`, what
the refined objective is above the first one, where there was anything to refine.

Each entry of `solution_processors` is called as `f(nm, nm.sol)` after the
solution has been assembled.
"""
function optimize_model!(nm::NetworkModel, optimizer; solution_processors = [],
                         solution_indices::AbstractVector{Int} = nm.nws,
                         report::NamedTuple = (;))
    if JuMP.mode(nm.model) != JuMP.DIRECT && JuMP.backend(nm.model).optimizer === nothing
        JuMP.set_optimizer(nm.model, optimizer)
    end

    start = time()
    JuMP.optimize!(nm.model)
    first_objective = _solved(nm) ? JuMP.objective_value(nm.model) : NaN

    rounds = 0
    while _solved(nm) && refine!(nm)
        rounds += 1
        rounds <= _REFINE_ROUNDS ||
            error("the model still asks to be refined after $_REFINE_ROUNDS rounds")
        JuMP.optimize!(nm.model)
    end
    elapsed = time() - start

    nm.sol = build_solution(nm; nws = solution_indices, report)
    nm.sol["solve_time"] = elapsed
    rounds > 0 && _solved(nm) &&
        (nm.sol["relaxation_gap"] = JuMP.objective_value(nm.model) - first_objective)
    for f in solution_processors
        f(nm, nm.sol)
    end

    return nm.sol
end

const _REFINE_ROUNDS = 8

"whether the last solve of `nm` returned a feasible point"
_solved(nm::NetworkModel) = JuMP.primal_status(nm.model) == JuMP.FEASIBLE_POINT

"""
    refine!(nm)

Change a solved model where its solution is not yet the answer to what it was
asked, and return whether it changed, which is the model's way of asking to be
solved again. [`optimize_model!`](@ref) calls it after every solve.

It asks each unit type, `refine!(nm, T)`, and a type that has nothing to refine
says no, which is every type but [`AbstractStorage`](@ref): a storage unit with an
`exact` that is not `RELAXED` is kept from charging and discharging at once, see
[`Exclusion`](@ref). An extension type whose solution has to be checked after the
solve and tightened where it fails adds a method for itself.

A model that changed holds variables and rows its first build did not write, so it is
not updated for another window: [`solve_rolling_horizon`](@ref) builds the next one again.
"""
function refine!(nm::NetworkModel)
    changed = false
    for T in unit_types()
        changed |= refine!(nm, T)
    end

    return changed
end

refine!(::NetworkModel, ::Type) = false

"""
    solve_model(data, P, F, optimizer; kwargs...)

Instantiate, build and solve a model in one call, and return its solution.

`data` may be a [`NetworkData`](@ref) or the path of a file that
[`parse_file`](@ref) understands. Keyword arguments are split between
[`instantiate_model`](@ref) and [`optimize_model!`](@ref); `report` and
`solution_processors` go to the second.

# Examples
```julia
julia> using Ipopt

julia> result = solve_model("case14.m", LoadFlowProblem, IVRFormulation, Ipopt.Optimizer);
```
"""
function solve_model(data::NetworkData, ::Type{P}, ::Type{F}, optimizer;
                     solution_processors = [], report::NamedTuple = (;), kwargs...
                    ) where {P<:AbstractProblemType,F<:AbstractFormulationType}
    nm = instantiate_model(data, P, F; kwargs...)

    return optimize_model!(nm, optimizer; solution_processors, report)
end

solve_model(file::AbstractString, P::Type, F::Type, optimizer; kwargs...) =
    solve_model(parse_file(file), P, F, optimizer; kwargs...)
