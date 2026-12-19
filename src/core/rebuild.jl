################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/core/rebuild.jl                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
# v0.4.0 - unused formulation tags and stepped taps cut                        #
################################################################################

# A model built for one set of data is very nearly the model the next set
# needs: the same variables, the same constraints between them, and different
# numbers in them. Throwing it away and building it again is most of what a
# sequence of solves spends its time on, and it throws away the solver's basis.
#
# Rather than carry a second set of methods that write those numbers into an
# existing model — one per component per formulation, to be kept in step with
# the ones that built it — the builders themselves do both. Every constraint and
# every variable goes in through one of the two functions below, which add on
# first sight and update on second. Running `build_model!` again against new
# data is then the update, and there is no second description of the model to
# drift away from the first.

################################################################################
# Constraints                                                                  #
################################################################################

"""
    constrain!(nm, key, id, constraint; nw)

Add `constraint` under `(key, id)` at network index `nw`, or, where one is
already registered there, replace its function and its set in place.

`constraint` is what `JuMP.@build_constraint` returns — the same expression a
`JuMP.@constraint` would have written, held rather than added — so a call site
reads as it did before:

```julia
constrain!(nm, :cstr_node_balance, (i, :real),
           JuMP.@build_constraint(sum(i_term_real[a] for a in A) == sum(i_unit_real[u] for u in U)); nw)
```

Replacing rather than deleting and re-adding is the whole point. The row keeps
its place in the solver's problem, so a simplex basis stays valid across the
change and the next solve starts from the last one instead of from scratch.

`id` is anything hashable, and a component that writes several constraints
should distinguish them — `(e, :from)` and `(e, :to)` rather than `e` twice.
Giving two different constraints the same `id` in the first build of a model,
the one [`instantiate_model`](@ref) makes, raises an `ArgumentError`. Later it
replaces: a builder is the same code in every pass, so what is written once in
the first is written once in each, and a constraint written again by hand after
the build is meant to replace the one it names.

The register this keeps is its own, the `registered` field of the model, and is
not `con`.
`con` is what a component chooses to publish about itself and is keyed however
that component finds useful; this has to be keyed by what makes a constraint
*the same constraint* between one build and the next, which is a different
question with a different answer. Keeping them apart also means nothing that
already reads `con` sees any of this.

In `debug_mode` the constraint is named from its network index, key and id,
`1_<key>[<id>]` with the id flattened, see [`instantiate_model`](@ref); by default it
is not named.
"""
function constrain!(nm::NetworkModel, key::Symbol, id, c::JuMP.ScalarConstraint; nw::Int)
    store = registered_constraints(nm)
    entry = get(store, (nw, key, id), nothing)

    if entry === nothing
        ref = nm.debug_mode ? JuMP.add_constraint(nm.model, c, _constraint_name(nw, key, id)) :
                              JuMP.add_constraint(nm.model, c)
        store[(nw, key, id)] = (ref, c)
        return ref
    end

    nm.building &&
        throw(ArgumentError("the constraint $(repr(id)) of $(repr(key)) at network index $nw " *
                            "is written twice in one build. Give each constraint of a " *
                            "component its own id, as in `(e, :from)` and `(e, :to)`."))

    ref, last = entry
    backend   = JuMP.backend(nm.model)
    index     = JuMP.index(ref)
    changed   = false

    # most of what a model is asked is what it was last asked. Writing a
    # row the solver already holds costs more than adding one, so the ones that
    # did not move are left alone — which is the difference between this being
    # worth doing and not
    if last.func != c.func
        MOI.set(backend, MOI.ConstraintFunction(), index, JuMP.moi_function(c.func))
        changed = true
    end
    if last.set != c.set
        MOI.set(backend, MOI.ConstraintSet(), index, c.set)
        changed = true
    end
    changed && (store[(nw, key, id)] = (ref, c))

    return ref
end

"""
    registered_constraints(nm)

What [`constrain!`](@ref) has registered, keyed by `(nw, key, id)`, as the
constraint reference paired with the last function and set written into it.

The second half of the pair is what makes an update cheap: it says what the
solver is already holding, so a constraint that has not moved between one build
and the next is recognised and skipped.
"""
registered_constraints(nm::NetworkModel) = nm.registered

################################################################################
# Variables                                                                    #
################################################################################

"""
    variable!(nm, key, id; nw, start, lower, upper, fix, binary)

The variable registered under `(key, id)` at network index `nw`, created on
first sight and returned as it is on second — with its bounds brought to what
the arguments say either way.

In `debug_mode` it is named from its key and its id, `1_p_gen[3]` and `2_t_real[4,1]`
for terminal 1 of edge 4, see [`instantiate_model`](@ref).

`id` is what tells one variable of `key` from another: the identifier of a
component, or an [`Arc`](@ref) where the variable belongs to one terminal of an
edge, as the ratio of one winding of a transformer does. The variables of a `key`
are all keyed the same way, by the type of the first `id` given. A key that
already holds variables keyed by another type, or an array made by
[`variables!`](@ref), raises an `ArgumentError`: a key names one set of
variables.

Only the bounds are updated, because only the bounds are data. Which variables
exist is structure, and a model is updated rather than rebuilt exactly when the
structure has not changed, see [`same_structure`](@ref).

`binary` makes the variable created on first sight a binary one. Being integer is
structure just as being there at all is, so a second call leaves it as it is. `fix`
pins a binary variable like any other and releases it with its integrality intact:
a problem that fixes it and one that leaves it free build the same model.

`lower` and `upper` are dropped where they are `nothing` or not finite, so a
limit that was `1.0` in one build and `Inf` in the next leaves the variable
free rather than bounded by infinity. `fix` pins the variable outright, as a
load flow does to a generator setpoint, and releases it where it is `nothing`.
"""
function variable!(nm::NetworkModel, key::Symbol, id; nw::Int,
                   start = nothing, lower = nothing, upper = nothing, fix = nothing,
                   binary::Bool = false)
    store = get!(() -> Dict{typeof(id),JuMP.VariableRef}(), var(nm; nw), key)
    store isa Dict{typeof(id),JuMP.VariableRef} ||
        throw(_key_taken(key, nw, store, "variables keyed by $(typeof(id))"))
    v     = get(store, id, nothing)

    if v === nothing
        v = JuMP.@variable(nm.model, base_name = nm.debug_mode ? _variable_name(nw, key, id) : "")
        binary && JuMP.set_binary(v)
        start === nothing || JuMP.set_start_value(v, start)
        store[id] = v
    end

    return bound!(v; lower, upper, fix)
end

"""
    _variable_name(nw, key, id)

The name of the variable `key` of `id` at network index `nw`: `1_p_gen[3]` for a
component and `2_t_real[4,1]` for terminal 1 of edge 4.
"""
_variable_name(nw::Int, key::Symbol, id) = "$(nw)_$(key)[$id]"
_variable_name(nw::Int, key::Symbol, a::Arc) = "$(nw)_$(key)[$(a.edge),$(a.terminal)]"

"""
    _constraint_name(nw, key, id)

The name of the constraint `key` of `id` at network index `nw`, the id flattened:
`1_<key>[3]` for a component, `1_<key>[3,real]` for a part of it, `1_<key>[4,1,max]` for
a bound of terminal 1 of edge 4 and `1_<key>[1,2,3,max]` for one of a loop of edges 1, 2 and 3.
"""
_constraint_name(nw::Int, key::Symbol, id) = string(nw, "_", key, "[", join(_id_parts(id), ","), "]")

"the parts of a component id in a constraint name"
_id_parts(id) = (id,)
_id_parts(a::Arc) = (a.edge, a.terminal)
_id_parts(t::Tuple) = Iterators.flatten(_id_parts(x) for x in t)

"""
    variable_container!(nm, keys...; nw, idtype = Int)

Make sure the container registered under each of `keys` at network index `nw`
exists, and return the last of them. `idtype` is what its variables are keyed by,
`Int` for a component and `Arc` for a variable that belongs to a terminal. A key
that already holds variables keyed by another type raises an `ArgumentError`.

[`variable!`](@ref) creates a container as it puts the first variable in it,
which leaves the container missing where a type has no components at this
network index. Code that reaches for the whole container before looping — the
limits of a phase shifter, say — would then find nothing rather than nothing to
do, so a caller that does declares its containers up front.
"""
function variable_container!(nm::NetworkModel, keys::Symbol...; nw::Int, idtype::Type = Int)
    container = nothing
    for key in keys
        container = get!(() -> Dict{idtype,JuMP.VariableRef}(), var(nm; nw), key)
        container isa Dict{idtype,JuMP.VariableRef} ||
            throw(_key_taken(key, nw, container, "variables keyed by $idtype"))
    end

    return container
end

"""
    variables!(nm, key, indices; nw, start)

The container of variables registered under `key` at network index `nw`, one per
entry of `indices`, created on first sight and returned untouched on second. A
key that already holds a dictionary of variables, or an array over other
`indices`, raises an `ArgumentError`: a key names one set of variables. Its
variables are named `1_v_real[3]` in `debug_mode`, as those of [`variable!`](@ref) are.

The counterpart of [`variable!`](@ref) for the containers a whole index set
shares — the node voltages, the terminal flows, the unit injections. None of
them carries a bound that the data can move, so there is nothing to bring up to
date; where a caller does bound them, as a dispatch problem bounds a voltage by
the magnitude limit of its node, it does so through [`bound!`](@ref).
"""
function variables!(nm::NetworkModel, key::Symbol, indices; nw::Int, start = _ -> 0.0)
    existing = get(var(nm; nw), key, nothing)
    if existing !== nothing
        _holds(existing, indices) ||
            throw(_key_taken(key, nw, existing, "one variable per entry of an index set " *
                                                "of $(length(indices)) entries"))
        return existing
    end

    v = JuMP.@variable(nm.model, [i in indices],
                       base_name = nm.debug_mode ? "$(nw)_$(key)" : "")
    for i in indices
        JuMP.set_start_value(v[i], start(i))
    end

    return var(nm; nw)[key] = v
end

"""
    bound!(v; lower, upper, fix)

Bring the bounds of variable `v` to what the arguments say, adding, moving and
removing them as needed, and return `v`.

A bound that is `nothing` or not finite is removed rather than set to infinity,
which is what lets a limit come and go between two builds of a model without
the variable being left pinned by the one it had before.
"""
function bound!(v::JuMP.VariableRef; lower = nothing, upper = nothing, fix = nothing)
    if fix !== nothing
        JuMP.fix(v, fix; force = true)
        return v
    end
    JuMP.is_fixed(v) && JuMP.unfix(v)

    _bound!(v, lower, JuMP.has_lower_bound, JuMP.set_lower_bound, JuMP.delete_lower_bound)
    _bound!(v, upper, JuMP.has_upper_bound, JuMP.set_upper_bound, JuMP.delete_upper_bound)

    return v
end

# a key names one set of variables. `var` is keyed by `Symbol`, shared by the
# package and every extension, and a key asked for again with another index set
# used to hand back the container already there, or fail far from the cause
"the error of asking for the variable `key` at `nw` as `asked` while it names `held`"
function _key_taken(key, nw, held, asked)
    return ArgumentError("the variable key $(repr(key)) already names $(_describe(held)) " *
                         "at network index $nw, and is asked for as $asked. A key names " *
                         "one set of variables: an extension prefixes its keys with its " *
                         "own name.")
end

"a description of the container `held`, for an error"
_describe(held::AbstractDict) = "variables keyed by $(keytype(held))"
_describe(held::AbstractArray) =
    "one variable per entry of an index set of $(length(held)) entries"
_describe(held) = "a $(typeof(held))"

"whether the container `existing` held under a key is the one `indices` would give; a sparse container is not compared, nothing in the package builds one"
function _holds(existing, indices)
    existing isa AbstractDict && return false
    existing isa AbstractArray || return true

    return ndims(existing) == 1 && only(axes(existing)) == indices
end

"set the bound of `v` to `value` by `set`, or remove it by `delete` where `value` is `nothing` or not finite"
function _bound!(v, value, has, set, delete)
    if value === nothing || !isfinite(value)
        has(v) && delete(v)
    else
        set(v, value)
    end

    return nothing
end

################################################################################
# Building a model again                                                       #
################################################################################

"""
    update_model!(nm, data)

Point `nm` at `data` and build it again, which updates it rather than adding to
it, and return `nm`.

Every variable and constraint goes in through [`variable!`](@ref) or
[`constrain!`](@ref), which find what is already registered and bring it up to
date instead of making a second one. So this is [`build_model!`](@ref), run a
second time, against different numbers.

`data` must give a model of the same **shape** — the same variables, the same
constraints between them — which is [`same_structure`](@ref) asked of every
network index. Nothing here checks that, because the caller is in a position to
know it cheaply and this is not: handing in data of a different shape leaves the
model holding constraints belonging to the data it had before, silently.
"""
function update_model!(nm::NetworkModel, data::NetworkData)
    nw_ids(data) == nm.nws ||
        throw(ArgumentError("this model is posed over network indices $(nm.nws) and the " *
                            "data given is over $(nw_ids(data)); a model is updated in " *
                            "place only by data of the same shape"))

    nm.data = data
    build_model!(nm)

    return nm
end
