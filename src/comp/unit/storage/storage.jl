################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/comp/unit/storage/storage.jl                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

export AbstractStorage, Storage, inflow
export Exclusion, RELAXED, EXACT, FROZEN
export AbstractTerminal, Pin, Cyclic, Floor, Value, Soft, Quad
export check_storage, scheduled_energy, energy_at
export variable_storage_active!, variable_storage_reactive!, variable_stor_terminal!
export fnct_stor_cycle!, fnct_stor_final_energy!, fnct_stor_range!

################################################################################
# Storage — data                                                               #
################################################################################

"""
    AbstractStorage <: AbstractUnit

A unit that can both inject and withdraw active power, subject to the energy it
holds.

What makes storage its own kind of unit is not that it does both — a generator
with a negative lower bound does too — but that what it can do at one network
index depends on what it did at the others. Its state of charge is carried from
one time step to the next, which makes it the second component, with
[`FlexibleLoad`](@ref), whose constraints span network indices.

# What a subtype has to carry

Everything but the state of charge balance is written against fields rather than
against [`Storage`](@ref), so a subtype gets the variables, the injection, the
cycle limit, the energy target, the costs, the redispatch split, the solution
and the rolling horizon by declaring them:

| field | what reads it |
|:------|:--------------|
| `id`, `name`, `node`, `status`, `ext` | every component |
| `p_set`, `q_set` | the power flow setpoint and the market schedule |
| `e_max`, `e_min`, `e_init`, `e_fin` | the state of charge, its bounds and its ends |
| `terminal` | what the end of the horizon asks, see [`AbstractTerminal`](@ref) |
| `p_chg_max`, `p_dch_max` | the bounds on the charge and discharge |
| `η_chg`, `η_dch` | the balance |
| `exact` | [`refine!`](@ref), which keeps charging and discharging at once out |
| `k_cycl_max`, `e_cycl_init` | [`fnct_stor_cycle!`](@ref), [`initial_state`](@ref) |
| `c_chg`, `c_dch`, `c_cycl` | [`dispatch_cost`](@ref), [`redispatch_cost`](@ref) |
| `c_up`, `c_dn` | [`redispatch_cost`](@ref) |
| `h_cur` | [`fnct_stor_range!`](@ref) |
| `q_min`, `q_max` | the reactive power, where the formulation has any |
| `s_max` | the converter limit, a row where it is finite |

What a subtype adds on top is its own, and the one thing it is expected to
override is [`inflow`](@ref), for energy that reaches the unit from outside the
model.
"""
abstract type AbstractStorage <: AbstractUnit end

"""
    Exclusion

How a [`Storage`](@ref) unit is kept from charging and discharging at once, which
nothing in its constraints forbids:

- `RELAXED`: not at all, and no integers. This is exact where the unit's own prices
  cover what a node pays to take a unit off the network, `η_chg c_dch + c_chg / η_dch >=
  (1 / η_dch - η_chg) |λ|`, and a unit that falls short of it is warned about.
- `EXACT`: the optimum. The model is solved, every unit-step that charges and
  discharges at once gets a binary `z_stor` and two rows, `p_chg <= p_chg_max z`
  and `p_dch <= p_dch_max (1 - z)`, and it is solved again, until none is left.
  A model that did this is mixed-integer: it has no duals, and in the current based
  formulation it needs a solver for nonconvex mixed-integer programs.
- `FROZEN`: feasible, not optimal. The direction of each such unit-step is fixed, the
  smaller of the two sides to zero, and the model is solved again, until none is left.
  It is the same kind of problem as before and keeps its duals.

A `Bool` is accepted where an `Exclusion` is, as it is for a [`TapMode`](@ref):
`false` is `RELAXED` and `true` is `EXACT`. `EXACT` and `FROZEN` need finite ratings,
which what is excluded is measured against.

What is solved is a problem with losses on both sides and a price on moving energy: with
losses, a unit in a step that charges and discharges at once burns what it holds, and
where a node pays to have energy taken off — a [`Renewable`](@ref) that is curtailed at a
price, a generator that pays to run — the relaxation is paid to do it.
"""
@enum Exclusion RELAXED EXACT FROZEN

"a `Bool` or an `Exclusion` as an `Exclusion`"
_exclusion(x::Exclusion) = x
_exclusion(b::Bool) = b ? EXACT : RELAXED

"""
    AbstractTerminal

A condition on the energy a [`Storage`](@ref) unit holds after the last time step.

Without one the horizon ends wherever the dispatch leaves the unit, which is empty
where the last prices are dear and a roll that cannot see past its window spends
the energy before a peak. The conditions are what the end of a horizon can ask:

| condition | what it asks | where it is written |
|:----------|:-------------|:--------------------|
| [`Pin`](@ref) | the energy is `e` | a row |
| [`Cyclic`](@ref) | the energy is what the unit started with | a row, as a `Pin` |
| [`Floor`](@ref) | the energy is at least `e` | a row |
| [`Value`](@ref) | each unit of energy left is worth `c` | the objective |
| [`Soft`](@ref) | the energy is `e`, or the miss is paid for | a row and the objective |
| [`Quad`](@ref) | the squared miss from `e` is paid for | the objective |

A `Pin`, a `Cyclic` end and a `Floor` are about the end of the problem. A price on the
end, `Value`, `Soft` or `Quad`, is about the end of every window of a rolling horizon, which
is what stops the drain; see [`interior_state`](@ref).

A target `e` is a number or a profile over the network index, read at the last time step:
[`scheduled_energy`](@ref) is one. A subtype adds what it needs of three methods,
[`variable_stor_terminal!`](@ref) for the variables it brings, [`fnct_stor_final_energy!`](@ref)
for its rows and [`terminal_cost`](@ref) for its price, each of which does nothing by default.
"""
abstract type AbstractTerminal end

"a target as a `Float64` or a [`NetworkVector`](@ref) of them"
_quantity(x::Real) = Float64(x)
_quantity(x::NetworkVector{Float64}) = x

"""
    Pin(e)

The energy a [`Storage`](@ref) unit holds after the last time step is `e` [pu·h], which may
be a profile. It is a pin, not a floor: a target the ratings cannot reach has no answer.
`e_fin` is a `Pin` that was there before the others.
"""
struct Pin <: AbstractTerminal
    e::NetworkQuantity{Float64}
    Pin(e) = new(_quantity(e))
end

"""
    Cyclic()

The unit ends on the energy it started with, `e_init`: a `Pin` on that energy, taken when
the unit is made, so that a window of a roll that starts from another does not move it.
"""
struct Cyclic <: AbstractTerminal end

"""
    Floor(e)

The energy the unit holds after the last time step is at least `e` [pu·h], which may be a
profile. Below what it would hold anyway it costs nothing.
"""
struct Floor <: AbstractTerminal
    e::NetworkQuantity{Float64}
    Floor(e) = new(_quantity(e))
end

"""
    Value(c)

Each unit of energy left after the last time step is worth `c` [currency/pu·h], taken off
the objective as `-c e`. The unit then sells what it has where the last price is above `c`
and holds it, and charges more, where it is below.

It is a price put on the end to shape a decision and not a cost anyone pays, so a rolling
horizon leaves it out of what it reports and a problem solved whole counts it in its
`"objective"`.
"""
struct Value <: AbstractTerminal
    c::Float64
    function Value(c)
        isfinite(c) ||
            throw(ArgumentError("`Value` is a price and has to be finite, not $c"))
        return new(Float64(c))
    end
end

"""
    Soft(e; c_up = 0.0, c_dn = 0.0)

The energy after the last time step is `e` [pu·h], which may be a profile, or the miss is
paid for: `c_up` per pu·h above it and `c_dn` per pu·h below it [currency/pu·h]. The prices
are not negative and not both zero.
"""
struct Soft <: AbstractTerminal
    e   ::NetworkQuantity{Float64}
    c_up::Float64
    c_dn::Float64
    function Soft(e; c_up = 0.0, c_dn = 0.0)
        isfinite(c_up) && isfinite(c_dn) && c_up >= 0 && c_dn >= 0 ||
            throw(ArgumentError("`Soft` prices a miss, so `c_up` and `c_dn` are finite and not negative"))
        c_up > 0 || c_dn > 0 ||
            throw(ArgumentError("`Soft` with no price on either side is no condition: give `c_up` or `c_dn`"))
        return new(_quantity(e), Float64(c_up), Float64(c_dn))
    end
end

"""
    Quad(e; weight)

The squared miss from `e` [pu·h], which may be a profile, is paid for at `weight`
[currency/(pu·h)²]: `weight (e_{u,n} - e)^2`. It makes the objective quadratic.
"""
struct Quad <: AbstractTerminal
    e     ::NetworkQuantity{Float64}
    weight::Float64
    function Quad(e; weight)
        isfinite(weight) && weight > 0 ||
            throw(ArgumentError("`Quad` needs a `weight` that is finite and positive, not $weight"))
        return new(_quantity(e), Float64(weight))
    end
end

"whether a condition prices the end rather than fixing it"
_prices(c::AbstractTerminal) = c isa Union{Value,Soft,Quad}

"whether a condition is about the end of the problem and not of every window of a roll"
_closes(c::AbstractTerminal) = c isa Union{Pin,Floor}

_condition(id, c::AbstractTerminal) = c
_condition(id, c) =
    throw(ArgumentError("storage $id has a `terminal` that holds $(repr(c)), which is not a " *
                        "condition: `Pin`, `Cyclic`, `Floor`, `Value`, `Soft` or `Quad`"))

"""
    _terminals(id, terminal, e_init, e_fin)

The conditions of a storage unit as a list, refused where they contradict one another, with
`Cyclic` made the `Pin` on `e_init` it is. `e_fin` counts as a pin here, since it is one.
"""
function _terminals(id, terminal, e_init, e_fin)
    if terminal isa Union{AbstractVector,Tuple} && isempty(terminal) && isnan(e_fin)
        return terminal isa Vector{AbstractTerminal} ? terminal : AbstractTerminal[]
    end

    given = terminal isa Union{AbstractVector,Tuple} ? terminal : (terminal,)
    list  = AbstractTerminal[_condition(id, c) for c in given]

    pins = count(c -> c isa Union{Pin,Cyclic}, list) + !isnan(e_fin)
    pins <= 1 ||
        throw(ArgumentError("storage $id has more than one end in its `terminal`: `e_fin`, `Pin` and `Cyclic` each " *
                            "say where the energy is after the last step"))
    count(_prices, list) <= 1 ||
        throw(ArgumentError("storage $id has more than one price on the end of its `terminal`: " *
                            "`Value`, `Soft` and `Quad` are alternatives"))
    any(_prices, list) && pins > 0 &&
        throw(ArgumentError("storage $id has a price on the energy after the last step and a " *
                            "pin on it, which leaves nothing to price"))
    count(c -> c isa Floor, list) <= 1 ||
        throw(ArgumentError("storage $id has two `Floor`s in its `terminal`"))

    return AbstractTerminal[c isa Cyclic ? Pin(e_init) : c for c in list]
end

"the conditions on the end of a storage unit, `e_fin` included as the `Pin` it is"
_conditions(st::AbstractStorage) =
    isnan(st.e_fin) ? st.terminal : AbstractTerminal[st.terminal..., Pin(st.e_fin)]

"""
    Storage <: AbstractStorage

A unit `(u, i)` that charges and discharges within a rating and an energy
capacity.

In a dispatch problem the charge and discharge power at each network index are
decisions, and the state of charge follows them from step to step. In a power
flow there is nothing to decide and the unit holds the setpoint `p_set`, `q_set`.

Charging and discharging are separate non-negative variables, so a round trip
loses energy through both efficiencies. Nothing in the constraints forbids the two
from being non-zero at once, and where a node pays to take energy off the network a
unit with losses is paid to do it, by burning what it holds. `exact` says what is
done about that, see [`Exclusion`](@ref).

What a constructor cannot see is [`check_storage`](@ref)'s: an energy held above
the capacity at the first time step, a target outside the bounds at the last, a
market schedule that runs the unit out. A model runs it before it builds.

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the storage is connected to.
- `p_set`, `q_set`: the injection setpoint [pu], used by a power flow, and the
  **market schedule** a [`RedispatchProblem`](@ref) moves away from.
- `e_max`: the usable energy capacity [pu·h].
- `e_min`: the energy the unit keeps in reserve [pu·h], the lower bound of its
  state of charge. `0` by default.
- `e_init`: the energy held before the first time step [pu·h].
- `e_fin`: the energy the unit must hold after the last time step [pu·h].
  `NaN`, the default, means *no target*, and the horizon ends wherever the
  dispatch leaves it. It is a [`Pin`](@ref).
- `terminal`: what the end of the horizon asks, one [`AbstractTerminal`](@ref) or a list
  of them, none by default: [`Pin`](@ref), [`Cyclic`](@ref), [`Floor`](@ref),
  [`Value`](@ref), [`Soft`](@ref) and [`Quad`](@ref). At most one end, `e_fin`, `Pin` or
  `Cyclic`, and at most one price on it, `Value`, `Soft` or `Quad`, which a pin has no use for.
- `p_chg_max`, `p_dch_max`: the power limits [pu].
- `η_chg`, `η_dch`: the one-way efficiencies, in
  `(0, 1]`.
- `exact`: an [`Exclusion`](@ref), how charging and discharging at once is kept out,
  or a `Bool`, `true` being `EXACT`. `RELAXED` by default. `EXACT` and `FROZEN` need
  finite `p_chg_max` and `p_dch_max`.
- `k_cycl_max`: the equivalent full cycles the unit may turn in any 24 hours [-], see
  [`fnct_stor_cycle!`](@ref). A cycle counts half of the energy that goes into the store and half of
  the energy that comes out of it, over `e_max`, so that a lossless full cycle counts one. `Inf`, the
  default, leaves it free to cycle as often as the ratings allow.
- `e_cycl_init`: what the unit counted in the 24 hours before the first step, as `(hours, energy)` per
  step, oldest first [h, pu·h]; empty by default. A rolling horizon fills it from the window before,
  see [`initial_state`](@ref), and a problem that starts with a unit that has been cycling gives it.
- `c_chg`, `c_dch`: the price of moving one per unit into and out of the unit
  [currency/pu/h], each on its own side. This is degradation, so it is paid in a
  dispatch and in a redispatch alike and whatever the reason the energy moved.
- `c_cycl`: the price of one equivalent full cycle [currency/cycle], on the same count as
  `k_cycl_max` and charged at every network index like the two prices above, in a dispatch and in a
  redispatch alike.
- `q_min`, `q_max`: the reactive power limits [pu].
- `s_max`: the rating of the converter the unit sits behind [pu], positive. `Inf`, the
  default, writes no row; a unit that cannot inject is out of service, which `status`
  says. A current based formulation keeps the net injection
  and the reactive power inside a circle, `(p^{sd} - p^{sc})^2 + q^2 <= s_max^2`;
  a linearized one, which has no reactive power, limits the net active
  injection, `|p^{sd} - p^{sc}| <= s_max`. The charge and discharge ratings still
  bound each side; this bounds what the unit puts on the node.
- `c_up`, `c_dn`: the price of injecting one per unit more and one per
  unit less than the market schedule, in a [`RedispatchProblem`](@ref)
  [currency/pu/h]. Both default to zero, which makes the unit a free measure;
  set them where storage is meant to be a costly one. Note that at a price of
  zero only the *difference* of the two volumes is determined — nothing then
  stops the solver from adding the same amount to both — so read the deviation
  of a free measure as `psup - psdn` rather than as either one. Either price may
  be negative, a payback, but a pair that sums below zero is refused: it would
  pay the solver to raise both volumes by the same amount.
- `h_cur`: the curative holding time of a corrective unit [h]. The net power it takes over the
  contingencies, the base case included, spans at most `e_max / h_cur` at every time step, so that one
  position serves whichever of them occurs, see [`fnct_stor_range!`](@ref). `0`, the default,
  writes no row, and a preventive unit has the same net power in every state and none.
- `status`: whether the storage is in service.
- `ext`: free-form storage.
"""
Base.@kwdef struct Storage <: AbstractStorage
    id        ::Int
    name      ::String                   = ""
    node      ::Int
    p_set     ::NetworkQuantity{Float64} = 0.0
    q_set     ::NetworkQuantity{Float64} = 0.0
    e_max     ::NetworkQuantity{Float64} = 0.0
    e_min     ::NetworkQuantity{Float64} = 0.0
    e_init    ::Float64                  = 0.0
    e_fin     ::Float64                  = NaN
    terminal  ::Vector{AbstractTerminal} = AbstractTerminal[]
    p_chg_max ::NetworkQuantity{Float64} = 0.0
    p_dch_max ::NetworkQuantity{Float64} = 0.0
    η_chg     ::Float64                  = 1.0
    η_dch     ::Float64                  = 1.0
    exact     ::Exclusion                = RELAXED
    k_cycl_max::Float64                  = Inf
    e_cycl_init::Vector{Tuple{Float64,Float64}} = Tuple{Float64,Float64}[]
    c_chg     ::NetworkQuantity{Float64} = 0.0
    c_dch     ::NetworkQuantity{Float64} = 0.0
    c_cycl    ::Float64                  = 0.0
    q_min     ::NetworkQuantity{Float64} = 0.0
    q_max     ::NetworkQuantity{Float64} = 0.0
    s_max     ::NetworkQuantity{Float64} = Inf
    c_up      ::NetworkQuantity{Float64} = 0.0
    c_dn      ::NetworkQuantity{Float64} = 0.0
    h_cur     ::Float64                  = 0.0
    status    ::NetworkQuantity{Bool}    = true
    ext       ::Dict{Symbol,Any}         = Dict{Symbol,Any}()

    function Storage(id, name, node, p_set, q_set, e_max, e_min, e_init, e_fin, terminal,
                     p_chg_max, p_dch_max, η_chg, η_dch, exact, k_cycl_max, e_cycl_init, c_chg,
                     c_dch, c_cycl, q_min, q_max, s_max, c_up, c_dn, h_cur, status, ext)
        exact    = _exclusion(exact)
        terminal = _terminals(id, terminal, e_init, e_fin)
        _check_storage(id, e_max, e_min, e_init, e_fin, p_chg_max, p_dch_max, η_chg,
                       η_dch, exact, k_cycl_max, e_cycl_init, c_chg, c_dch, c_cycl, q_min, q_max,
                       s_max, c_up, c_dn, h_cur)

        return new(id, name, node, p_set, q_set, e_max, e_min, e_init, e_fin, terminal,
                   p_chg_max, p_dch_max, η_chg, η_dch, exact, k_cycl_max, e_cycl_init, c_chg,
                   c_dch, c_cycl, q_min, q_max, s_max, c_up, c_dn, h_cur, status, ext)
    end
end

# What can be refused without knowing where the energy is read. The constructor runs
# again at every network index, with that index's values, so a start or a target is
# compared with its bounds in `check_storage`, at the first and the last index only.
# A window starts from what a solver returned, a digit below zero included, so `e_init` is not refused here.
function _check_storage(id, e_max, e_min, e_init, e_fin, p_chg_max, p_dch_max, η_chg, η_dch,
                        exact, k_cycl_max, e_cycl_init, c_chg, c_dch, c_cycl, q_min, q_max, s_max,
                        c_up, c_dn, h_cur)
    0 < η_chg <= 1 ||
        throw(ArgumentError("storage $id has a charge efficiency outside (0, 1]"))
    0 < η_dch <= 1 ||
        throw(ArgumentError("storage $id has a discharge efficiency outside (0, 1]"))
    all_nw(>=(0), p_chg_max) && all_nw(>=(0), p_dch_max) ||
        throw(ArgumentError("storage $id has a negative or undefined charge or discharge rating"))
    exact === RELAXED || all_nw(isfinite, p_chg_max) && all_nw(isfinite, p_dch_max) ||
        throw(ArgumentError("storage $id has an `exact` of $exact and a charge or discharge rating that is not finite, which what it excludes is measured against"))
    all_nw(>=(0), e_max) ||
        throw(ArgumentError("storage $id has a negative energy capacity"))
    all_nw(>=(0), e_min) ||
        throw(ArgumentError("storage $id has a negative energy floor `e_min`"))
    all_nw(<=, e_min, e_max) ||
        throw(ArgumentError("storage $id has an energy floor `e_min` above its capacity `e_max`"))
    isfinite(e_init) ||
        throw(ArgumentError("storage $id holds an undefined energy before the first step"))
    isnan(e_fin) || e_fin >= 0 ||
        throw(ArgumentError("storage $id has a negative energy target"))
    k_cycl_max >= 0 ||
        throw(ArgumentError("storage $id has a negative cycle limit"))
    all(((h, e),) -> isfinite(h) && h > 0 && isfinite(e) && e >= 0, e_cycl_init) ||
        throw(ArgumentError("storage $id has an entry of `e_cycl_init` that is not a positive number of hours and an energy that is not negative"))
    all_nw(x -> isfinite(x) && x >= 0, c_chg) ||
        throw(ArgumentError("storage $id has a `c_chg` that is negative or not finite, which pays the problem to cycle it"))
    all_nw(x -> isfinite(x) && x >= 0, c_dch) ||
        throw(ArgumentError("storage $id has a `c_dch` that is negative or not finite, which pays the problem to cycle it"))
    isfinite(c_cycl) && c_cycl >= 0 ||
        throw(ArgumentError("storage $id has a cycle cost that is negative or not finite, which pays the problem to cycle it"))
    all_nw(<=, q_min, q_max) ||
        throw(ArgumentError("storage $id has q_min above q_max"))
    all_nw(>(0), s_max) ||
        throw(ArgumentError("storage $id has a converter rating `s_max` that is not positive; a unit that cannot inject is out of service, which `status` says"))
    all_nw(isfinite, c_up) && all_nw(isfinite, c_dn) ||
        throw(ArgumentError("storage $id has a `c_up` or a `c_dn` that is not finite"))
    all_nw((up, dn) -> up + dn >= 0, c_up, c_dn) ||
        throw(ArgumentError("storage $id has a `c_up` and a `c_dn` that sum below zero, which pays the problem to move it up and down at once"))
    isfinite(h_cur) && h_cur >= 0 ||
        throw(ArgumentError("storage $id has a curative holding time `h_cur` that is negative or not finite"))

    return nothing
end

register_unit_type!(Storage)

"""
    structure_gates(st)

A converter rating is written only where it is finite, so it decides the shape of
a storage unit's model. See [`structure_gates`](@ref).
"""
structure_gates(::AbstractStorage) = (:s_max,)

################################################################################
# Storage — what is checked before the build                                   #
################################################################################

"how far an energy may sit outside its bounds before it is refused [pu·h]: what a solver hands back carries digits"
const _ENERGY_TOLERANCE = 1e-6

"the length of the window a cycle limit holds over [h]"
const _CYCLE_WINDOW = 24.0

"the hours of the time step at network index `n`, an hour unless the dimension says otherwise"
_hours(dim::Dimension, n::Int) = dim_prop(dim, n, :time, :duration, 1.0)

"""
    scheduled_energy(data, u)

The energy storage unit `u` holds after every network index when it follows its
market schedule `p_set` and nothing else, as a [`NetworkVector`](@ref).

A positive `p_set` is a discharge and a negative one a charge, so the energy
moves by

```math
\\Delta t_{n} \\left( \\eta^{\\text{c}}_{u} \\max(-p^{\\text{s}}_{u,n}, 0)
    - \\max(p^{\\text{s}}_{u,n}, 0) / \\eta^{\\text{d}}_{u} \\right)
```

from `e_init` at the first step of each horizon, along `:time` with every other
coordinate held fixed. A unit out of service holds what it has. An inflow, which a
subtype brings from outside the model, is not counted, and the helper is for a
[`Storage`](@ref) for that reason.

It is what a redispatch should leave a unit holding, the target a schedule
implies, and what [`check_storage`](@ref) compares with the bounds.
"""
function scheduled_energy(data::NetworkData, u::Int)
    net = network(data)
    dim = dimension(data)

    has_dim(dim, :time) ||
        throw(ArgumentError("a schedule is followed along `:time`, but this problem has no such dimension"))
    haskey(units(net), u) ||
        throw(ArgumentError("there is no unit $u"))
    units(net)[u] isa Storage ||
        throw(ArgumentError("unit $u is not a `Storage`, so it has no scheduled energy"))

    ids    = nw_ids(dim)
    at(n)  = n - first(ids) + 1
    energy = Vector{Float64}(undef, length(ids))
    for n in ids
        st     = unit(net, u; nw = n)::Storage
        p      = st.status ? st.p_set : 0.0
        before = is_first_id(dim, n, :time) ? st.e_init : energy[at(prev_id(dim, n, :time))]
        energy[at(n)] = before + _hours(dim, n) * (st.η_chg * max(-p, 0.0) - max(p, 0.0) / st.η_dch)
    end

    return NetworkVector(energy)
end

"""
    check_storage(data; dispatch = true, schedule = true)

Refuse storage data that cannot pose a sensible problem, with an `ArgumentError`
that names the unit and the network index; [`instantiate_model`](@ref) calls it
before it builds. What a constructor cannot see is read here, at the network
index the energy is read at:

- with `dispatch`, an `e_init` outside `[e_min, e_max]` at the first time step and
  an `e_fin` outside it at the last, each against the bounds of that index, and so is a
  target of a [`Pin`](@ref), [`Soft`](@ref) or [`Quad`](@ref), or a [`Floor`](@ref) above the
  capacity or above the pin. A power flow holds a setpoint and has no state of charge to bound.
- with `schedule`, a market schedule `p_set` that leaves the energy outside the
  bounds, see [`scheduled_energy`](@ref), or that counts more than the cycle limit
  allows over any 24 hours. A redispatch repairs such a schedule at the price of
  its volumes and books the bill as redispatch, with no congestion behind it.

A cycle counts half of what goes into the store and what comes out of it,
`Δt (η_chg max(-p_set, 0) + max(p_set, 0)/η_dch) / 2` over `e_max`, so that a
lossless full cycle counts one. The budget is `k_cycl_max · e_max` over any run of
time steps that spans 24 hours or less, not over a calendar day.

Nothing is checked without a `:time` dimension: nothing then couples, and a
dispatch problem asks for one when it builds. An energy is allowed
$(_ENERGY_TOLERANCE) outside a bound, since what a solver hands to the next window
carries digits.
"""
function check_storage(data::NetworkData; dispatch::Bool = true, schedule::Bool = true)
    dim = dimension(data)
    has_dim(dim, :time) || return nothing

    net = network(data)
    for u in sort!(collect(keys(units(net))))
        c = units(net)[u]
        c isa AbstractStorage || continue

        dispatch && _check_energy(net, dim, u)
        schedule && c isa Storage && _check_schedule(data, net, dim, u)
    end

    return nothing
end

"the start and the end of storage unit `u`, against the bounds at the index they are read at"
function _check_energy(net::Network, dim::Dimension, u::Int)
    tol = _ENERGY_TOLERANCE

    for n in nw_ids(dim)
        at_start, at_end = is_first_id(dim, n, :time), is_last_id(dim, n, :time)
        (at_start || at_end) || continue

        st = unit(net, u; nw = n)
        if at_start && !(st.e_min - tol <= st.e_init <= st.e_max + tol)
            throw(ArgumentError(
                "storage $u holds `e_init` = $(st.e_init) before the first step, at network index $n " *
                "outside its bounds [$(st.e_min), $(st.e_max)]"))
        end
        if at_end && !isnan(st.e_fin) && !(st.e_min - tol <= st.e_fin <= st.e_max + tol)
            throw(ArgumentError(
                "storage $u is asked for `e_fin` = $(st.e_fin) after the last step, at network index $n " *
                "outside its bounds [$(st.e_min), $(st.e_max)]"))
        end
        at_end && _check_terminal(u, n, dim, st)
    end

    return nothing
end

"the targets of the conditions on the end of storage unit `u` at the last index `n`, against the bounds there"
function _check_terminal(u::Int, n::Int, dim::Dimension, st)
    tol   = _ENERGY_TOLERANCE
    pin   = isnan(st.e_fin) ? nothing : st.e_fin
    least = nothing

    for c in st.terminal
        hasproperty(c, :e) || continue
        e    = nw_value(dim, c.e, n)
        name = nameof(typeof(c))

        if c isa Floor
            e <= st.e_max + tol ||
                throw(ArgumentError("storage $u is asked for a `Floor` of $e after the last step, at " *
                                    "network index $n above its capacity $(st.e_max)"))
            least = e
        else
            st.e_min - tol <= e <= st.e_max + tol ||
                throw(ArgumentError("storage $u is asked for a `$name` of $e after the last step, at " *
                                    "network index $n outside its bounds [$(st.e_min), $(st.e_max)]"))
            c isa Pin && (pin = e)
        end
    end

    pin === nothing || least === nothing || least <= pin + tol ||
        throw(ArgumentError("storage $u is asked for a `Floor` of $least above its `Pin` of $pin after " *
                            "the last step, at network index $n"))

    return nothing
end

"the energy and the cycle budget of the market schedule of storage unit `u`"
function _check_schedule(data::NetworkData, net::Network, dim::Dimension, u::Int)
    tol    = _ENERGY_TOLERANCE
    energy = scheduled_energy(data, u).data
    ids    = nw_ids(dim)

    for n in ids
        st = unit(net, u; nw = n)
        e  = energy[n - first(ids) + 1]
        st.e_min - tol <= e <= st.e_max + tol && continue

        throw(ArgumentError(
            "the market schedule of storage $u leaves its energy at $(round(e; digits = 6)) at network " *
            "index $n, outside its bounds [$(st.e_min), $(st.e_max)]; a redispatch would repair it at " *
            "the price of its volumes and book that as redispatch"))
    end

    isfinite(units(net)[u].k_cycl_max) && _check_budget(net, dim, u)

    return nothing
end

"the cycles storage unit `u` is scheduled to turn over any 24 hours, against its limit"
function _check_budget(net::Network, dim::Dimension, u::Int)
    tol   = _ENERGY_TOLERANCE
    steps = dim_length(dim, :time)

    for n0 in nw_ids(dim; time = 1)
        path  = similar_ids(dim, n0; time = 1:steps)
        st    = [unit(net, u; nw = n) for n in path]
        hours = [_hours(dim, n) for n in path]
        count = map(st, hours) do s, h
            p = s.status ? s.p_set : 0.0
            h * (s.η_chg * max(-p, 0.0) + max(p, 0.0) / s.η_dch) / 2
        end

        window, span, total = 1, 0.0, 0.0
        for j in 1:steps
            span  += hours[j]
            total += count[j]
            while span > _CYCLE_WINDOW + 1e-9
                span  -= hours[window]
                total -= count[window]
                window += 1
            end

            budget = st[j].k_cycl_max * st[j].e_max
            total <= budget + tol && continue

            throw(ArgumentError(
                "the market schedule of storage $u counts $(round(total; digits = 6)) pu·h over the " *
                "24 hours up to network index $(path[j]), above the $(round(budget; digits = 6)) its " *
                "`k_cycl_max` of $(st[j].k_cycl_max) allows over its capacity of $(st[j].e_max)"))
        end
    end

    return nothing
end

################################################################################
# Storage — out of service                                                     #
################################################################################

"the container of variables `key` at network index `nw` holds for unit `u`, or `nothing` where the unit has none"
function _held(nm::NetworkModel, key::Symbol, u::Int, nw::Int)
    container = get(var(nm; nw), key, nothing)

    return container === nothing ? nothing : get(container, u, nothing)
end

"the identifiers of the storage units of type `T` of `nm`, whatever their status"
_present(nm::NetworkModel, ::Type{T}) where {T<:AbstractStorage} =
    sort!([u for (u, c) in units(network(nm)) if c isa T])

"the identifiers of the units of type `T` in service at some network index of `window`"
_serving(nm::NetworkModel, ::Type{T}, window) where {T<:AbstractStorage} =
    sort!(unique!(reduce(vcat, (ids(nm, T; nw = m) for m in window); init = Int[])))

"whether unit `u` of type `T` is in service at some network index of the `:time` trajectory that ends at `n`"
_serves(nm::NetworkModel, ::Type{T}, u::Int, n::Int) where {T<:AbstractStorage} =
    any(m -> u in ids(nm, T; nw = m), similar_ids(nm, n; time = 1:dim_length(nm, :time)))

_terminal_ids(nm::NetworkModel, ::Type{T}, n::Int) where {T<:AbstractStorage} =
    [u for u in _present(nm, T) if _serves(nm, T, u, n)]

"""
    energy_at(nm, u, n)

The energy storage unit `u` holds after network index `n`, along `:time` with every other
coordinate held fixed, as the variable of the state of charge or, where the unit has none
at or before `n`, the energy it started with.

A unit out of service at `n` has no variables there and holds what it had at the last step
it was in service, with no self-discharge; one out of service before its first step holds
`e_init`, and one that is out for the whole of a contingency holds `e_init` there. The balance
of the step after a gap, the end conditions and [`initial_state`](@ref) read the energy
through this, which is what makes an outage a `status` and not a rating of zero.
"""
function energy_at(nm::NetworkModel, u::Int, n::Int)
    while true
        held = _held(nm, :e_stor, u, n)
        held === nothing || return held
        is_first_id(nm, n, :time) && return unit(nm, u; nw = n).e_init

        n = prev_id(nm, n, :time)
    end
end

################################################################################
# Storage — variables                                                          #
################################################################################

"""
    variable_unit(nm, T; nw)

The charge and discharge power, the state of charge and the reactive power of
every in-service storage unit. A power flow creates nothing: there the unit
holds its setpoint.
"""
variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
             ) where {P<:AbstractDispatchProblem,F<:AbstractFormulationType,T<:AbstractStorage} =
    variable_storage_active!(nm, T; nw)

"the charge, discharge and state of charge of every storage unit, in any formulation, and what its end conditions bring"
function variable_storage_active!(nm::NetworkModel, ::Type{T}; nw::Int) where {T<:AbstractStorage}
    if !isempty(ids(nm, T; nw))
        require_time_dimension(nm, T)

        variable_container!(nm, :p_chg, :p_dch, :e_stor; nw)

        for u in ids(nm, T; nw)
            st = unit(nm, u; nw)::T

            variable!(nm, :p_chg, u; nw, start = 0.0,
                      lower = 0.0, upper = st.p_chg_max)
            variable!(nm, :p_dch, u; nw, start = 0.0,
                      lower = 0.0, upper = st.p_dch_max)
            variable!(nm, :e_stor, u; nw, start = st.e_init,
                      lower = st.e_min, upper = st.e_max)
        end
    end

    # a unit that is out at the last step still ends on the energy it holds
    has_dim(nm, :time) && is_last_id(nm, nw, :time) || return nothing
    for u in _terminal_ids(nm, T, nw)
        st = unit(nm, u; nw)::T
        for c in _conditions(st)
            variable_stor_terminal!(nm, c, st, u; nw)
        end
    end

    return nothing
end

"""
    variable_unit(nm, T; nw)

The charge, discharge and state of charge variables, plus the reactive power a
storage unit exchanges — the latter only where the formulation has reactive
power at all.
"""
function variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                      ) where {P<:AbstractDispatchProblem,F<:AbstractACFormulation,
                               T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing
    variable_storage_active!(nm, T; nw)
    variable_storage_reactive!(nm, T; nw)

    return nothing
end

"the reactive power of every storage unit, in a formulation that has reactive power"
function variable_storage_reactive!(nm::NetworkModel, ::Type{T}; nw::Int) where {T<:AbstractStorage}
    variable_container!(nm, :q_stor; nw)

    for u in ids(nm, T; nw)
        st = unit(nm, u; nw)::T
        variable!(nm, :q_stor, u; nw, start = 0.0,
                  lower = st.q_min, upper = st.q_max)
    end

    return nothing
end

################################################################################
# Storage — constraints                                                        #
################################################################################

"""
    fnct_unit(nm, T; nw)

Link the injection of every in-service storage unit to the current it injects.
In a dispatch problem the injection is `p^{\\text{sd}} - p^{\\text{sc}}`; in a
power flow it is the setpoint.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:AbstractPowerFlowProblem,F<:IVRFormulation,T<:AbstractStorage}
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_power)

    for u in ids(nm, T; nw)
        st = unit(nm, u; nw)::T
        power[u] = fnct_unit_power!(nm, u, st.p_set, st.q_set; nw)
    end

    return nothing
end

fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
               ) where {P<:AbstractDispatchProblem,F<:IVRFormulation,T<:AbstractStorage} =
    _constraint_storage_power(nm, T, nw)

"link what every storage unit charges and discharges to the current it injects, within the rating of its converter"
function _constraint_storage_power(nm::NetworkModel, ::Type{T}, nw::Int) where {T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing

    p_chg, p_dch, q_stor = var(nm, :p_chg; nw), var(nm, :p_dch; nw), var(nm, :q_stor; nw)
    power                = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_power)

    for u in ids(nm, T; nw)
        st = unit(nm, u; nw)::T
        p  = JuMP.@expression(nm.model, p_dch[u] - p_chg[u])
        power[u] = fnct_unit_power!(nm, u, p, q_stor[u]; nw)

        isfinite(st.s_max) || continue
        constrain!(nm, :cstr_stor_rating, u,
                   JuMP.@build_constraint(p^2 + q_stor[u]^2 <= st.s_max^2); nw)
    end

    return nothing
end

"""
    fnct_unit_coupling(nm, T)

The state of charge of every storage unit, carried from one time step to the
next,

```math
e_{u,n} = e_{u,n-1} + \\Delta t_{n} \\left( \\eta^{\\text{c}}_{u} p^{\\text{sc}}_{u,n}
          - p^{\\text{sd}}_{u,n} / \\eta^{\\text{d}}_{u} \\right),
```

with the first step of each horizon starting from `e_init`, and
``p^{\\text{in}}`` whatever [`inflow`](@ref) arrives from outside the model. The
horizon runs along `:time` with every other coordinate of the network index held
fixed, so a problem with a contingency dimension gives each contingency its own
trajectory from the same starting energy.

The cycle limit of every unit that carries one is written here too, over any 24
hours, see [`fnct_stor_cycle!`](@ref), and so is the curative range of a corrective
unit that carries one, see [`fnct_stor_range!`](@ref).
"""
function fnct_unit_coupling(nm::NetworkModel{P,F}, ::Type{T}
                                 ) where {P<:AbstractDispatchProblem,F<:AbstractFormulationType,
                                          T<:AbstractStorage}
    any(n -> !isempty(ids(nm, T; nw = n)), nw_ids(nm)) || return nothing
    require_time_dimension(nm, T)

    for n in nw_ids(nm)
        isempty(ids(nm, T; nw = n)) && continue
        p_chg, p_dch, e_stor = var(nm, :p_chg; nw = n), var(nm, :p_dch; nw = n), var(nm, :e_stor; nw = n)

        for u in ids(nm, T; nw = n)
            st    = unit(nm, u; nw = n)::T
            dt    = time_step(nm, n)
            start = is_first_id(nm, n, :time) ? st.e_init :
                                                energy_at(nm, u, prev_id(nm, n, :time))

            constrain!(nm, :cstr_stor_balance, u, JuMP.@build_constraint(
                e_stor[u] == start + dt * (st.η_chg * p_chg[u] -
                                       p_dch[u] / st.η_dch +
                                       inflow(st, nm, n))); nw = n)
        end
    end

    fnct_stor_cycle!(nm, T)
    fnct_stor_range!(nm, T)
    fnct_stor_final_energy!(nm, T)
    _warn_inexact_relaxation(nm, T)

    return nothing
end

"""
    fnct_stor_final_energy!(nm, T)
    fnct_stor_final_energy!(nm, condition, st, u; nw)

Write the rows of the conditions on the end of every storage unit of type `T`, at the last
`:time` coordinate and with every other coordinate held fixed, so a problem with a
contingency dimension asks each contingency to arrive at the same place. The second form is
one condition of one unit, and a method of it is what a condition has to add to be written.

```math
e_{u,n} = e \\quad (\\texttt{Pin}), \\qquad e_{u,n} \\ge e \\quad (\\texttt{Floor}), \\qquad
e_{u,n} - e = e^{\\text{up}}_{u,n} - e^{\\text{dn}}_{u,n} \\quad (\\texttt{Soft}),
```

with the slack of a [`Soft`](@ref) end non-negative, and the price in
[`terminal_cost`](@ref). A pin is a pin, not a floor: a target the ratings cannot reach makes
the problem infeasible, which is the honest answer to a question that has none. A unit without
a condition, `e_fin` included, gets no row, and neither does a [`Value`](@ref) or a
[`Quad`](@ref), which are prices.
"""
function fnct_stor_final_energy!(nm::NetworkModel, ::Type{T}) where {T<:AbstractStorage}
    for n in nw_ids(nm)
        is_last_id(nm, n, :time) || continue

        for u in _terminal_ids(nm, T, n)
            st = unit(nm, u; nw = n)::T
            for condition in _conditions(st)
                fnct_stor_final_energy!(nm, condition, st, u; nw = n)
            end
        end
    end

    return nothing
end

fnct_stor_final_energy!(::NetworkModel, ::AbstractTerminal, ::AbstractStorage, ::Int; nw::Int) = nothing

function fnct_stor_final_energy!(nm::NetworkModel, c::Pin, ::AbstractStorage, u::Int; nw::Int)
    constrain!(nm, :cstr_stor_final_energy, u, JuMP.@build_constraint(
        energy_at(nm, u, nw) == nw_value(nm, c.e, nw)); nw)

    return nothing
end

function fnct_stor_final_energy!(nm::NetworkModel, c::Floor, ::AbstractStorage, u::Int; nw::Int)
    constrain!(nm, :cstr_stor_final_limit, u, JuMP.@build_constraint(
        energy_at(nm, u, nw) >= nw_value(nm, c.e, nw)); nw)

    return nothing
end

function fnct_stor_final_energy!(nm::NetworkModel, c::Soft, ::AbstractStorage, u::Int; nw::Int)
    constrain!(nm, :cstr_stor_final_balance, u, JuMP.@build_constraint(
        energy_at(nm, u, nw) - nw_value(nm, c.e, nw) ==
        var(nm, :e_stor_up, u; nw) - var(nm, :e_stor_dn, u; nw)); nw)

    return nothing
end

"""
    variable_stor_terminal!(nm, condition, st, u; nw)

The variables a condition on the end of storage unit `u` brings, at the last `:time`
coordinate `nw`, and none by default. A [`Soft`](@ref) end brings the energy above its target
`:e_stor_up` and the energy below it `:e_stor_dn`, both non-negative.
"""
variable_stor_terminal!(::NetworkModel, ::AbstractTerminal, ::AbstractStorage, ::Int; nw::Int) = nothing

function variable_stor_terminal!(nm::NetworkModel, ::Soft, ::AbstractStorage, u::Int; nw::Int)
    variable!(nm, :e_stor_up, u; nw, start = 0.0, lower = 0.0)
    variable!(nm, :e_stor_dn, u; nw, start = 0.0, lower = 0.0)

    return nothing
end

"""
    terminal_cost(nm, T, u; nw)
    terminal_cost(nm, condition, st, u; nw)

What storage unit `u` charges for the energy it leaves at the last `:time` coordinate `nw`, as a
JuMP expression or `0.0`: the sum over its conditions. The second form is one condition of one
unit, and a method of it is what a price on the end has to add.

```math
-c \\, e_{u,n} \\quad (\\texttt{Value}), \\qquad
c^{\\uparrow} e^{\\text{up}}_{u,n} + c^{\\downarrow} e^{\\text{dn}}_{u,n} \\quad (\\texttt{Soft}), \\qquad
w \\left( e_{u,n} - e \\right)^{2} \\quad (\\texttt{Quad}).
```
"""
function terminal_cost(nm::NetworkModel, ::Type{T}, u::Int; nw::Int) where {T<:AbstractStorage}
    st = unit(nm, u; nw)::T

    return sum(terminal_cost(nm, c, st, u; nw) for c in _conditions(st); init = 0.0)
end

terminal_cost(::NetworkModel, ::AbstractTerminal, ::AbstractStorage, ::Int; nw::Int) = 0.0

terminal_cost(nm::NetworkModel, c::Value, ::AbstractStorage, u::Int; nw::Int) =
    -c.c * energy_at(nm, u, nw)

terminal_cost(nm::NetworkModel, c::Soft, ::AbstractStorage, u::Int; nw::Int) =
    c.c_up * var(nm, :e_stor_up, u; nw) + c.c_dn * var(nm, :e_stor_dn, u; nw)

terminal_cost(nm::NetworkModel, c::Quad, ::AbstractStorage, u::Int; nw::Int) =
    c.weight * (energy_at(nm, u, nw) - nw_value(nm, c.e, nw))^2

"""
    inflow(st, nm, n)

The power arriving in storage unit `st` from outside the model at network index
`n` [pu], and zero for a unit that has none.

A battery is filled by the grid and by nothing else, so the balance above is
complete without this. A reservoir is not: rain and rivers put energy into it
that no node balance ever sees, and a subtype whose energy comes partly from
outside overrides this one line rather than the whole balance. It is here rather
than on the subtype for exactly that reason — a coupling constraint duplicated
to add one term is a coupling constraint that will drift.

It is a **power**, entering the balance where the charge and discharge do and
weighted by the same time step, so an inflow given as a
[`NetworkVector`](@ref) over `:time` is a natural inflow profile.
"""
inflow(::AbstractStorage, ::NetworkModel, ::Int) = 0.0

"""
    fnct_stor_cycle!(nm, T)

Hold every storage unit that carries a cycle limit to it over any 24 hours, with a row at every network
index in service,

```math
\\sum_{m \\in \\mathcal{W}_{n}} \\frac{\\Delta t_{m}}{2}
    \\left( \\eta^{\\text{c}}_{u} p^{\\text{sc}}_{u,m} + p^{\\text{sd}}_{u,m} / \\eta^{\\text{d}}_{u} \\right)
    \\le k^{\\text{max}}_{u} \\, e^{\\text{max}}_{u,n} - \\hat{e}_{u,n} ,
```

with the window `𝒲` the time steps up to `n`, `n` included, that fit in 24 hours, along `:time` and with every
other coordinate held fixed, and `ê` what `e_cycl_init` counted of the 24 hours that reach back before the
first step. A cycle is counted on both sides of the store, half of what goes into it and half of what comes
out of it, over the capacity, so a lossless full cycle counts one and charging and discharging in the same
step spends the allowance twice. A limit over any 24 hours and not over a calendar day is what a warranty
says, and it cannot be turned twice over across midnight.

A step the unit is out of service at counts nothing. A unit that is held to the base case in a redispatch,
see [`is_held`](@ref), has the rows of the base case only, which imply the others; a corrective one has
them in every state. A limit of infinity is not a row with an infinite right hand side; it is the absence
of a row, and a solver handed the first would be given a constraint it can never use. A right hand side
that the energy already counted has used up is taken as zero.
"""
function fnct_stor_cycle!(nm::NetworkModel, ::Type{T}) where {T<:AbstractStorage}
    any(c -> c isa T && isfinite(c.k_cycl_max), values(units(network(nm)))) || return nothing

    steps = dim_length(nm, :time)
    for n0 in nw_ids(nm; time = 1)
        path  = similar_ids(nm, n0; time = 1:steps)
        hours = [time_step(nm, m) for m in path]

        for u in _present(nm, T)
            isfinite(units(network(nm))[u].k_cycl_max) || continue
            chg = [_held(nm, :p_chg, u, m) for m in path]
            dch = [_held(nm, :p_dch, u, m) for m in path]

            lo, span = 1, 0.0
            for j in eachindex(path)
                span += hours[j]
                while span > _CYCLE_WINDOW + 1e-9 && lo < j
                    span  -= hours[lo]
                    lo += 1
                end
                chg[j] === nothing && continue

                n  = path[j]
                st = unit(nm, u; nw = n)::T
                is_held(nm, :unit, u; nw = n) && continue

                expr = JuMP.AffExpr(0.0)
                for i in lo:j
                    chg[i] === nothing && continue
                    JuMP.add_to_expression!(expr, hours[i] * st.η_chg / 2, chg[i])
                    JuMP.add_to_expression!(expr, hours[i] / (2 * st.η_dch), dch[i])
                end
                used   = lo == 1 ? _counted(st.e_cycl_init, _CYCLE_WINDOW + 1e-9 - span) : 0.0
                budget = st.k_cycl_max * nw_value(nm, st.e_max, n) - used

                constrain!(nm, :cstr_stor_cycle, u,
                           JuMP.@build_constraint(expr <= max(budget, 0.0)); nw = n)
            end
        end
    end

    return nothing
end

"""
    _counted(history, room)

What the `(hours, energy)` entries of `history`, oldest first, count within the `room` hours that reach
back from the first step: the newest entries whose hours fit.
"""
function _counted(history, room::Float64)
    used = 0.0
    for (h, e) in Iterators.reverse(history)
        h > room && break
        room -= h
        used += e
    end

    return used
end

"""
    fnct_stor_range!(nm, T)

Hold the net power of every corrective storage unit that carries a curative holding time in one band over
the states of the world, at every time step,

```math
p^{\\text{min}}_{u,n} \\le p^{\\text{sd}}_{u,m} - p^{\\text{sc}}_{u,m} \\le p^{\\text{max}}_{u,n}
\\quad \\forall m \\in \\mathcal{C}_{n}, \\qquad
p^{\\text{max}}_{u,n} - p^{\\text{min}}_{u,n} \\le e^{\\text{max}}_{u,n} / h^{\\text{cur}}_{u} ,
```

with `𝒞` the `:contingency` coordinates of the time step the unit is in service at, the base case among
them, and `n` the first of them. The band is two free variables per unit and time step, `:p_stor_max` and
`:p_stor_min`, registered at `n`; the unit is free to centre it by moving its output in the base case, and its
trajectory in each state stays its own. What the band says is that one position taken in advance serves
whichever contingency occurs, which a unit that takes `h_cur` hours to reach another one has to be held to.

Written for a [`RedispatchProblem`](@ref) with more than one coordinate of `:contingency` only, and for a
unit whose `h_cur` is positive and whose control mode is corrective: a preventive unit has the same net power
in every state, and a unit that is in service in one state has nothing to be held with. `e_min` is another
thing, a floor on the energy in every state.
"""
fnct_stor_range!(::NetworkModel, ::Type{T}) where {T<:AbstractStorage} = nothing

function fnct_stor_range!(nm::NetworkModel{P}, ::Type{T}
                         ) where {P<:RedispatchProblem,T<:AbstractStorage}
    has_dim(nm, :contingency) && dim_length(nm, :contingency) > 1 || return nothing
    any(c -> c isa T && c.h_cur > 0, values(units(network(nm)))) || return nothing

    for n in nw_ids(nm)
        is_first_id(nm, n, :contingency) || continue
        states = similar_ids(nm, n; contingency = 1:dim_length(nm, :contingency))

        for u in _present(nm, T)
            units(network(nm))[u].h_cur > 0 && is_corrective(nm, :unit, u) || continue

            serving = [m for m in states if _held(nm, :p_dch, u, m) !== nothing]
            length(serving) > 1 || continue

            owner = first(serving)
            st    = unit(nm, u; nw = owner)::T
            top   = variable!(nm, :p_stor_max, u; nw = owner, start = 0.0)
            bot   = variable!(nm, :p_stor_min, u; nw = owner, start = 0.0)

            for m in serving
                net = JuMP.@expression(nm.model, var(nm, :p_dch, u; nw = m) - var(nm, :p_chg, u; nw = m))
                constrain!(nm, :cstr_stor_range, (u, :min), JuMP.@build_constraint(bot <= net); nw = m)
                constrain!(nm, :cstr_stor_range, (u, :max), JuMP.@build_constraint(net <= top); nw = m)
            end
            constrain!(nm, :cstr_stor_range_limit, u, JuMP.@build_constraint(
                top - bot <= nw_value(nm, st.e_max, owner) / st.h_cur); nw = owner)
        end
    end

    return nothing
end

"""
    _warn_inexact_relaxation(nm, T)

Warn where the relaxation may let a storage unit charge and discharge at once.

With losses, a unit that charges and discharges at once burns `x (1 / η_dch - η_chg)` of
what it holds for every `x` it moves each way. Where a node pays to have energy taken off
the network, by what a [`Renewable`](@ref) is curtailed at or by a generator that pays to
run, the burn is worth that price to the problem, and a unit whose own prices fall below it,

```math
\\eta_{c} c^{\\text{d}} + c^{\\text{c}} / \\eta_{d} < (1 / \\eta_{d} - \\eta_{c}) |\\lambda| ,
```

is paid to do it. A cycle limit bounds how often and does not remove it. What is
warned about is a unit that leaves it `RELAXED`; `EXACT` and `FROZEN` are the ways out, and a price at
the line is the third. Both sides of the line are the lowest the data holds at any network
index, the price of the node and the prices of the unit, so the warning is conservative: it may
come where the two never meet in time, and never stays away where they do.

A warning rather than an error because the model is well posed, and because what
counts as a price below zero is a property of the data, which the package does not
otherwise legislate about.
"""
function _warn_inexact_relaxation(nm::NetworkModel, ::Type{T}) where {T<:AbstractStorage}
    open = sort!([(u, c) for (u, c) in units(network(nm)) if c isa T && c.exact === RELAXED]; by = first)
    isempty(open) && return nothing

    lowest = _price_floor(nm)
    lowest < 0 || return nothing

    for (u, st) in open
        burn  = (1 / st.η_dch - st.η_chg) * abs(lowest)
        price = st.η_chg * _lowest(st.c_dch) + _lowest(st.c_chg) / st.η_dch
        price >= burn - 1e-9 && continue

        @warn "storage $u may charge and discharge at once: its prices come to " *
              "$(round(price; digits = 4)), and a node that pays $(abs(lowest)) to take a unit " *
              "off the network makes burning energy worth $(round(burn; digits = 4)). Give it " *
              "`exact`, or a price that reaches that; a cycle limit bounds the artefact and " *
              "does not remove it"
    end

    return nothing
end

"the lowest price a generator or a renewable sets at any network index, or zero"
function _price_floor(nm::NetworkModel)
    lowest = 0.0
    for (_, c) in units(network(nm))
        if c isa Renewable
            lowest = min(lowest, -_dearest_level(c.c_curt, c.p_curt_max, c.p_set))
        elseif c isa AbstractGenerator
            lowest = min(lowest, _lowest_marginal(c.c))
        end
    end

    return lowest
end

"the lowest value a quantity takes over the network index"
_lowest(x::Real) = x
_lowest(x::NetworkVector) = minimum(x.data)

"the lowest marginal cost of a cost vector, `c[2:end]`, or of one per network index"
_lowest_marginal(c::AbstractVector{<:Real}) = minimum(@view c[2:end]; init = 0.0)
_lowest_marginal(c::NetworkVector) = minimum((_lowest_marginal(v) for v in c.data); init = 0.0)

################################################################################
# Storage — keeping charging and discharging at once out                       #
################################################################################

"""
    refine!(nm, T)

Where a storage unit of type `T` charges and discharges at once in the solution of
`nm` and asks not to, `exact`, keep it from doing so, and return whether `nm`
changed. See [`Exclusion`](@ref) and [`refine!`](@ref).

A step counts when `p^{sc} p^{sd} / (p^{sc}_{max} p^{sd}_{max})` is above `1e-5`: a solver
leaves a few digits on a side that is meant to be zero. `EXACT` adds a binary and two rows
to each such step of the unit; `FROZEN` fixes the smaller side to zero.
"""
function refine!(nm::NetworkModel{P}, ::Type{T}
                ) where {P<:AbstractDispatchProblem,T<:AbstractStorage}
    asked = [u for (u, c) in units(network(nm.data)) if c isa T && c.exact !== RELAXED]
    isempty(asked) && return false

    # read every step before writing to the model: a model that has been written to has no solution
    found = Tuple{Int,Int,Float64,Float64}[]
    for n in nw_ids(nm)
        haskey(var(nm; nw = n), :p_chg) || continue
        p_chg, p_dch = var(nm, :p_chg; nw = n), var(nm, :p_dch; nw = n)

        for u in asked
            haskey(p_chg, u) || continue
            chg, dch = JuMP.value(p_chg[u]), JuMP.value(p_dch[u])
            _both(unit(nm, u; nw = n)::T, chg, dch) && push!(found, (n, u, chg, dch))
        end
    end
    isempty(found) && return false

    for (n, u, chg, dch) in found
        st           = unit(nm, u; nw = n)::T
        p_chg, p_dch = var(nm, :p_chg; nw = n), var(nm, :p_dch; nw = n)

        if st.exact === EXACT
            z = variable!(nm, :z_stor, u; nw = n, start = chg > dch ? 1.0 : 0.0, binary = true)
            constrain!(nm, :cstr_stor_exclusion, (u, :chg),
                       JuMP.@build_constraint(p_chg[u] <= st.p_chg_max * z); nw = n)
            constrain!(nm, :cstr_stor_exclusion, (u, :dch),
                       JuMP.@build_constraint(p_dch[u] <= st.p_dch_max * (1 - z)); nw = n)
        else
            bound!(chg > dch ? p_dch[u] : p_chg[u]; fix = 0.0)
        end
    end
    nm.ext[:refined] = true

    return true
end

"whether a storage unit with these two sides charges and discharges at once, which a rating of zero rules out"
_both(st::AbstractStorage, chg, dch) =
    st.p_chg_max > 0 && st.p_dch_max > 0 && chg * dch / (st.p_chg_max * st.p_dch_max) > 1e-5

################################################################################
# Storage — cost                                                               #
################################################################################

"""
    dispatch_cost(nm, T, u; nw)

What storage unit `u` costs at network index `nw`,
`c^{\\text{c}}_{u} p^{\\text{sc}}_{u} + c^{\\text{d}}_{u} p^{\\text{sd}}_{u}` and what its cycles cost.

Degradation, priced on what the unit moves, each side at its own price, and on the cycles it turns. It is a
per-index cost like any other, so the objective weights it by the weight of its
index — with a `:weight` of the step duration, a price per per unit becomes a
price per per-unit-hour without this having to know it. Zero unless `c_chg`, `c_dch` or
`c_cycl` was given.
"""
function dispatch_cost(nm::NetworkModel, ::Type{T}, u::Int; nw::Int) where {T<:AbstractStorage}
    haskey(var(nm; nw), :p_dch) || return 0.0

    return _wear(nm, unit(nm, u; nw)::T, u, nw)
end

"""
    _wear(nm, st, u, nw)

What the wear of storage unit `u` costs at network index `nw`: `c_chg` on what it charges, `c_dch` on
what it discharges and `c_cycl` on the cycles it turns, as a JuMP expression or `0.0` where none was
given.

A cycle counts half of what goes into the store and half of what comes out of it, over the capacity, see
[`fnct_stor_cycle!`](@ref), so its price falls on the charge and the discharge, each at its own side of the
store. It is a price on energy, `Δt` of it, whereas the objective weighs an index by its own `:weight`,
which is the duration of the step where the data says so; the weight along `:time` is divided out so
that a step counts once, whatever it is weighed by.
"""
function _wear(nm::NetworkModel, st::AbstractStorage, u::Int, nw::Int)
    iszero(st.c_chg) && iszero(st.c_dch) && iszero(st.c_cycl) && return 0.0

    chg, dch = var(nm, :p_chg, u; nw), var(nm, :p_dch, u; nw)
    cycles   = _cycle_price(nm, st, nw)

    expr = JuMP.AffExpr(0.0)
    JuMP.add_to_expression!(expr, st.c_chg + cycles * st.η_chg, chg)
    JuMP.add_to_expression!(expr, st.c_dch + cycles / st.η_dch, dch)

    return expr
end

"the price of one per unit of what a storage unit moves through its store at network index `nw`, from `c_cycl`"
function _cycle_price(nm::NetworkModel, st::AbstractStorage, nw::Int)
    iszero(st.c_cycl) && return 0.0
    capacity = nw_value(nm, st.e_max, nw)
    iszero(capacity) && return 0.0
    weight = has_dim(nm, :time) ? dim_prop(nm, nw, :time, :weight, 1.0) : 1.0

    return st.c_cycl * time_step(nm, nw) / (2 * capacity * weight)
end

################################################################################
# Storage — solution                                                           #
################################################################################

function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel, ::Type{T}, u::Int, nw::Int
                       ) where {T<:AbstractStorage}
    if haskey(var(nm; nw), :e_stor)
        sol["p_chg"] = JuMP.value(var(nm, :p_chg, u; nw))
        sol["p_dch"] = JuMP.value(var(nm, :p_dch, u; nw))
        sol["e_stor"]  = JuMP.value(var(nm, :e_stor,  u; nw))
        if haskey(var(nm; nw), :p_stor_up)
            sol["p_stor_mkt"] = unit(nm, u; nw).p_set
            sol["p_stor_up"]      = JuMP.value(var(nm, :p_stor_up, u; nw))
            sol["p_stor_dn"]      = JuMP.value(var(nm, :p_stor_dn, u; nw))
        end
    else
        st = unit(nm, u; nw)::T
        sol["p_chg"] = max(-st.p_set, 0.0)
        sol["p_dch"] = max(st.p_set, 0.0)
        sol["e_stor"]  = st.e_init
    end

    return nothing
end

################################################################################
# Storage — the linearized formulation                                         #
################################################################################

"""
    fnct_unit(nm, T; nw)

Link the injection of every in-service storage unit to what it charges and
discharges. Reactive power plays no part in a linearized formulation.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:AbstractPowerFlowProblem,F<:LPFFormulation,T<:AbstractStorage}
    power = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_injection)

    for u in ids(nm, T; nw)
        power[u] = fnct_unit_injection!(nm, u, unit(nm, u; nw).p_set; nw)
    end

    return nothing
end

fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
               ) where {P<:AbstractDispatchProblem,F<:LPFFormulation,T<:AbstractStorage} =
    _constraint_storage_injection(nm, T, nw)

"link what every storage unit charges and discharges to the active power it injects, within the rating of its converter"
function _constraint_storage_injection(nm::NetworkModel, ::Type{T}, nw::Int) where {T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing

    p_chg, p_dch = var(nm, :p_chg; nw), var(nm, :p_dch; nw)
    power        = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_unit_injection)

    for u in ids(nm, T; nw)
        st = unit(nm, u; nw)::T
        p  = JuMP.@expression(nm.model, p_dch[u] - p_chg[u])
        power[u] = fnct_unit_injection!(nm, u, p; nw)

        # a unit that is held has the net injection of the base case, which that case's row bounds
        isfinite(st.s_max) && !is_held(nm, :unit, u; nw) || continue
        constrain!(nm, :cstr_stor_rating, (u, :max),
                   JuMP.@build_constraint(p <= st.s_max); nw)
        constrain!(nm, :cstr_stor_rating, (u, :min),
                   JuMP.@build_constraint(p >= -st.s_max); nw)
    end

    return nothing
end

################################################################################
# Storage — the redispatch problem                                             #
################################################################################

"""
    variable_unit(nm, T; nw)

The charge, discharge and state of charge of every in-service storage unit, plus
the volumes it moved away from its market schedule — and its reactive power
where the formulation has any.

The volumes are bounded by the headroom the ratings leave in each direction,
`p^{\\uparrow}_{u} \\le p^{\\text{sd,max}}_{u} - p^{\\text{s}}_{u}` and
`p^{\\downarrow}_{u} \\le p^{\\text{s}}_{u} + p^{\\text{sc,max}}_{u}`, clipped at
zero so that a market schedule outside the ratings can still be brought back
inside them.
"""
function variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                      ) where {P<:RedispatchProblem,F<:AbstractFormulationType,T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing
    variable_storage_active!(nm, T; nw)
    _variable_storage_redispatch(nm, T, nw)

    return nothing
end

function variable_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                      ) where {P<:RedispatchProblem,F<:AbstractACFormulation,T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing
    variable_storage_active!(nm, T; nw)
    variable_storage_reactive!(nm, T; nw)
    _variable_storage_redispatch(nm, T, nw)

    return nothing
end

function _variable_storage_redispatch(nm::NetworkModel, ::Type{T}, nw::Int) where {T<:AbstractStorage}
    variable_container!(nm, :p_stor_up, :p_stor_dn; nw)

    for u in ids(nm, T; nw)
        st = unit(nm, u; nw)::T

        variable!(nm, :p_stor_up, u; nw, start = 0.0,
                  lower = 0.0, upper = max(st.p_dch_max - st.p_set, 0.0))
        variable!(nm, :p_stor_dn, u; nw, start = 0.0,
                  lower = 0.0, upper = max(st.p_set + st.p_chg_max, 0.0))
    end

    return nothing
end

"""
    fnct_unit(nm, T; nw)

Link the injection of every in-service storage unit to what it injects, and
split that injection into the market schedule and the volumes moved away from
it,

```math
p^{\\text{sd}}_{u} - p^{\\text{sc}}_{u}
    = p^{\\text{s}}_{u} + p^{\\uparrow}_{u} - p^{\\downarrow}_{u} .
```

The market schedule is the setpoint `p_set` the unit already carries. Where it
varies over `:time` it is a whole schedule; where it is a plain zero — the
default — the unit was not scheduled by the market at all and every per unit it
moves counts as redispatch.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:RedispatchProblem,F<:IVRFormulation,T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing
    _constraint_storage_power(nm, T, nw)
    _constraint_storage_redispatch(nm, T, nw)

    return nothing
end

function fnct_unit(nm::NetworkModel{P,F}, ::Type{T}; nw::Int = nw_id_default(nm)
                        ) where {P<:RedispatchProblem,F<:LPFFormulation,T<:AbstractStorage}
    isempty(ids(nm, T; nw)) && return nothing
    _constraint_storage_injection(nm, T, nw)
    _constraint_storage_redispatch(nm, T, nw)

    return nothing
end

function _constraint_storage_redispatch(nm::NetworkModel, ::Type{T}, nw::Int
                                       ) where {T<:AbstractStorage}
    p_chg, p_dch         = var(nm, :p_chg;     nw), var(nm, :p_dch;     nw)
    p_stor_up, p_stor_dn = var(nm, :p_stor_up; nw), var(nm, :p_stor_dn; nw)
    split                = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_stor_redispatch)

    for u in ids(nm, T; nw)
        st = unit(nm, u; nw)::T
        split[u] = constrain!(nm, :cstr_stor_redispatch, u, JuMP.@build_constraint(
            p_dch[u] - p_chg[u] == st.p_set + p_stor_up[u] - p_stor_dn[u]); nw)
    end

    return nothing
end

"""
    redispatch_cost(nm, T, u; nw)

What storage unit `u` costs at network index `nw`,
`c^{\\uparrow}_{u} p^{\\uparrow}_{u} + c^{\\downarrow}_{u} p^{\\downarrow}_{u}`
plus its wear, see [`dispatch_cost`](@ref). Zero unless one of the prices was given.

The wear is in both because degradation does not care why the energy
moved: a battery asked to relieve a congestion wears exactly as much as one
following a market schedule, and the volumes priced by `c_up` and `c_dn`
are the deviation rather than the movement.
"""
function redispatch_cost(nm::NetworkModel, ::Type{T}, u::Int; nw::Int) where {T<:AbstractStorage}
    haskey(var(nm; nw), :p_stor_up) || return 0.0
    st = unit(nm, u; nw)::T

    expr = JuMP.@expression(nm.model,
        st.c_up * var(nm, :p_stor_up, u; nw) + st.c_dn * var(nm, :p_stor_dn, u; nw))
    JuMP.add_to_expression!(expr, _wear(nm, st, u, nw))

    return expr
end

"""
    redispatch_controls(nm, T)

A preventive storage unit holds its whole schedule across the contingencies:
what it charges and discharges, and so the trajectory of its state of charge
too. Tying only the net injection would leave the split between charging and
discharging free per contingency, and with it the energy the unit ends the
horizon on.
"""
redispatch_controls(::NetworkModel, ::Type{T}) where {T<:AbstractStorage} =
    (:p_chg, :p_dch, :p_stor_up, :p_stor_dn)

################################################################################
# Storage — across windows                                                     #
################################################################################

"""
    _with(st; kwargs...)

The storage unit `st` with the fields in `kwargs` replaced and every other field
copied by name, so that a field added to [`Storage`](@ref) travels through a
rolling horizon without a list that names it being changed.
"""
function _with(st::Storage; kwargs...)
    names  = fieldnames(Storage)
    fields = NamedTuple{names}(Tuple(getfield(st, f) for f in names))

    return Storage(; merge(fields, NamedTuple(kwargs))...)
end

"""
    interior_state(st)

The storage unit `st` with what belongs to the end of the problem released: `e_fin`, a
[`Pin`](@ref), a [`Cyclic`](@ref) end and a [`Floor`](@ref).

The counterpart of [`initial_state`](@ref), and the two are what make a rolling
horizon mean the same thing as the problem it is rolling. One carries the start
of a window forward from the window before it; this holds the *end* back, for a
window whose last time step is not the last time step of the problem.

Without it every window would be asked to arrive at `e_fin`, which is
[`EnergyGuide`-style stitching](@ref Storage) by another name: a target invented
for each batch because the batches do not talk to each other. They do talk here,
through `initial_state`, so only the window that actually reaches the end of the
horizon carries the target.

A price on the end, [`Value`](@ref), [`Soft`](@ref) or [`Quad`](@ref), stays. It is not a
target the batches have to agree on but what the energy left at the end of a window is worth,
and a window that cannot see past its end needs exactly that to know not to spend it.
"""
function interior_state(st::Storage)
    isnan(st.e_fin) && !any(_closes, st.terminal) && return st

    return _with(st; e_fin = NaN, terminal = AbstractTerminal[c for c in st.terminal if !_closes(c)])
end

"""
    _sliced(x, dim, indices)

The field `x` of a component over the network indices `indices` of `dim`, for [`window`](@ref):
the end conditions of a storage unit carry a profile that follows its window.
"""
_sliced(x::AbstractVector{<:AbstractTerminal}, dim::Dimension, indices::Vector{Int}) =
    AbstractTerminal[_sliced(c, dim, indices) for c in x]
_carries_profile(st::AbstractStorage) = any(c -> hasproperty(c, :e) && c.e isa NetworkVector, st.terminal)
_sliced(c::Pin, dim::Dimension, indices::Vector{Int}) = Pin(_sliced(c.e, dim, indices))
_sliced(c::Floor, dim::Dimension, indices::Vector{Int}) = Floor(_sliced(c.e, dim, indices))
_sliced(c::Soft, dim::Dimension, indices::Vector{Int}) =
    Soft(_sliced(c.e, dim, indices); c_up = c.c_up, c_dn = c.c_dn)
_sliced(c::Quad, dim::Dimension, indices::Vector{Int}) =
    Quad(_sliced(c.e, dim, indices); weight = c.weight)

"""
    initial_state(st, nm, n)

The storage unit `st` starting from the energy it holds at network index `n` of
the solved model `nm`.

This is the one thing a rolling horizon carries: everything else a window
decided it decides again, but the energy left in a battery at the end of a
committed step is a fact the next window inherits rather than a choice it makes.
Without it each window would start from `e_init` again and the unit
would appear to refill itself for free between them.

A unit out of service at `n` carries what it held there, see [`energy_at`](@ref), and not
the energy it started the window with, which would refill it across the boundary. The unit is
returned untouched where the model has no state of charge to read, i.e. where it was built for
a power flow rather than a dispatch problem.
"""
function initial_state(st::Storage, nm::NetworkModel, n::Int)
    nm isa NetworkModel{<:AbstractPowerFlowProblem} && return st

    return _with(st; e_init = _energy_value(energy_at(nm, st.id, n)),
                     e_cycl_init = _cycle_history(nm, st, n))
end

"""
    _cycle_history(nm, st, n)

What the storage unit `st` counted toward its cycle limit in the 24 hours up to network index `n` of
the solved model `nm`, as `(hours, energy)` per step, oldest first: what it carried into the window,
and then every step of the window up to `n`.

Only what can still count is kept, the entries that fit in 24 hours counted back from `n`, which is what
keeps this the length of a day and not of the roll. A unit with no cycle limit counts nothing and
returns what it had.
"""
function _cycle_history(nm::NetworkModel, st::Storage, n::Int)
    isfinite(st.k_cycl_max) || return st.e_cycl_init

    history = copy(st.e_cycl_init)
    for k in 1:coordinates(nm, n).time
        m    = similar_id(nm, n; time = k)
        h    = time_step(nm, m)
        chg  = _held(nm, :p_chg, st.id, m)
        dch  = _held(nm, :p_dch, st.id, m)
        push!(history, (h, chg === nothing ? 0.0 :
                           h * max(st.η_chg * JuMP.value(chg) + JuMP.value(dch) / st.η_dch, 0.0) / 2))
    end

    span, keep = 0.0, length(history) + 1
    for i in length(history):-1:1
        span += history[i][1]
        span > _CYCLE_WINDOW + 1e-9 && break
        keep = i
    end

    return history[keep:end]
end

_energy_value(e::Real) = float(e)
_energy_value(e::JuMP.VariableRef) = JuMP.value(e)
