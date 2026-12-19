################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the deterministic hosting capacity on a fixed fundamental (D9)      #
# v0.4.0 - typed fairness principles, exact Kalai-Smorodinsky maxima (D11)     #
################################################################################

export AbstractFairnessPrinciple, MaximumEfficiency, AbsoluteEquality, Maximin, KalaiSmorodinsky
export fnct_principle, harmonics_only, solve_hhc

################################################################################
# Hosting capacity — fairness principles                                       #
################################################################################

"""
    AbstractFairnessPrinciple

How a hosting capacity problem shares the capacity among the harmonic sources,
given to [`solve_hhc`](@ref) as `principle` (D11). With `m_{u,n}` the magnitude
of source `u` at index `n`, see `fnct_unit(nm, HarmonicSource)`, a principle
adds its constraints per index in [`fnct_principle`](@ref) and sets the
objective.
"""
abstract type AbstractFairnessPrinciple end

"""
    MaximumEfficiency()

Maximize the total magnitude, `∑ₙ ∑ᵤ m_{u,n}`, whoever injects it. The default.
"""
struct MaximumEfficiency <: AbstractFairnessPrinciple end

"""
    AbsoluteEquality()

Maximize the total magnitude with every source at one magnitude per index,
`m_{u,n} = m_{u',n}`.
"""
struct AbsoluteEquality <: AbstractFairnessPrinciple end

"""
    Maximin()

Maximize the smallest magnitude per index, `∑ₙ mₙ` with `mₙ ≤ m_{u,n}` for
every source, the variable `:i_magn_min`.
"""
struct Maximin <: AbstractFairnessPrinciple end

"""
    KalaiSmorodinsky()

Maximize the share `kₙ` of its own maximum every source gets per index,
`m_{u,n} = kₙ m^{\\text{max}}_{u,n}`, `∑ₙ kₙ`, the variable `:k_prop`. The
maximum of a source is the largest magnitude it can inject at that index with
every other source at zero, a maximum efficiency solve of its own,
see [`solve_hhc`](@ref). Only these exact maxima are offered (D11).
"""
struct KalaiSmorodinsky <: AbstractFairnessPrinciple end

"the fairness principle a hosting capacity model was given, maximum efficiency by default"
fairness_principle(nm::NetworkModel)::AbstractFairnessPrinciple =
    get(nm.ext, :principle, MaximumEfficiency())

"""
    decision_ids(nm)

The network indices at which the harmonic sources decide their magnitude: every
index of a deterministic problem, the mean of the expansion of a stochastic one,
see [`is_mean`](@ref).
"""
decision_ids(nm::NetworkModel) = nw_ids(nm)

"the magnitudes of the harmonic sources in service at `n`"
_magnitudes(nm::NetworkModel, n::Int) =
    [var(nm, :i_unit_magn, u; nw = n) for u in ids(nm, HarmonicSource; nw = n)]

"""
    fnct_principle(nm)
    fnct_principle(nm, principle; nw)

The constraints of the fairness principle of the model at every index where a
harmonic source decides its magnitude, see [`decision_ids`](@ref) and
[`AbstractFairnessPrinciple`](@ref).
"""
function fnct_principle(nm::NetworkModel)
    principle = fairness_principle(nm)
    for n in decision_ids(nm)
        isempty(ids(nm, HarmonicSource; nw = n)) && continue
        fnct_principle(nm, principle; nw = n)
    end

    return nothing
end

fnct_principle(::NetworkModel, ::MaximumEfficiency; nw::Int) = nothing

function fnct_principle(nm::NetworkModel, ::AbsoluteEquality; nw::Int)
    us = ids(nm, HarmonicSource; nw)
    m  = var(nm, :i_unit_magn; nw)
    for u in us[2:end]
        constrain!(nm, :cstr_hc_equality, u, JuMP.@build_constraint(m[u] == m[first(us)]); nw)
    end

    return nothing
end

function fnct_principle(nm::NetworkModel, ::Maximin; nw::Int)
    m     = var(nm, :i_unit_magn; nw)
    m_min = variable!(nm, :i_magn_min, 0; nw)                 # one per index
    for u in ids(nm, HarmonicSource; nw)
        constrain!(nm, :cstr_hc_maximin, u, JuMP.@build_constraint(m_min <= m[u]); nw)
    end

    return nothing
end

function fnct_principle(nm::NetworkModel, ::KalaiSmorodinsky; nw::Int)
    m     = var(nm, :i_unit_magn; nw)
    m_max = nm.ext[:i_magn_max]::Dict{Tuple{Int,Int},Float64}
    us    = ids(nm, HarmonicSource; nw)

    # an index where no source can inject on its own has no share to decide
    k = any(u -> m_max[(u, nw)] > 0, us) ? variable!(nm, :k_prop, 0; nw) : 0.0
    for u in us
        constrain!(nm, :cstr_hc_bargaining, u, JuMP.@build_constraint(m[u] == m_max[(u, nw)] * k); nw)
    end

    return nothing
end

"""
    objective(nm::NetworkModel{<:AbstractHostingCapacityProblem})

Maximize the hosting capacity as the fairness principle of the model measures
it, see [`AbstractFairnessPrinciple`](@ref).
"""
objective(nm::NetworkModel{P,F}) where {P<:AbstractHostingCapacityProblem,F<:AbstractFormulationType} =
    JuMP.@objective(nm.model, Max, _hosting_capacity(nm, fairness_principle(nm)))

"the measure of the hosting capacity a principle maximizes"
_hosting_capacity(nm::NetworkModel, ::Union{MaximumEfficiency,AbsoluteEquality}) =
    sum((m for n in decision_ids(nm) for m in _magnitudes(nm, n)); init = 0.0)
_hosting_capacity(nm::NetworkModel, ::Maximin) =
    sum((var(nm, :i_magn_min, 0; nw = n) for n in decision_ids(nm) if haskey(var(nm; nw = n), :i_magn_min)); init = 0.0)
_hosting_capacity(nm::NetworkModel, ::KalaiSmorodinsky) =
    sum((var(nm, :k_prop, 0; nw = n) for n in decision_ids(nm) if haskey(var(nm; nw = n), :k_prop)); init = 0.0)

################################################################################
# Hosting capacity — the fundamental and the harmonics                         #
################################################################################

"the coordinates along `:harmonic` whose order satisfies `pred`"
_harmonic_coordinates(dim::Dimension, pred) =
    [k for k in 1:dim_length(dim, :harmonic) if pred(dim_prop(dim, :harmonic, k, :h)::Int)]

"""
    harmonics_only(data)

The [`window`](@ref) of `data` over every harmonic but the fundamental: the
data a hosting capacity problem is posed over. Its network indices are
renumbered, its coordinates keep their order `:h`.
"""
harmonics_only(data::NetworkData) =
    window(data, :harmonic, _harmonic_coordinates(dimension(data), !=(1)))

"whether a termination status carries a solution worth reading"
_solved(status) = status in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL, MOI.LOCALLY_SOLVED, MOI.ALMOST_LOCALLY_SOLVED)

"""
    fundamental_point(data, optimizer; problem = HarmonicPowerFlowProblem, kwargs...)

Solve `data` at the fundamental only, as a [`HarmonicPowerFlowProblem`](@ref)
or a [`HarmonicOptimalPowerFlowProblem`](@ref), and return its
[`FundamentalPoint`](@ref). Other keyword arguments go to
[`instantiate_model`](@ref), e.g., the `ext` of an objective.

The data must hold one fundamental, i.e., no dimension but `:harmonic`, and a
fixed magnetising current, see [`FixedMagnetising`](@ref).
"""
function fundamental_point(data::NetworkData, optimizer;
                           problem::Type{<:Union{HarmonicPowerFlowProblem,HarmonicOptimalPowerFlowProblem}} =
                               HarmonicPowerFlowProblem, kwargs...)
    magnetising(data) isa FixedMagnetising ||
        throw(ArgumentError("the fundamental point is solved without the harmonics, which a " *
                            "voltage-dependent magnetising current needs, use `FixedMagnetising()`"))
    fd = window(data, :harmonic, _harmonic_coordinates(dimension(data), ==(1)))
    length(nw_ids(fd)) == 1 ||
        throw(ArgumentError("the data hold $(length(nw_ids(fd))) fundamentals, a fundamental point is one"))

    nm = instantiate_model(fd, problem, HarmonicIVRFormulation; kwargs...)
    optimize_model!(nm, optimizer; report = (; node = false, edge = false, unit = false))
    status = JuMP.termination_status(nm.model)
    _solved(status) ||
        error("the fundamental did not solve, termination status $status")

    return _fundamental_point(nm, only(nw_ids(fd)))
end

"the operating point a solved model holds at index `n`"
function _fundamental_point(nm::NetworkModel, n::Int)
    value((r, i)) = complex(JuMP.value(r), JuMP.value(i))

    v      = Dict(i => value(_voltage(nm, i, n)) for i in ids(nm, Node; nw = n))
    i_term = Dict((e, t) => value((var(nm, :i_term_real, a; nw = n), var(nm, :i_term_imag, a; nw = n)))
                  for e in ids(nm, AbstractEdge; nw = n) for (t, a) in enumerate(edge_arcs(nm, e; nw = n)))
    i_unit = Dict(u => value((var(nm, :i_unit_real, u; nw = n), var(nm, :i_unit_imag, u; nw = n)))
                  for u in ids(nm, AbstractUnit; nw = n))

    return FundamentalPoint(v, i_term, i_unit)
end

################################################################################
# Hosting capacity — builder                                                   #
################################################################################

"""
    variable_node_voltage(nm::NetworkModel{<:AbstractHostingCapacityProblem}; nw)

The voltages at the harmonics, unbounded: the magnitude limits of a node are
those of the fundamental, which is data here, and a response to a unit
current, see [`HarmonicResponseProblem`](@ref), may lie far beyond them. They
start at zero, which a harmonic voltage is close to, where a start at the
fundamental puts a local solver of the stochastic problem far from any
feasible point.
"""
function variable_node_voltage(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                              ) where {P<:AbstractHostingCapacityProblem,F<:IVRFormulation}
    I = ids(nm, Node; nw)
    variables!(nm, :v_real, I; nw, start = _ -> 0.0)
    variables!(nm, :v_imag, I; nw, start = _ -> 0.0)

    return nothing
end

"""
    fnct_node_voltage_reference(nm::NetworkModel{<:AbstractHostingCapacityProblem}; nw)

Fix the complex voltage of every reference node at the harmonics, as a load
flow does: a clean bus is an ideal source, zero at the harmonics, see
[`harmonic_data`](@ref). A dispatch problem fixes the angle only and leaves the
magnitude to the box of the node, which the voltages of a hosting capacity do
not have.
"""
function fnct_node_voltage_reference(nm::NetworkModel{P,F}; nw::Int = nw_id_default(nm)
                                    ) where {P<:AbstractHostingCapacityProblem,F<:IVRFormulation}
    v_real, v_imag = var(nm, :v_real; nw), var(nm, :v_imag; nw)

    reference = get!(() -> Dict{Int,Any}(), con(nm; nw), :cstr_node_voltage_reference)
    for i in reference_nodes(nm; nw)
        nd = node(nm, i; nw)
        reference[i] = (
            constrain!(nm, :cstr_node_voltage_reference, (i, :real),
                       JuMP.@build_constraint(v_real[i] == nd.v_magn_set * cos(nd.v_angl_set)); nw),
            constrain!(nm, :cstr_node_voltage_reference, (i, :imag),
                       JuMP.@build_constraint(v_imag[i] == nd.v_magn_set * sin(nd.v_angl_set)); nw))
    end

    fnct_node_voltage_anchor(nm; nw)

    return nothing
end

"""
    build_model!(nm::NetworkModel{<:HostingCapacityProblem,<:HarmonicIVRFormulation})
    build_model!(nm::NetworkModel{<:StochasticHostingCapacityProblem,<:HarmonicIVRFormulation})

Build a hosting capacity over the harmonics of
[`harmonics_only`](@ref), with the fundamental as data, the
[`FundamentalPoint`](@ref) in `ext[:fundamental]` (D9). The network equations
are linear at every harmonic, the harmonic sources decide their magnitude at
the angle of their reference, the limits are cones around the fundamental, see
[`fnct_limit`](@ref), and the fairness principle shares the capacity, see
[`fnct_principle`](@ref). The program is a second order cone program.

The stochastic problem is the same model over one more dimension, `:pce`, see
[`solve_shhc`](@ref): the network equations hold at every coefficient of the
expansion, the harmonic sources decide their magnitude at the mean and draw
their random angle, see [`fnct_unit_coupling`](@ref), and the limits are chance
constraints. The program is then a nonconvex quadratic one.

The response problem is the same model over the `:source` dimension, without
principle or objective, see [`limit_responses`](@ref).

The voltage magnitude and edge rating limits of a dispatch problem are left
out: they are limits of the fundamental, which is data here.
"""
function build_model!(nm::NetworkModel{P,F}) where {P<:AbstractHostingCapacityProblem,F<:HarmonicIVRFormulation}
    for n in nw_ids(nm)
        variable_node_voltage(nm; nw = n)
        variable_edge(nm; nw = n)
        variable_unit(nm; nw = n)

        fnct_node_voltage_reference(nm; nw = n)
        fnct_node_balance(nm; nw = n)
        fnct_edge(nm; nw = n)
        fnct_unit(nm; nw = n)
    end

    fnct_edge_coupling(nm)
    fnct_unit_coupling(nm)
    fnct_limit(nm)
    fnct_excitation(nm)
    fnct_principle(nm)

    objective(nm)

    return nm
end

register_model!(HostingCapacityProblem, HarmonicIVRFormulation)

"""
    _principle_data(principle, problem, data, optimizer, ext)

What a fairness principle needs before its own solve of `problem`, as entries
of the `ext` of the model: nothing, but the exact maxima `:i_magn_max` of
[`KalaiSmorodinsky`](@ref), each a maximum efficiency solve of `problem`.
"""
_principle_data(::AbstractFairnessPrinciple, ::Type, data::NetworkData, optimizer, ext) = Dict{Symbol,Any}()

function _principle_data(::KalaiSmorodinsky, problem::Type{<:AbstractHostingCapacityProblem},
                         data::NetworkData, optimizer, ext)
    nm = instantiate_model(data, problem, HarmonicIVRFormulation;
                           ext = merge(ext, Dict{Symbol,Any}(:principle => MaximumEfficiency())))
    JuMP.set_optimizer(nm.model, optimizer)
    JuMP.set_silent(nm.model)

    sources = sort!([u for (u, c) in units(network(nm)) if c isa HarmonicSource])
    m_max   = Dict{Tuple{Int,Int},Float64}()
    for u in sources
        for n in decision_ids(nm), w in ids(nm, HarmonicSource; nw = n)
            m = var(nm, :i_unit_magn, w; nw = n)
            w == u ? bound!(m; lower = 0.0) : bound!(m; fix = 0.0)
        end
        JuMP.optimize!(nm.model)
        status = JuMP.termination_status(nm.model)
        _solved(status) ||
            error("the maximum of harmonic source $u alone did not solve, termination status $status; " *
                  "an unbounded one means no limit binds it")
        for n in decision_ids(nm), w in ids(nm, HarmonicSource; nw = n)
            w == u && (m_max[(u, n)] = JuMP.value(var(nm, :i_unit_magn, u; nw = n)))
        end
    end

    return Dict{Symbol,Any}(:i_magn_max => m_max)
end

"""
    solve_hhc(data, optimizer, fundamental; principle = MaximumEfficiency(),
              angle_reference = LocalAngle(), kwargs...)

Solve a [`HostingCapacityProblem`](@ref) in the
[`HarmonicIVRFormulation`](@ref) over the harmonics of `data`, see
[`harmonics_only`](@ref), around the [`FundamentalPoint`](@ref)
`fundamental`, e.g., from [`fundamental_point`](@ref). `principle` is an
[`AbstractFairnessPrinciple`](@ref) and `angle_reference` an
[`AbstractAngleReference`](@ref). `optimizer` must take second order cones.
Other keyword arguments go to [`solve_model`](@ref).

The network indices of the result are those of the window, each holding its
order under `"h"`.

# Examples
```julia
julia> data = harmonic_data(case; harmonics = [1, 3, 5, 7]);

julia> fp = fundamental_point(data, Ipopt.Optimizer);

julia> result = solve_hhc(data, Clarabel.Optimizer, fp; principle = Maximin());
```
"""
function solve_hhc(data::NetworkData, optimizer, fundamental::FundamentalPoint;
                   principle::AbstractFairnessPrinciple = MaximumEfficiency(),
                   angle_reference::AbstractAngleReference = LocalAngle(), kwargs...)
    hd  = harmonics_only(data)
    ext = Dict{Symbol,Any}(:fundamental => fundamental, :principle => principle,
                           :angle_reference => angle_reference)
    merge!(ext, _principle_data(principle, HostingCapacityProblem, hd, optimizer, ext))

    return solve_model(hd, HostingCapacityProblem, HarmonicIVRFormulation, optimizer;
                       ext, solution_processors = [_harmonic_orders!], kwargs...)
end

"write the order `h` of every network index into a solution"
function _harmonic_orders!(nm::NetworkModel, result::Dict{String,Any})
    haskey(result, "solution") || return nothing
    for (n, sol) in result["solution"]["nw"]
        sol["h"] = harmonic_order(nm, parse(Int, n))
    end

    return nothing
end
