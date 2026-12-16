################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - a case posed over the harmonic dimension                            #
################################################################################

export harmonic_data, ihd_limits, thd_limits

################################################################################
# Standards                                                                    #
################################################################################

"""
    ihd_limits

The individual harmonic distortion limits of the voltage per standard, as a
`Dict` from the name of the standard to the limit at the orders `1:50` [pu/pu].
A bus names its standard in the column `standard` of `bus_harmonics`.
"""
const ihd_limits = Dict{String,Vector{Float64}}(
    "IEC61000-2-4:2002, Cl. 2" =>  [1.00000, 0.02000, 0.05000, 0.01000, 0.06000,
                                    0.00500, 0.05000, 0.00500, 0.01500, 0.00500,
                                    0.03500, 0.00458, 0.03000, 0.00429, 0.00400,
                                    0.00406, 0.02000, 0.00389, 0.01761, 0.00375,
                                    0.00200, 0.00364, 0.01408, 0.00354, 0.01275,
                                    0.00346, 0.00200, 0.00339, 0.01061, 0.00333,
                                    0.00975, 0.00328, 0.00200, 0.00324, 0.00833,
                                    0.00319, 0.00773, 0.00316, 0.00200, 0.00313,
                                    0.00671, 0.00310, 0.00627, 0.00307, 0.00200,
                                    0.00304, 0.00551, 0.00302, 0.00518, 0.00300],
    "IEC61000-3-6:2008" =>         [1.00000, 0.01400, 0.02000, 0.00800, 0.02000,
                                    0.00400, 0.02000, 0.00400, 0.01000, 0.00350,
                                    0.01500, 0.00318, 0.01500, 0.00296, 0.00300,
                                    0.00279, 0.01200, 0.00266, 0.01074, 0.00255,
                                    0.00200, 0.00246, 0.00887, 0.00239, 0.00816,
                                    0.00233, 0.00200, 0.00228, 0.00703, 0.00223,
                                    0.00658, 0.00219, 0.00200, 0.00216, 0.00583,
                                    0.00213, 0.00551, 0.00210, 0.00200, 0.00208,
                                    0.00498, 0.00205, 0.00474, 0.00203, 0.00200,
                                    0.00201, 0.00434, 0.00200, 0.00416, 0.00198],
    "AS/NZS61000-3-6" =>           [1.00000, 0.02000, 0.05000, 0.01000, 0.05000,
                                    0.00500, 0.05000, 0.00500, 0.01500, 0.00500,
                                    0.03500, 0.00200, 0.03000, 0.00200, 0.00300,
                                    0.00200, 0.02000, 0.00200, 0.01500, 0.00200,
                                    0.00200, 0.00200, 0.01500, 0.00200, 0.01500,
                                    0.00200, 0.00200, 0.00200, 0.01483, 0.00200,
                                    0.01087, 0.00200, 0.00200, 0.00200, 0.00986,
                                    0.00200, 0.00943, 0.00200, 0.00200, 0.00200,
                                    0.00871, 0.00200, 0.00840, 0.00200, 0.00200,
                                    0.00200, 0.00785, 0.00200, 0.00761, 0.00200],
    "IEEE519-2022-1/69kV" =>       [1.0; fill(0.030, 49)],
    "IEEE519-2022-69/161kV" =>     [1.0; fill(0.015, 49)])

"""
    thd_limits

The total harmonic distortion limits of the voltage per standard [pu/pu], see
[`ihd_limits`](@ref).
"""
const thd_limits = Dict{String,Float64}(
    "IEC61000-2-4:2002, Cl. 2" => 0.080,
    "IEC61000-3-6:2008"        => 0.080,
    "AS/NZS61000-3-6"          => 0.080,
    "IEEE519-2022-1/69kV"      => 0.050,
    "IEEE519-2022-69/161kV"    => 0.025)

"the standard a clean bus names, which sets no limit: its harmonic voltages are zero"
const _CLEAN_BUS_STANDARD = "Clean Bus"

################################################################################
# From a case to a network over the harmonics                                  #
################################################################################

"""
    harmonic_data(case; harmonics, line_model = LumpedLine(), line_models = Dict(),
                  excitations = TransformerExcitation[], magnetising = FixedMagnetising())
    harmonic_data(path; kwargs...)

Pose a case, see [`read_case`](@ref), over the [`harmonic_dimension`](@ref) of
the orders `harmonics`, and return it as a [`NetworkData`](@ref).

There is one extended graph. What a component is at a harmonic is data: a
[`NetworkVector`](@ref) over `:harmonic` for every field that depends on the
order, and a status per harmonic for every component that exists at some orders
only. The fundamental is the Matpower case as NetworkModelBuilder reads it.

| Case                                  | At the fundamental     | At a harmonic `h`                                        |
|:--------------------------------------|:-----------------------|:---------------------------------------------------------|
| bus of type 4, a clean bus            | reference node         | reference node at zero voltage, with an ideal source     |
| any other bus                         | node                   | `PQ` node                                                |
| branch                                | π-section              | π-section of its line model, `line_models[e]` or `line_model` |
| branch with a ratio, angle or `vg`, row of `xfmr` | transformer | transformer, vector group shift by sequence, zero-sequence equivalent at triplen `h` |
| generator                             | generator              | its subtransient impedance as a shunt, from `gen_sc` or `gen_imp` |
| `Pd`, `Qd` of a bus                   | load                   | a [`HarmonicSource`](@ref), spectrum from `bus_harmonics` |
| `Gs`, `Bs` of a bus                   | shunt                  | shunt, capacitive part times `h`, inductive part over `h` |
| row of `shunt_filter`                 | shunt                  | shunt `1/(r + j(h xl - xc/h))`                           |
| row of `filter` of kind `'a'`         | an [`ActiveFilter`](@ref) | the same                                              |

The ratings and the standards of the case become limits, see [`limits`](@ref):
a branch or transformer rating `rateA` is a root mean square current limit at
every terminal, `rateA / Vmin`, a bus has a limit on the root mean square of its
voltage between `Vmin` and `Vmax`, and the total and individual harmonic
distortion limits of its standard. A generator or a harmonic source is limited
only where the case gives its current rating `c_rating` [pu] (D8).

The cores of `excitations`, see [`TransformerExcitation`](@ref), draw their
magnetising current as `magnetising` says, a fixed admittance by default or a
[`VoltageDependentMagnetising`](@ref) current.

Missing zero-sequence data at a triplen harmonic are an error (D3), see
[`LumpedLine`](@ref), the transformer columns `vg`, `gnd1` and `gnd2`, and the
generator columns `rsc0` and `xsc0`.
"""
function harmonic_data(case::Dict{String,Any}; harmonics::AbstractVector{<:Integer},
                       line_model::AbstractLineModel = LumpedLine(),
                       line_models::AbstractDict{Int,<:AbstractLineModel} = Dict{Int,AbstractLineModel}(),
                       excitations::AbstractVector{<:TransformerExcitation} = TransformerExcitation[],
                       magnetising::AbstractMagnetising = FixedMagnetising())
    dim  = harmonic_dimension(harmonics)
    fund = network(_matpower_network(_fundamental_case(case)))
    hb   = _HarmonicBuild(case, dim, fund, _magnetising_susceptances(case, fund, excitations, magnetising))

    _harmonic_nodes!(hb)
    _harmonic_branches!(hb, line_model, line_models)
    _harmonic_transformers!(hb)
    _harmonic_generators!(hb)
    _harmonic_loads!(hb)
    _harmonic_shunts!(hb)
    _harmonic_filters!(hb)

    net = Network(hb.I, hb.E, hb.U; dim)
    ext = Dict{Symbol,Any}(:limits => hb.limits, :case => case, :magnetising => magnetising)
    magnetising isa VoltageDependentMagnetising &&
        (ext[:excitations] = Vector{TransformerExcitation}(excitations))
    return NetworkData(net; name = String(case["name"]), s_base_mva = case["baseMVA"], ext)
end

harmonic_data(path::AbstractString; kwargs...) = harmonic_data(read_case(path); kwargs...)

"""
    _HarmonicBuild

The state of one call to [`harmonic_data`](@ref): the case, the dimension, the
fundamental network as NetworkModelBuilder reads it, and the components and
limits written so far.
"""
struct _HarmonicBuild
    case  ::Dict{String,Any}
    dim   ::Dimension
    fund  ::Network
    base  ::Float64
    clean ::Set{Int}
    b_mgnt::Dict{Int,Float64}
    I     ::Dict{Int,AbstractNode}
    E     ::Dict{Int,AbstractEdge}
    U     ::Dict{Int,AbstractUnit}
    limits::Vector{AbstractLimit}
end

function _HarmonicBuild(case::Dict{String,Any}, dim::Dimension, fund::Network,
                        b_mgnt::Dict{Int,Float64})
    clean = Set(Int(r["bus_i"]) for r in case["bus"] if Int(r["type"]) == 4)
    return _HarmonicBuild(case, dim, fund, case["baseMVA"], clean, b_mgnt,
                          Dict{Int,AbstractNode}(), Dict{Int,AbstractEdge}(),
                          Dict{Int,AbstractUnit}(fund.unit), AbstractLimit[])
end

"the next free edge identifier, after every row of `branch` and `xfmr`"
_next_edge(hb::_HarmonicBuild) =
    max(length(get(hb.case, "branch", ())) + length(get(hb.case, "xfmr", ())),
        maximum(keys(hb.E); init = 0)) + 1

"the next free unit identifier"
_next_unit(hb::_HarmonicBuild) = maximum(keys(hb.U); init = 0) + 1

"""
    _magnetising_susceptances(case, fund, excitations, magnetising)

The fundamental magnetising susceptance of every transformer that has one, by
edge identifier: the column `bsh` of an `xfmr` row, and for a transformer with
an excitation the one its core gives under a [`FixedMagnetising`](@ref) model,
or none under a [`VoltageDependentMagnetising`](@ref) one, whose current takes
its place.
"""
function _magnetising_susceptances(case::Dict{String,Any}, fund::Network,
                                   excitations::AbstractVector{<:TransformerExcitation},
                                   magnetising::AbstractMagnetising)
    nbr  = length(get(case, "branch", ()))
    rows = get(case, "xfmr", Dict{String,Any}[])
    b    = Dict{Int,Float64}(nbr + k => Float64(row["bsh"]) for (k, row) in enumerate(rows)
                             if haskey(row, "bsh"))

    for exc in excitations
        e = exc.transformer
        f = if nbr < e <= nbr + length(rows)
            Int(rows[e - nbr]["f_bus"])
        elseif 1 <= e <= nbr && _is_transformer_row(case["branch"][e])
            Int(case["branch"][e]["fbus"])
        else
            throw(ArgumentError("the excitation names transformer $e, which is not a transformer of the case"))
        end
        b[e] = magnetising isa FixedMagnetising ?
            _magnetising_susceptance(exc, fund.node[f].v_base_kv, case["baseMVA"], magnetising.f_hz) : 0.0
    end

    return b
end

"""
    _per_harmonic(f, hb)

The [`NetworkVector`](@ref) of `f(h, sequence)` over the network indices, or the
plain value where `f` gives the same value at every harmonic.
"""
_per_harmonic(f, hb::_HarmonicBuild) = _per_harmonic(f, hb.dim)

function _per_harmonic(f, dim::Dimension)
    values = [f(harmonic_order(dim, n), harmonic_sequence(dim, n)) for n in nw_ids(dim)]
    return allequal(values) ? first(values) : NetworkVector(values)
end

"a status that is `status` where `at(h, sequence)` holds and `false` elsewhere"
_status_where(hb::_HarmonicBuild, status::Bool, at) =
    _per_harmonic((h, s) -> status && at(h, s), hb)

"whether `h` is the fundamental"
_is_fund(h, _) = h == 1

"whether `h` is a harmonic, i.e., not the fundamental"
_is_harm(h, _) = h != 1

"the case with its clean buses made reference buses, as NetworkModelBuilder's reader takes it"
function _fundamental_case(case::Dict{String,Any})
    mp = Dict{String,Any}("name" => String(case["name"]), "baseMVA" => case["baseMVA"])
    for key in ("bus", "gen", "branch")
        mp[key] = _case_matrix(case, key)
    end
    bus = mp["bus"]
    bus[bus[:, 2] .== 4, 2] .= 3
    gc = _case_matrix(case, "gencost")
    gc === nothing || (mp["gencost"] = gc)
    return mp
end

"the row of table `key` of the case that belongs to the `k`th row of `bus`, `gen` or `branch`, or an empty row"
function _side_row(hb::_HarmonicBuild, key::String, k::Int)
    rows = get(hb.case, key, Dict{String,Any}[])
    isempty(rows) && return Dict{String,Any}()
    k <= length(rows) || return Dict{String,Any}()
    return rows[k]
end

"the position of bus `i` in the `bus` table of the case"
_bus_row_index(hb::_HarmonicBuild, i::Int) =
    findfirst(r -> Int(r["bus_i"]) == i, hb.case["bus"])

################################################################################
# Nodes                                                                        #
################################################################################

"""
    _harmonic_nodes!(hb)

A clean bus is an ideal voltage source: a reference node at every harmonic,
whose voltage magnitude is held at the setpoint of the case at the fundamental,
by its setpoint and both bounds, and at zero at the harmonics. Any other bus is a
`PQ` node at the harmonics, with a lower voltage bound of zero there. A bus that
is not clean gets the limits on its root mean square voltage and those of its
standard.
"""
function _harmonic_nodes!(hb::_HarmonicBuild)
    for (i, nd) in hb.fund.node
        nd = nd::Node
        if i in hb.clean
            hb.I[i] = Node(; id = i, name = nd.name, type = REF,
                           v_magn_set = _per_harmonic((h, _) -> h == 1 ? nd.v_magn_set : 0.0, hb),
                           v_angl_set = _per_harmonic((h, _) -> h == 1 ? nd.v_angl_set : 0.0, hb),
                           v_magn_min = _per_harmonic((h, _) -> h == 1 ? nd.v_magn_set : 0.0, hb),
                           v_magn_max = _per_harmonic((h, _) -> h == 1 ? nd.v_magn_set : 0.0, hb),
                           v_base_kv = nd.v_base_kv, area = nd.area, zone = nd.zone,
                           status = nd.status, ext = merge(nd.ext, Dict{Symbol,Any}(:clean => true)))
            continue
        end

        hb.I[i] = Node(; id = i, name = nd.name,
                       type = _per_harmonic((h, _) -> h == 1 ? nd.type : PQ, hb),
                       v_magn_set = nd.v_magn_set, v_angl_set = nd.v_angl_set,
                       v_magn_min = _per_harmonic((h, _) -> h == 1 ? nd.v_magn_min : 0.0, hb),
                       v_magn_max = nd.v_magn_max, v_base_kv = nd.v_base_kv,
                       area = nd.area, zone = nd.zone, status = nd.status, ext = nd.ext)

        dim_length(hb.dim) > 1 || continue
        push!(hb.limits, VoltageRMSLimit(i, nd.v_magn_min, nd.v_magn_max))
        _standard_limits!(hb, i)
    end

    return nothing
end

"the distortion limits of the standard bus `i` names in `bus_harmonics`, if any"
function _standard_limits!(hb::_HarmonicBuild, i::Int)
    row = _side_row(hb, "bus_harmonics", _bus_row_index(hb, i))
    haskey(row, "standard") || return nothing
    std = String(row["standard"])
    std == _CLEAN_BUS_STANDARD && return nothing
    haskey(ihd_limits, std) && haskey(thd_limits, std) ||
        throw(ArgumentError("bus $i names the standard `$std`, which is not one of " *
                            "$(join(sort!(collect(keys(ihd_limits))), ", "))"))

    ihd = ihd_limits[std]
    hs  = [harmonic_order(hb.dim, n) for n in nw_ids(hb.dim) if harmonic_order(hb.dim, n) > 1]
    for h in hs
        h <= length(ihd) ||
            throw(ArgumentError("the standard `$std` of bus $i gives no limit at order $h, it stops at $(length(ihd))"))
    end
    push!(hb.limits, VoltageTHDLimit(i, thd_limits[std]))
    push!(hb.limits, VoltageIHDLimit(i, Dict(h => ihd[h] for h in hs)))

    return nothing
end

################################################################################
# Branches                                                                     #
################################################################################

"whether a row of `branch` is a transformer: it has a ratio, a phase shift or a vector group"
_is_transformer_row(row::Dict{String,Any}) =
    (row["ratio"] != 0 && row["ratio"] != 1) || row["angle"] != 0 || haskey(row, "vg")

"""
    _harmonic_branches!(hb, line_model, line_models)

Every row of `branch` that is not a transformer becomes a [`Branch`](@ref)
whose π-section at each harmonic is given by its line model. A branch with
`x0 = Inf` is out of service at the triplen harmonics. Its rating `rateA`
becomes a root mean square current limit at both terminals.
"""
function _harmonic_branches!(hb::_HarmonicBuild, line_model::AbstractLineModel,
                             line_models::AbstractDict{Int,<:AbstractLineModel})
    for (e, row) in enumerate(get(hb.case, "branch", Dict{String,Any}[]))
        _is_transformer_row(row) && continue
        model  = get(line_models, e, line_model)
        f, t   = Int(row["fbus"]), Int(row["tbus"])
        in_svc = row["status"] > 0
        open0  = _zero_sequence_open(row)

        r, x, g, b = _line_pi(hb.dim, row, model)
        hb.E[e] = Branch(; id = e, name = "branch $e", terminals = [f, t],
                         r, x, g_shnt = g, b_shnt = b,
                         v_angl_min = _angle_limit(hb, row, "angmin", -1),
                         v_angl_max = _angle_limit(hb, row, "angmax", +1),
                         status = _per_harmonic((h, s) -> in_svc && !(s isa ZeroSequence && open0), hb),
                         ext = Dict{Symbol,Any}(:source_id => (f, t, e)))

        _edge_current_limits!(hb, "branch $e", e, row["rateA"], [f, t])
    end

    return nothing
end

"""
    _line_pi(dim, row, model)

The π-section `(r, x, g, b)` of the branch `row` under the line model `model`
at every harmonic of `dim`, each a [`NetworkVector`](@ref) where it varies. A
branch that carries no zero-sequence current keeps its fundamental π-section at
the triplen harmonics, where it is out of service.
"""
function _line_pi(dim::Dimension, row::Dict{String,Any}, model::AbstractLineModel)
    open0 = _zero_sequence_open(row)
    pi    = _per_harmonic(dim) do h, s
        s isa ZeroSequence && open0 ? line_parameters(model, row, 1, PositiveSequence()) :
                                      line_parameters(model, row, h, s)
    end
    part(k) = pi isa NetworkVector ? NetworkVector([p[k] for p in pi.data]) : pi[k]

    return part(1), part(2), part(3), part(4)
end

"the angle difference limit of a branch row at the fundamental, none at the harmonics"
_angle_limit(hb::_HarmonicBuild, row::Dict{String,Any}, col::String, side::Int) =
    _per_harmonic((h, _) -> h == 1 ? deg2rad(Float64(get(row, col, side * 360.0))) : side * Inf, hb)

"""
    _edge_current_limits!(hb, name, e, rate, nodes; twin)

A root mean square current limit at every terminal of edge `e`, from its rating
`rate` [MVA] at the lowest voltage bound of the terminal's node. A rating of zero
sets none. `twin` maps a terminal to the current that carries it at the triplen
harmonics, see [`_zero_sequence_equivalent!`](@ref).
"""
function _edge_current_limits!(hb::_HarmonicBuild, name::String, e::Int, rate::Real,
                               nodes::Vector{Int}; twin = Dict{Int,Any}())
    rate > 0 || return nothing
    vmin = minimum(hb.fund.node[i].v_magn_min for i in nodes)
    vmin > 0 || throw(ArgumentError("$name has a rating, but a terminal node has Vmin = 0, so no current limit follows from it"))
    for k in eachindex(nodes)
        terms = Union{TerminalCurrent,UnitCurrent}[TerminalCurrent(e, k)]
        haskey(twin, k) && push!(terms, twin[k])
        push!(hb.limits, CurrentRMSLimit("$name, terminal $k", terms, rate / hb.base / vmin))
    end
    return nothing
end

################################################################################
# Transformers                                                                 #
################################################################################

"""
    _Winding

What the zero sequence sees of one winding of a transformer: how it is
connected, its leakage impedance at the fundamental (`r` and `x`, behind the
ratio) and its neutral earthing impedance (`re`, `xe`, at the terminal side).
"""
struct _Winding
    config::Symbol      # :earthed, :open or :delta
    r     ::Float64
    x     ::Float64
    re    ::Float64
    xe    ::Float64
end

"""
    _winding(hb, node, letter, gnd, r, x, re, xe, name, k)

Winding `k` of transformer `name` at `node`: its connection from its vector group
`letter` and earthing flag `gnd`, its leakage `r + j x` and its neutral earthing
`re + j xe`. A winding at a star point, a bus with `star_point = 1` in
`bus_harmonics`, i.e., the common node of the windings of a three-winding unit
modelled as two-winding transformers, passes zero-sequence current to that node
whatever its letter: it is an earthed star without neutral impedance there.
"""
function _winding(hb::_HarmonicBuild, node::Int, letter::Char, gnd, r::Float64, x::Float64,
                  re::Float64, xe::Float64, name::String, k::Int)
    row = _side_row(hb, "bus_harmonics", _bus_row_index(hb, node))
    Int(get(row, "star_point", 0)) == 1 && return _Winding(:earthed, r, x, 0.0, 0.0)
    return _Winding(_winding_config(letter, gnd, name, k), r, x, re, xe)
end

"the connection of a winding from its vector group letter and its earthing flag"
function _winding_config(letter::Char, gnd, name::String, k::Int)
    letter = uppercase(letter)
    letter == 'D' && return :delta
    letter in ('Y', 'Z') ||
        throw(ArgumentError("$name has the winding letter `$letter` in its vector group, which is not one of D, Y and Z"))
    gnd === nothing &&
        throw(ArgumentError("$name has a star winding $k without its earthing: give `gnd$k` (1 earthed, 0 not)"))
    return Int(gnd) == 1 ? :earthed : :open
end

"""
    _vector_group_angle(vg, sequence)

The phase shift of the vector group `vg`, e.g., `"Yd11"`, in the `sequence` [rad]:
`-k π/6` in the positive, `+k π/6` in the negative and zero in the zero sequence,
with `k` the clock number.
"""
function _vector_group_angle(vg::AbstractString, seq::AbstractSequence)
    k = parse(Int, vg[3:end])
    seq isa PositiveSequence && return rem2pi(-k * pi / 6, RoundNearest)
    seq isa NegativeSequence && return rem2pi(+k * pi / 6, RoundNearest)
    return 0.0
end

"the zero-sequence polarity of two star windings: clocks 2, 6 and 10 reverse all three phases"
_zero_sequence_star_angle(vg::AbstractString) = mod(parse(Int, vg[3:end]), 4) == 2 ? Float64(pi) : 0.0

"""
    _harmonic_transformers!(hb)

Every row of `branch` with a ratio, an angle or a vector group `vg`, and every
row of `xfmr`, becomes a two-winding [`Transformer`](@ref). The leakage
resistance scales with `√h` and the reactance with `h`. The vector group adds
its phase shift by sequence to the ratio angle of winding 1. At the triplen
harmonics the transformer is out of service and its zero-sequence equivalent
takes its place, see [`_zero_sequence_equivalent!`](@ref).

A row of `branch` holds its leakage impedance on winding 1 and its charging
split over both windings, as NetworkModelBuilder reads it. A row of `xfmr` holds
`r1 + j xsc` on winding 1, `r2` on winding 2 and its core conductance `gsh` at
the star point, with the magnetising susceptance `bsh / h` there where the row
has a column `bsh`, or where an excitation gives its core, see
[`FixedMagnetising`](@ref). A row of `branch` has no magnetising branch.
"""
function _harmonic_transformers!(hb::_HarmonicBuild)
    rows = Tuple{Int,Dict{String,Any},Symbol}[]
    for (e, row) in enumerate(get(hb.case, "branch", Dict{String,Any}[]))
        _is_transformer_row(row) && push!(rows, (e, row, :branch))
    end
    nbr = length(get(hb.case, "branch", ()))
    for (k, row) in enumerate(get(hb.case, "xfmr", Dict{String,Any}[]))
        push!(rows, (nbr + k, row, :xfmr))
    end

    for (e, row, kind) in rows
        _harmonic_transformer!(hb, e, row, Val(kind))
    end

    return nothing
end

"the transformer of the branch row `row`, edge `e`, at every harmonic"
function _harmonic_transformer!(hb::_HarmonicBuild, e::Int, row::Dict{String,Any}, ::Val{:branch})
    f, t   = Int(row["fbus"]), Int(row["tbus"])
    name   = "transformer $e"
    tm     = row["ratio"] == 0 ? 1.0 : Float64(row["ratio"])
    shift  = deg2rad(Float64(row["angle"]))
    vg     = haskey(row, "vg") ? String(row["vg"]) : nothing
    r, x, b = Float64(row["r"]), Float64(row["x"]), Float64(row["b"])

    windings = if vg === nothing
        nothing
    else
        r0, x0 = Float64(get(row, "r0", r)), Float64(get(row, "x0", x))
        [_winding(hb, f, vg[1], get(row, "gnd1", nothing), r0, x0,
                  Float64(get(row, "re1", 0.0)), Float64(get(row, "xe1", 0.0)), name, 1),
         _winding(hb, t, vg[2], get(row, "gnd2", nothing), 0.0, 0.0,
                  Float64(get(row, "re2", 0.0)), Float64(get(row, "xe2", 0.0)), name, 2)]
    end

    _add_transformer!(hb, e, name, [f, t], row["status"] > 0, Float64(row["rateA"]),
                      [r, 0.0], [x, 0.0], b, 0.0, tm, shift, vg, windings, row)
    return nothing
end

"the transformer of the xfmr row `row`, edge `e`, at every harmonic"
function _harmonic_transformer!(hb::_HarmonicBuild, e::Int, row::Dict{String,Any}, ::Val{:xfmr})
    f, t = Int(row["f_bus"]), Int(row["t_bus"])
    name = "transformer $e"
    vg   = String(get(row, "vg", "Yy0"))
    r1, r2, xsc = Float64(row["r1"]), Float64(row["r2"]), Float64(row["xsc"])

    windings = [_winding(hb, f, vg[1], get(row, "gnd1", nothing), r1, xsc,
                         Float64(get(row, "re1", 0.0)), Float64(get(row, "xe1", 0.0)), name, 1),
                _winding(hb, t, vg[2], get(row, "gnd2", nothing), r2, 0.0,
                         Float64(get(row, "re2", 0.0)), Float64(get(row, "xe2", 0.0)), name, 2)]

    _add_transformer!(hb, e, name, [f, t], Int(get(row, "status", 1)) > 0, Float64(row["rateA"]),
                      [r1, r2], [xsc, 0.0], 0.0, Float64(get(row, "gsh", 0.0)), 1.0, 0.0, vg,
                      windings, row)
    return nothing
end

"""
    _add_transformer!(hb, e, name, nodes, in_svc, rate, r, x, b, g_core, tm, shift, vg, windings, row)

Write the transformer `e` and, where it has a vector group, its zero-sequence
equivalent, and the current limits of its windings.
"""
function _add_transformer!(hb::_HarmonicBuild, e::Int, name::String, nodes::Vector{Int},
                           in_svc::Bool, rate::Float64, r::Vector{Float64}, x::Vector{Float64},
                           b::Float64, g_core::Float64, tm::Float64, shift::Float64,
                           vg::Union{Nothing,String}, windings, row::Dict{String,Any})
    # without a vector group the zero sequence is that of a line, from `r0`, `x0`, `b0`
    zs_series = vg === nothing
    seq_rx(h, s) = zs_series && s isa ZeroSequence ? _sequence_data(row, s) : (r[1], x[1], b)

    angle(h, s) = vg === nothing ? shift : rem2pi(shift + _vector_group_angle(vg, s), RoundNearest)
    status = _per_harmonic((h, s) -> in_svc && (zs_series || !(s isa ZeroSequence)), hb)

    hb.E[e] = Transformer(; id = e, name, terminals = nodes,
        r      = _per_harmonic((h, s) -> [seq_rx(h, s)[1] * sqrt(h); r[2] * sqrt(h)], hb),
        x      = _per_harmonic((h, s) -> [seq_rx(h, s)[2] * h; x[2] * h], hb),
        b_shnt = _per_harmonic((h, s) -> fill(seq_rx(h, s)[3] * h / 2, 2), hb),
        g_mgnt = g_core, b_mgnt = _per_harmonic((h, _) -> get(hb.b_mgnt, e, 0.0) / h, hb),
        t_magn = tm,
        t_angl = _per_harmonic((h, s) -> [angle(h, s); 0.0], hb),
        v_angl_min = _per_harmonic((h, _) -> h == 1 ? -pi / 3 : -Inf, hb),
        v_angl_max = _per_harmonic((h, _) -> h == 1 ?  pi / 3 :  Inf, hb),
        status,
        ext = Dict{Symbol,Any}(:source_id => (nodes..., e), :vector_group => vg))

    twin = (zs_series || !in_svc) ? Dict{Int,Any}() :
           _zero_sequence_equivalent!(hb, e, name, nodes, windings, g_core, tm, vg)
    _edge_current_limits!(hb, name, e, rate, nodes; twin)

    return nothing
end

"""
    _zero_sequence_equivalent!(hb, e, name, nodes, windings, g_core, tm, vg)

The zero-sequence equivalent of transformer `e`, in service at the triplen
harmonics only, and a `Dict` from winding to the current that carries it there.

An earthed star winding passes zero-sequence current through its leakage and
three times its neutral impedance, a delta winding earths the star point through
its leakage, and an unearthed star winding is open. Hence, with `S` the earthed
star windings and `Z★` the impedance from the star point to earth through the
delta windings and the core:

- two windings in `S`: a [`Transformer`](@ref) between their nodes with the
  core and the deltas at its star point, and a phase of `π` where the vector
  group reverses the polarity of star windings;
- one winding in `S` and a finite `Z★`: a [`Shunt`](@ref) at its node, of
  impedance `|t|² (z + Z★) + 3 Zn`;
- otherwise nothing: the transformer carries no zero-sequence current.
"""
function _zero_sequence_equivalent!(hb::_HarmonicBuild, e::Int, name::String, nodes::Vector{Int},
                                    windings::Vector{_Winding}, g_core::Float64, tm::Float64,
                                    vg::String)
    zs  = (h, s) -> s isa ZeroSequence
    tms = [tm, 1.0]
    S   = [k for (k, w) in enumerate(windings) if w.config === :earthed]
    D   = [k for (k, w) in enumerate(windings) if w.config === :delta]

    z(w::_Winding, h) = complex(w.r * sqrt(h), w.x * h)
    zn(w::_Winding, h) = 3 * complex(w.re, w.xe * h)

    # the impedance from the star point to earth, `Inf` where there is no path
    function z_star(h)
        y = complex(g_core, get(hb.b_mgnt, e, 0.0) / h)
        for k in D
            zk = z(windings[k], h)
            iszero(zk) && return complex(0.0)
            y += 1 / zk
        end
        return iszero(y) ? complex(Inf) : 1 / y
    end

    if length(S) == 2
        e0 = _next_edge(hb)
        # the neutral of winding k sits at its terminal side, behind the ratio it is Zn/|t|²
        zk(h, k) = z(windings[k], h) + zn(windings[k], h) / tms[k]^2
        ys(h)    = (zst = z_star(h); isinf(zst) ? complex(0.0) : (iszero(zst) ? complex(Inf) : 1 / zst))
        any(h -> isinf(ys(h)), (harmonic_order(hb.dim, n) for n in nw_ids(hb.dim))) &&
            throw(ArgumentError("$name earths its star point without impedance in the zero sequence, " *
                                "which shorts both earthed windings: give its delta winding a leakage impedance"))
        hb.E[e0] = Transformer(; id = e0, name = "$name, zero sequence", terminals = nodes,
            r      = _per_harmonic((h, _) -> [real(zk(h, 1)), real(zk(h, 2))], hb),
            x      = _per_harmonic((h, _) -> [imag(zk(h, 1)), imag(zk(h, 2))], hb),
            g_mgnt = _per_harmonic((h, _) -> real(ys(h)), hb),
            b_mgnt = _per_harmonic((h, _) -> imag(ys(h)), hb),
            t_magn = tm,
            t_angl = [_zero_sequence_star_angle(vg), 0.0],
            v_angl_min = -Inf, v_angl_max = Inf,
            status = _status_where(hb, true, zs),
            ext = Dict{Symbol,Any}(:zero_sequence_of => e))
        return Dict{Int,Any}(1 => TerminalCurrent(e0, 1), 2 => TerminalCurrent(e0, 2))
    end

    if length(S) == 1
        k = only(S)
        w = windings[k]
        zsh(h) = tms[k]^2 * (z(w, h) + z_star(h)) + zn(w, h)
        isinf(z_star(1)) && return Dict{Int,Any}()
        any(h -> iszero(zsh(h)), (harmonic_order(hb.dim, n) for n in nw_ids(hb.dim))) &&
            throw(ArgumentError("$name earths node $(nodes[k]) without impedance in the zero sequence"))
        u = _next_unit(hb)
        # the share of a magnetising current drawn at the star point that the
        # earthed winding takes from its node, the rest stays in the deltas
        share(h) = z_star(h) / (z_star(h) + z(w, h) + zn(w, h) / tms[k]^2) / tms[k]
        triplen  = [harmonic_order(hb.dim, n) for n in nw_ids(hb.dim) if harmonic_sequence(hb.dim, n) isa ZeroSequence]
        hb.U[u] = Shunt(; id = u, name = "$name, zero sequence", node = nodes[k],
                        g = _per_harmonic((h, _) -> real(1 / zsh(h)), hb),
                        b = _per_harmonic((h, _) -> imag(1 / zsh(h)), hb),
                        status = _status_where(hb, true, zs),
                        ext = Dict{Symbol,Any}(:zero_sequence_of => e,
                                               :excitation_share => Dict(h => share(h) for h in triplen)))
        return Dict{Int,Any}(k => UnitCurrent(u))
    end

    return Dict{Int,Any}()
end

################################################################################
# Generators                                                                   #
################################################################################

"""
    _harmonic_generators!(hb)

A generator is in service at the fundamental only. At the harmonics its
subtransient impedance `rsc √h + j xsc h` is a [`Shunt`](@ref) at its node, and
`rsc0`, `xsc0` take its place at the triplen harmonics, where `xsc0 = Inf`
takes the shunt out of service, e.g., for a generator behind a delta winding. The impedance comes from
`gen_sc` (`rsc`, `xsc`, optionally `rsc0`, `xsc0`), or from `gen_imp`, whose
admittance `gsc + j bsc` is taken as the impedance at the fundamental. A
generator on a clean bus, one marked `inf = 1` in `gen_imp`, or one without
impedance data has no shunt.

A clean bus holds its voltage at zero at the harmonics, so it takes whatever
harmonic current reaches it: an [`IdealSource`](@ref) in service at the
harmonics only is its sink there. A generator with a current rating `c_rating` in
`gen`, `gen_sc` or `gen_imp` is limited over the harmonics.
"""
function _harmonic_generators!(hb::_HarmonicBuild)
    for (u, g) in hb.fund.unit
        g isa Generator || continue
        k   = g.ext[:source_id]::Int
        sc  = _side_row(hb, "gen_sc", k)
        imp = _side_row(hb, "gen_imp", k)
        in_svc = g.status::Bool

        hb.U[u] = Generator(; id = g.id, name = g.name, node = g.node, p_set = g.p_set,
                            q_set = g.q_set, p_min = g.p_min, p_max = g.p_max, q_min = g.q_min,
                            q_max = g.q_max, v_magn_set = g.v_magn_set, c = g.c,
                            status = _status_where(hb, in_svc, _is_fund), ext = g.ext)

        terms = Union{TerminalCurrent,UnitCurrent}[UnitCurrent(u)]
        zsc = _subtransient(hb, g, sc, imp)
        if zsc !== nothing && in_svc
            u0 = _next_unit(hb)
            z1, z0 = zsc
            zh(h, s) = s isa ZeroSequence ? _scale_rx(z0(g), h) : _scale_rx(z1, h)
            # an infinite impedance, e.g., `xsc0 = Inf`, earths nothing: no shunt at that order
            earths(h, s) = _is_harm(h, s) && isfinite(abs(zh(h, s)))
            hb.U[u0] = Shunt(; id = u0, name = "$(g.name), subtransient", node = g.node,
                             g = _per_harmonic((h, s) -> earths(h, s) ? real(1 / zh(h, s)) : 0.0, hb),
                             b = _per_harmonic((h, s) -> earths(h, s) ? imag(1 / zh(h, s)) : 0.0, hb),
                             status = _status_where(hb, true, earths),
                             ext = Dict{Symbol,Any}(:subtransient_of => u))
            push!(terms, UnitCurrent(u0))
        end

        c_rating = _first_present(Float64, Inf, "c_rating", sc, imp, _side_row(hb, "gen", k))
        isfinite(c_rating) && push!(hb.limits, CurrentRMSLimit(g.name, terms, c_rating))
    end

    for i in sort!(collect(hb.clean))
        u = _next_unit(hb)
        hb.U[u] = IdealSource(; id = u, name = "ideal source at bus $i", node = i,
                              status = _status_where(hb, hb.fund.node[i].status::Bool, _is_harm),
                              ext = Dict{Symbol,Any}(:clean_of => i))
    end

    return nothing
end

"the impedance `rsc √h + j xsc h` of a fundamental impedance at order `h`"
_scale_rx(z::Complex, h) = complex(real(z) * sqrt(h), imag(z) * h)

"""
    _subtransient(hb, g, sc, imp)

The subtransient impedance of generator `g` at the fundamental, as a pair of the
positive-sequence impedance and a function giving the zero-sequence one, or
`nothing` where the generator has no shunt at the harmonics.
"""
function _subtransient(hb::_HarmonicBuild, g::Generator, sc::Dict{String,Any}, imp::Dict{String,Any})
    g.node in hb.clean && return nothing
    Int(get(imp, "inf", 0)) == 0 || return nothing

    z1 = if haskey(sc, "rsc") || haskey(sc, "xsc")
        complex(Float64(get(sc, "rsc", 0.0)), Float64(get(sc, "xsc", 0.0)))
    elseif haskey(imp, "gsc") || haskey(imp, "bsc")
        y = complex(Float64(get(imp, "gsc", 0.0)), Float64(get(imp, "bsc", 0.0)))
        iszero(y) ? complex(0.0) : 1 / y
    else
        complex(0.0)
    end
    iszero(z1) && return nothing

    has_zs = haskey(sc, "rsc0") || haskey(sc, "xsc0")
    z0(g) = has_zs ? complex(Float64(get(sc, "rsc0", 0.0)), Float64(get(sc, "xsc0", 0.0))) :
            throw(ArgumentError("$(g.name) has no zero-sequence impedance for the triplen harmonics: " *
                                "give `rsc0` and `xsc0` in `gen_sc`, e.g., the leakage of its step-up " *
                                "transformer, or `xsc0 = Inf` for a generator that does not earth"))
    return (z1, z0)
end

"the value of column `col` in the first of `rows` that has it, as a `T`, or `default`"
function _first_present(::Type{T}, default, col::String, rows::Dict{String,Any}...) where T
    for r in rows
        haskey(r, col) && return T(r[col])
    end
    return default
end

################################################################################
# Loads and harmonic sources                                                   #
################################################################################

"""
    _harmonic_loads!(hb)

A load is in service at the fundamental only. At the harmonics a
[`HarmonicSource`](@ref) at its node takes its place, with the spectrum of the
columns `nh_<h>` of `bus_harmonics` (zero where a column is missing), the
reference angle `ref_angle` [deg] of the bus with its sign set by the sequence,
and the current rating `c_rating` where the bus gives one. A bus with
`source = 0` in `bus_harmonics` has no harmonic source: its load draws no
harmonic current.
"""
function _harmonic_loads!(hb::_HarmonicBuild)
    for (u, ld) in sort!(collect(hb.fund.unit); by = first)
        ld isa FixedLoad || continue
        i   = ld.node
        row = _side_row(hb, "bus_harmonics", _bus_row_index(hb, i))
        in_svc = ld.status::Bool

        hb.U[u] = FixedLoad(; id = ld.id, name = ld.name, node = i, p_set = ld.p_set,
                            q_set = ld.q_set, status = _status_where(hb, in_svc, _is_fund),
                            ext = ld.ext)
        Int(get(row, "source", 1)) == 1 || continue

        ref = deg2rad(Float64(get(row, "ref_angle", 0.0)))
        us  = _next_unit(hb)
        i_max = Float64(get(row, "c_rating", Inf))
        hb.U[us] = HarmonicSource(; id = us, name = "harmonic source at bus $i", node = i, host = u,
            i_magn_prop = _per_harmonic((h, _) -> h == 1 ? 0.0 : Float64(get(row, "nh_$h", 0.0)), hb),
            i_angl_set  = _per_harmonic((h, s) -> s isa PositiveSequence ? ref :
                                                s isa NegativeSequence ? -ref : 0.0, hb),
            status = _status_where(hb, in_svc, _is_harm),
            ext = Dict{Symbol,Any}(:source_id => i))

        isfinite(i_max) &&
            push!(hb.limits, CurrentRMSLimit("unit at bus $i", [UnitCurrent(u), UnitCurrent(us)], i_max))
    end

    return nothing
end

################################################################################
# Shunts and filters                                                           #
################################################################################

"""
    _harmonic_shunts!(hb)

A bus shunt keeps its conductance at every harmonic. Its susceptance is that of
a capacitor, `b h`, where it is positive and that of a reactor, `b / h`, where it
is negative. It is an unearthed star at the triplen harmonics, i.e., out of
service there, unless the column `shunt_earthed` of its bus in `bus_harmonics`
is 1.
"""
function _harmonic_shunts!(hb::_HarmonicBuild)
    for (u, sh) in hb.fund.unit
        sh isa Shunt || continue
        row = _side_row(hb, "bus_harmonics", _bus_row_index(hb, sh.node))
        earthed = Int(get(row, "shunt_earthed", 0)) == 1
        g, b = sh.g::Float64, sh.b::Float64
        hb.U[u] = Shunt(; id = sh.id, name = sh.name, node = sh.node, g,
                        b = _per_harmonic((h, _) -> b >= 0 ? b * h : b / h, hb),
                        status = _per_harmonic((h, s) -> sh.status::Bool && (earthed || !(s isa ZeroSequence)), hb),
                        ext = sh.ext)
    end

    return nothing
end

"""
    _harmonic_filters!(hb)

A row of `shunt_filter` (`bus`, `r`, `xl`, `xc` [pu at the fundamental],
optionally `status` and `earthed`) is a [`Shunt`](@ref) of admittance
`1 / (r + j(h xl - xc / h))`, out of service at the triplen harmonics unless it is
earthed. A shunt reactor has `xc = 0` and a shunt capacitor `xl = 0`. A row of `filter` of kind `'a'` is an [`ActiveFilter`](@ref), limited
by its current rating `c_rating` where the row gives one.
"""
function _harmonic_filters!(hb::_HarmonicBuild)
    for (k, row) in enumerate(get(hb.case, "shunt_filter", Dict{String,Any}[]))
        i = Int(row["bus"])
        r, xl, xc = Float64(row["r"]), Float64(row["xl"]), Float64(row["xc"])
        xl >= 0 && xc >= 0 && xl + xc > 0 ||
            throw(ArgumentError("shunt filter $k has xl = $xl and xc = $xc, which must not be negative " *
                                "nor both zero"))
        earthed = Int(get(row, "earthed", 0)) == 1
        y(h) = 1 / complex(r, h * xl - xc / h)
        u = _next_unit(hb)
        hb.U[u] = Shunt(; id = u, name = "shunt filter $k", node = i,
                        g = _per_harmonic((h, _) -> real(y(h)), hb),
                        b = _per_harmonic((h, _) -> imag(y(h)), hb),
                        status = _per_harmonic((h, s) -> Int(get(row, "status", 1)) > 0 &&
                                                         (earthed || !(s isa ZeroSequence)), hb),
                        ext = Dict{Symbol,Any}(:source_id => ("shunt_filter", k)))
    end

    for (k, row) in enumerate(get(hb.case, "filter", Dict{String,Any}[]))
        kind = String(row["a/p"])
        kind == "a" ||
            throw(ArgumentError("filter $k is of kind `$kind`: a passive filter is a row of `shunt_filter`"))
        u = _next_unit(hb)
        hb.U[u] = ActiveFilter(; id = u, name = "active filter $k", node = Int(row["bus"]),
                               status = Int(get(row, "status", 1)) > 0,
                               ext = Dict{Symbol,Any}(:source_id => ("filter", k)))

        i_max = Float64(get(row, "c_rating", Inf))
        isfinite(i_max) &&
            push!(hb.limits, CurrentRMSLimit("active filter $k", [UnitCurrent(u)], i_max))
    end

    return nothing
end
