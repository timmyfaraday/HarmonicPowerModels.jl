################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Helpers shared by the example scripts.                                       #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the zero-sequence stand-ins every example documents (D3)            #
#          the source column of a study, source_study, by count or by bus      #
#          the converter angle tables, the operating point by optimal power    #
#          flow and the reduced hosting capacity of the shhc and rhhc papers   #
#          the dispatch, windings and nominal lines of the rhhc studies        #
#          the log of the rhhc studies without the LineCableModels warning on  #
#          merged metals                                                       #
################################################################################

using HarmonicPowerModels
using Printf, TOML

const Distributions = HarmonicPowerModels.Distributions
const Random        = HarmonicPowerModels.Random

"""
    zero_sequence_standins!(case)

Write the positive-sequence data into the zero-sequence columns of a case that
has none, as v0.3 did with `zero_sequence_fallback = true`: the branch columns
`r0`, `x0` and `b0` take `r`, `x` and `b`, the generator columns `rsc0` and
`xsc0` take `rsc` and `xsc`, and every bus shunt is earthed. Missing
zero-sequence data are an error in v0.4 (D3), so every script that calls this
says so in its header as a change to its input data.
"""
function zero_sequence_standins!(case::Dict{String,Any})
    for r in get(case, "branch", Dict{String,Any}[])
        r["r0"], r["x0"], r["b0"] = r["r"], r["x"], r["b"]
    end
    for r in get(case, "gen_sc", Dict{String,Any}[])
        r["rsc0"], r["xsc0"] = r["rsc"], r["xsc"]
    end
    haskey(case, "bus_harmonics") || (case["bus_harmonics"] = [Dict{String,Any}() for _ in case["bus"]])
    for r in case["bus_harmonics"]
        r["shunt_earthed"] = 1
    end
    return case
end

"the complex value of a solution entry with the fields `<key>_real` and `<key>_imag`"
phasor(entry::Dict{String,Any}, key::String) = complex(entry["$(key)_real"], entry["$(key)_imag"])

"the harmonic order of every network index of `data`"
orders(data) = Dict(n => harmonic_order(data, n) for n in nw_ids(data))

"the harmonic source of every node that has one, `node => unit id`"
sources_by_node(data) = Dict(u.node => u.id for u in values(units(network(data))) if u isa HarmonicSource)

"the buses of `case` with a load, in case order"
loaded_buses(case) = [Int(b["bus_i"]) for b in case["bus"] if b["Pd"] != 0 || b["Qd"] != 0]

"""
    source_study(case, N; harmonics, kwargs...) -> (; case, data, units, bus)
    source_study(case, buses; harmonics, kwargs...)

`case` over `harmonics` with a harmonic source at the first `N` loaded buses
only, or at the loaded `buses`, through the `source` column of `bus_harmonics`
(0 at the other loaded buses): `units` the harmonic sources in the order given
and `bus[u]` the bus of source `u`. `kwargs` go to `harmonic_data`, e.g., the
`line_models` of the branches.
"""
source_study(case, N::Int; kwargs...) = source_study(case, loaded_buses(case)[1:N]; kwargs...)

function source_study(case, buses::AbstractVector{<:Integer}; harmonics, kwargs...)
    case   = deepcopy(case)
    loaded = loaded_buses(case)
    issubset(buses, loaded) || throw(ArgumentError("a harmonic source needs a loaded bus, got $(setdiff(buses, loaded))"))
    haskey(case, "bus_harmonics") || (case["bus_harmonics"] = [Dict{String,Any}() for _ in case["bus"]])
    for i in loaded
        case["bus_harmonics"][findfirst(b -> Int(b["bus_i"]) == i, case["bus"])]["source"] = i in buses ? 1 : 0
    end
    data = harmonic_data(case; harmonics, kwargs...)
    at   = sources_by_node(data)
    return (; case, data, units = [at[i] for i in buses], bus = Dict(u => i for (i, u) in at))
end

"""
    operating_point(case, optimizer; vmin = 0.90, lift_q = :slack) -> FundamentalPoint

The fundamental operating point of `case`: an optimal power flow at the
fundamental with the reference bus at 1.0 pu, the other buses in
[`vmin`, min(Vmax, 1.05)] pu and the reactive limits of the slack (`:slack`)
or of every generator (`:all`) lifted to ±10 pu.

Every branch current is held to its rating at 1 pu, `rateA`. The current limit
of the hosting capacity is `rateA / Vmin`, so the fundamental leaves the
harmonics some room. Without this the optimal power flow would load a branch
to `rateA / vmin` at a lowered `vmin`, past the hosting capacity's limit.
"""
function operating_point(case, optimizer; vmin = 0.90, lift_q = :slack)
    opf = deepcopy(case)
    ref = Set(Int(b["bus_i"]) for b in opf["bus"] if b["type"] == 3)
    for b in opf["bus"]
        b["type"] == 3 ? (b["Vmin"] = b["Vmax"] = 1.0) : (b["Vmin"] = vmin; b["Vmax"] = min(b["Vmax"], 1.05))
    end
    for g in opf["gen"]
        (lift_q == :all || Int(g["bus"]) in ref) && (g["Qmin"] = -1000.0; g["Qmax"] = 1000.0)
    end
    vlo = Dict(Int(b["bus_i"]) => b["Vmin"] for b in opf["bus"])
    for br in opf["branch"]                     # harmonic_data limits the current to rateA / Vmin
        br["rateA"] *= min(vlo[Int(br["fbus"])], vlo[Int(br["tbus"])])
    end
    return fundamental_point(harmonic_data(opf; harmonics = [1]), optimizer;
                             problem = HarmonicOptimalPowerFlowProblem)
end

"""
    converter_angles(file; harmonics) -> Dict{String,NamedTuple}

The converter types of a TOML file of harmonic current angles, see
`shhc/data/converter_angles.toml`: per type the Beta `shape` `(α, β)` and the
support `support[h] = (vmin, vmax)` [rad] at each order of `harmonics`.
"""
function converter_angles(file; harmonics)
    raw = TOML.parsefile(file)
    return Dict(name => (shape   = Tuple(Float64.(t["shape"])),
                         support = Dict(h => Tuple(deg2rad.(Float64.(t["support"][string(h)])))
                                        for h in harmonics))
                for (name, t) in raw)
end

"""
    population_angles(kinds; point = false) -> AngleUncertainty

The [`AngleUncertainty`](@ref) of a converter population, `kinds[u]` the
converter type of unit `u`, an entry of `converter_angles`. The type of the
unit with the smallest id sets the default support and shape. `point = true`
puts every angle at its expected value, i.e., no uncertainty.
"""
function population_angles(kinds::AbstractDict; point = false)
    first_kind = kinds[minimum(keys(kinds))]
    hs = sort(collect(keys(first_kind.support)))
    mean_angle(k, h) = (s = k.support[h]; s[1] + (s[2] - s[1]) * k.shape[1] / sum(k.shape))
    unit_support = Dict((u, h) => point ? (mean_angle(k, h), mean_angle(k, h)) : k.support[h]
                        for (u, k) in kinds for h in hs)
    return AngleUncertainty(; support = first_kind.support, unit_support, shape = first_kind.shape,
                              unit_shape = Dict(u => k.shape for (u, k) in kinds))
end

"the summation law of IEC 61000-3-6: (Σ m_j^α)^(1/α)"
summation_law(m, α) = sum(m .^ α)^(1 / α)

"""
    reduced_hosting(st, kinds; prob = 0.95, samples = 20_000, eval_I = nothing,
                    angle_reference = LocalAngle())

The hosting current per harmonic of the study `st` (a `source_study` with its
operating point `fp`) when the individual harmonic voltage limits bind, shhc
paper eq. (reduced_hosting): the tightest bus of `U_ih |V_i1| / A_ih`, with the
unit contributions `c_iuh = Z_h,i,node(u) e^(jφ_uh)` aggregated by

- `:arith`, arithmetic summation `Σ_u |c_iuh|`, i.e., no recombination,
- `:det`, the mean angle `|Σ_u c_iuh|` at `E[φ]`,
- `:q95`, the `prob` quantile of `|Σ_u c_iuh|` over `samples` Monte Carlo
  draws of the angles of the converter types `kinds[u]` (seed 1).

`:det_alpha` and `:q95_alpha` are the equivalent summation exponents, i.e., the
`α` of `summation_law` that gives the same hosting current (1 below arithmetic
summation, `Inf` above `α = 8`). With `eval_I[h]` a hosting current, `:viol` is
the Monte Carlo violation probability of the worst binding limit at it.
"""
function reduced_hosting(st, kinds::AbstractDict; prob = 0.95, samples = 20_000, eval_I = nothing,
                         angle_reference = LocalAngle())
    hd    = harmonics_only(st.data)
    cs    = Dict(dim_prop(dimension(hd), :harmonic, c, :h) => c for c in 1:dim_length(dimension(hd), :harmonic))
    srcs  = harmonic_sources(hd)
    hs    = sort(collect(keys(first(values(kinds)).support)))
    # the supports in the frame of the network, from the expansion's set-up
    setup = pce_setup(hd, population_angles(kinds), st.fp, angle_reference, CantelliBound(0.05))
    ihd   = [r for r in limit_responses(hd, st.fp) if r.name == :cstr_node_ihd]
    Random.seed!(1)
    betas = [Distributions.Beta(kinds[u].shape...) for u in srcs]
    Eu    = Distributions.mean.(betas)
    res   = Dict{Int,Dict{Symbol,Float64}}()
    for h in hs
        c  = cs[h]
        lo = [setup.support[(u, c)][1] for u in srcs]
        wd = [setup.support[(u, c)][2] for u in srcs] .- lo
        φE = lo .+ wd .* Eu
        W  = [lo .+ wd .* rand.(betas) for _ in 1:samples]
        buses = [(L = sqrt(r.rhs), z = r.response[c]) for r in ihd if r.key[2] == h && r.rhs > 0]
        host(A) = minimum(b.L / A(b.z) for b in buses)
        r = Dict(:arith => host(z -> sum(abs.(z))),
                 :det   => host(z -> abs(sum(z .* cis.(φE)))),
                 :q95   => host(z -> Distributions.quantile([abs(sum(z .* cis.(w))) for w in W], prob)))
        if eval_I !== nothing
            r[:viol] = maximum(count(w -> eval_I[h] * abs(sum(b.z .* cis.(w))) > b.L, W) / samples for b in buses)
        end
        for key in (:det, :q95)                 # the equivalent summation exponent, by bisection
            target = r[key]
            r[Symbol(key, :_alpha)] = if target <= r[:arith]
                1.0
            elseif host(z -> summation_law(abs.(z), 8.0)) < target
                Inf
            else
                a, b = 1.0, 8.0
                for _ in 1:50
                    m = (a + b) / 2
                    host(z -> summation_law(abs.(z), m)) < target ? (a = m) : (b = m)
                end
                (a + b) / 2
            end
        end
        res[h] = r
    end
    return res
end

"""
    dispatch!(case, fp, source)

Write the generator setpoints of `fp`, the operating point of the case `source`
at the fundamental, into the `gen` rows of `case`, an edit of `source` with the
same generators: `Pg`, `Qg` [MW, MVAr] and `Vg` [pu], and the voltage of their
buses, `Vm` [pu] and `Va` [deg], at which the power flow holds a PV or reference
node. A power flow of the edited network then keeps the dispatch of `source`.
"""
function dispatch!(case, fp, source)
    data = harmonic_data(source; harmonics = [1])
    for (u, g) in units(network(data))
        g isa Generator && haskey(fp.i_unit, u) || continue
        row = case["gen"][g.ext[:source_id]]
        v   = fp.v[g.node]
        S   = v * conj(fp.i_unit[u]) * case["baseMVA"]
        row["Pg"], row["Qg"], row["Vg"] = real(S), imag(S), abs(v)
        bus = case["bus"][findfirst(b -> Int(b["bus_i"]) == Int(row["bus"]), case["bus"])]
        bus["Vm"], bus["Va"] = abs(v), rad2deg(angle(v))
    end
    return case
end

"""
    windings!(case, table)

Write the vector group and the earthing of the transformer branches of `table`,
`branch => (vg, gnd1, gnd2, re1, re2)`, into the branch rows of `case`: the
vector group, e.g., `"Yd11"`, whether the star of each side is earthed (1) or
not (0), and the earthing resistance of each side [Ω], in per unit on the base
of its bus.
"""
function windings!(case, table)
    zbase(i) = case["bus"][findfirst(b -> Int(b["bus_i"]) == Int(i), case["bus"])]["baseKV"]^2 / case["baseMVA"]
    for (b, (vg, gnd1, gnd2, re1, re2)) in table
        row = case["branch"][b]
        row["vg"], row["gnd1"], row["gnd2"] = vg, gnd1, gnd2
        row["re1"], row["xe1"] = re1 / zbase(row["fbus"]), 0.0
        row["re2"], row["xe2"] = re2 / zbase(row["tbus"]), 0.0
    end
    return case
end

"""
    nominal_fundamental!(case, lines)

Write the positive-sequence π-section of the [`UncertainLines`](@ref) `lines`
at the nominal point and the fundamental into the branch rows of `case`, its
series conductance aside, as a branch row has none.
"""
function nominal_fundamental!(case, lines)
    for (b, model) in lines.lines(nominal_point(lines.box))
        row = case["branch"][b]
        row["r"], row["x"], _, row["b"] = line_parameters(model, row, 1, PositiveSequence())
    end
    return case
end

"""
    QuietMetals(logger)

`logger` without the warning LineCableModels repeats at every line computation
of a conductor of two metals, e.g., the steel core of an overhead line, that it
merges metals of different relative permeability. Every other message passes.
"""
struct QuietMetals{L<:Base.CoreLogging.AbstractLogger} <: Base.CoreLogging.AbstractLogger
    logger::L
end

Base.CoreLogging.min_enabled_level(q::QuietMetals) = Base.CoreLogging.min_enabled_level(q.logger)
Base.CoreLogging.shouldlog(q::QuietMetals, args...) = Base.CoreLogging.shouldlog(q.logger, args...)
Base.CoreLogging.catch_exceptions(q::QuietMetals) = Base.CoreLogging.catch_exceptions(q.logger)
function Base.CoreLogging.handle_message(q::QuietMetals, level, message, args...; kwargs...)
    occursin("merges metals of different relative permeability", string(message)) && return nothing
    return Base.CoreLogging.handle_message(q.logger, level, message, args...; kwargs...)
end

"""
    rhhc_session!()

Set this Julia session up for the rhhc studies: one linear algebra thread, as
the matrices are small and its threads only compete with the parallel searches
of the method, and the log of [`QuietMetals`](@ref).
"""
function rhhc_session!()
    HarmonicPowerModels.LinearAlgebra.BLAS.set_num_threads(1)
    Base.CoreLogging.global_logger(QuietMetals(Base.CoreLogging.global_logger()))
    return nothing
end

"the [`UncertainLines`](@ref) `lines` held at their nominal point: a box of zero width"
function nominal_lines(lines)
    box = lines.box
    return UncertainLines(ParameterBox(box.names, box.nominal, box.nominal, box.nominal, box.scale), lines.lines)
end

"""
    nominal_capacity(data, fp, angles, lines, optimizer; moments, bound, kwargs...)

The stochastic hosting capacity of `data` at the nominal point of the
[`UncertainLines`](@ref) `lines`, by the robust method on a box of zero width:
[`solve_rhhc`](@ref) without background points, vertices or corners. `fp` is
the operating point and `angles` the [`AngleUncertainty`](@ref) of the units.
"""
nominal_capacity(data, fp, angles, lines, optimizer; moments, bound, kwargs...) =
    solve_rhhc(RobustSetup(data, fp, angles, nominal_lines(lines); moments, bound), optimizer;
               nbackground = 0, vertices = false, corners = false, kwargs...)
