################################################################################
# HarmonicPowerModels.jl — the IEEE 30-bus scenarios of the SHHC examples      #
#                                                                              #
# Each scenario edits the case data/30bus_network_shhc_pv.m, read by           #
# read_case, and solves its fundamental operating point:                       #
#   base     — the single-slack case as given, no capacitor banks              #
#   banks    — the original IEEE30 bus shunts restored: 19 MVAr at bus 10 and  #
#              4.3 MVAr at bus 24                                              #
#   cable33  — all 33 kV lines converted to underground cable                  #
#   cable132 — all 132 kV lines converted to underground cable                 #
#   cableall — all lines converted to underground cable                        #
#   cable132c, cableallc — as above, with the cable charging compensated by   #
#              shunt reactors at both cable ends (K_COMP of the susceptance)   #
#   inductive — every line without its charging: a purely inductive network   #
#   inductive_bank, inductive_cable33, inductive_cable132c — the inductive     #
#              network with a capacitor bank at bus 29 (19 MVAr) or cables    #
#                                                                              #
# Cable conversion. The route length of each line is recovered from its       #
# reactance assuming an overhead line, and the line is replaced by an XLPE     #
# cable of the same length. Typical per-km values (assumptions, not data):     #
#   132 kV  overhead x' = 0.40 Ω/km;  cable r' = 0.03 Ω/km, x' = 0.13 Ω/km,    #
#           c' = 0.20 µF/km                                                    #
#    33 kV  overhead x' = 0.35 Ω/km;  cable r' = 0.10 Ω/km, x' = 0.11 Ω/km,    #
#           c' = 0.30 µF/km                                                    #
# The transformer branches are left unchanged. A capacitor bank is a bus      #
# shunt (Bs, susceptance times h at the harmonics), a reactor is a row of      #
# shunt_filter with xl only (admittance 1 / (j h xl)).                         #
#                                                                              #
# Operating point. Every scenario is dispatched by an optimal power flow at    #
# the fundamental (generation cost): bus 1 at 1.0 pu, the reactive limits of   #
# the slack lifted to ±10 pu, the lower voltage limit 0.90 pu and the upper    #
# 1.05 pu (optimal power flow only), so that the operating point keeps root    #
# mean square voltage headroom for the harmonics. The inductive scenarios      #
# keep the lower limit 0.94 pu and lift the reactive limits of every           #
# generator, since the line charging no longer supports the voltage. Every    #
# branch current is held to rateA at 1 pu in the optimal power flow (v0.3.0   #
# held the apparent power to rateA), below the hosting capacity's rateA/Vmin. #
#                                                                              #
# Changes to the input data: the scenario edits above. The case has no        #
# zero-sequence data, which h = 5, 7, 11, 13 (25) do not need.                 #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the scenarios on a case read by read_case, the operating point a    #
#          FundamentalPoint, its branch currents held to rateA at 1 pu         #
################################################################################

using HarmonicPowerModels
using Ipopt

include(joinpath(@__DIR__, "common.jl"))

const HPM  = HarmonicPowerModels
const JuMP = HPM.JuMP

const F_NOM  = 50.0
const OHL_X  = Dict(132.0 => 0.40, 33.0 => 0.35)                     # Ω/km
const K_COMP = 0.8                                                   # reactor compensation
const CABLE  = Dict(132.0 => (r = 0.03, x = 0.13, c = 0.20e-6),      # Ω/km, Ω/km, F/km
                     33.0 => (r = 0.10, x = 0.11, c = 0.30e-6))

"the row of bus `i` of `case`"
bus_row(case, i) = case["bus"][findfirst(b -> Int(b["bus_i"]) == i, case["bus"])]

"whether a row of `branch` is a line, i.e., not a transformer"
is_line(br) = br["ratio"] == 0 && br["angle"] == 0

"add a capacitor bank of `bs` [pu] at bus `i`"
add_bank!(case, i::Int, bs::Real) = (bus_row(case, i)["Bs"] += bs * case["baseMVA"]; case)

"add a shunt reactor of susceptance `b` [pu, negative] at bus `i`"
function add_reactor!(case, i::Int, b::Real)
    push!(get!(case, "shunt_filter", Dict{String,Any}[]),
          Dict{String,Any}("bus" => i, "r" => 0.0, "xl" => -1 / b, "xc" => 0.0))
    return case
end

"restore the original IEEE30 bus shunts (capacitor banks) at buses 10 and 24"
add_original_banks!(case) = add_bank!(add_bank!(case, 10, 0.19), 24, 0.043)

"""
convert every line at the voltage levels `kvs` to underground cable, with
`comp > 0` a shunt reactor of `comp` times the cable's half susceptance at
both ends
"""
function to_cable!(case, kvs; comp = 0.0)
    sbase, ω = case["baseMVA"], 2π * F_NOM
    for br in case["branch"]
        is_line(br) || continue
        kv = bus_row(case, Int(br["fbus"]))["baseKV"]
        kv in kvs || continue
        zb  = kv^2 / sbase                         # Ω
        len = br["x"] * zb / OHL_X[kv]             # km, from the overhead reactance
        cab = CABLE[kv]
        br["r"], br["x"] = cab.r * len / zb, cab.x * len / zb
        br["b"] = ω * cab.c * len * zb             # pu, total charging
        br["cable_km"] = len
        comp > 0 && foreach(i -> add_reactor!(case, Int(i), -comp * br["b"] / 2), (br["fbus"], br["tbus"]))
    end
    return case
end

"remove the charging of every line: a purely inductive network"
inductive!(case) = (foreach(br -> is_line(br) && (br["b"] = 0.0), case["branch"]); case)

# the capacitor bank of the inductive scenarios
const PAPER_BANK_BUS  = 29
const PAPER_BANK_SIZE = 0.19                                         # pu (19 MVAr)

const SCENARIOS = Dict{String,Function}(
    "base"                => c -> c,
    "banks"               => add_original_banks!,
    "cable33"             => c -> to_cable!(c, (33.0,)),
    "cable132"            => c -> to_cable!(c, (132.0,)),
    "cableall"            => c -> to_cable!(c, (33.0, 132.0)),
    "cable132c"           => c -> to_cable!(c, (132.0,); comp = K_COMP),
    "cableallc"           => c -> to_cable!(c, (33.0, 132.0); comp = K_COMP),
    "inductive"           => inductive!,
    "inductive_bank"      => c -> add_bank!(inductive!(c), PAPER_BANK_BUS, PAPER_BANK_SIZE),
    "inductive_cable33"   => c -> to_cable!(inductive!(c), (33.0,)),
    "inductive_cable132c" => c -> to_cable!(inductive!(c), (132.0,); comp = K_COMP))

"""
    operating_point(case, optimizer; vmin = 0.90, lift_q = :slack)

The fundamental operating point of `case`: an optimal power flow at the
fundamental with the reference bus at 1.0 pu, the other buses in
[`vmin`, min(Vmax, 1.05)] pu and the reactive limits of the slack (`:slack`)
or of every generator (`:all`) lifted to ±10 pu.

Every branch current is held to its rating at 1 pu, `rateA`, as v0.3.0's
optimal power flow held the apparent power to `rateA` near 1 pu. The current
limit of the hosting capacity is `rateA / Vmin`, so the fundamental leaves the
harmonics some room. Without this the optimal power flow loads branch 1 to
`rateA / vmin` at the lowered `vmin`, past the hosting capacity's limit, and
every hosting capacity of the base scenario is infeasible.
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

"the case of scenario `name` and its fundamental operating point, `(; case, fp)`"
function ieee30_scenario(name::String, optimizer)
    haskey(SCENARIOS, name) || error("unknown scenario \"$name\"; use one of $(sort(collect(keys(SCENARIOS))))")
    case = SCENARIOS[name](read_case(joinpath(@__DIR__, "..", "networks", "30bus_network_shhc_pv.m")))
    fp   = startswith(name, "inductive") ? operating_point(case, optimizer; vmin = 0.94, lift_q = :all) :
                                           operating_point(case, optimizer)
    return (; case, fp)
end

"the inductive case with one capacitor bank of `bs` [pu] at bus `i`, `(; case, fp)`"
function ieee30_inductive_bank(i::Int, bs::Real, optimizer)
    case = add_bank!(inductive!(read_case(joinpath(@__DIR__, "..", "networks", "30bus_network_shhc_pv.m"))), i, bs)
    return (; case, fp = operating_point(case, optimizer; vmin = 0.94, lift_q = :all))
end

"the case with line charging and one capacitor bank of `bs` [pu] at bus `i`, `(; case, fp)`"
function ieee30_bank(i::Int, bs::Real, optimizer)
    case = add_bank!(read_case(joinpath(@__DIR__, "..", "networks", "30bus_network_shhc_pv.m")), i, bs)
    return (; case, fp = operating_point(case, optimizer))
end

"""
    ieee30_study(sc, N; harmonics)

The scenario `sc` (see `ieee30_scenario`) with the first `N` loaded buses as
harmonic units, `source_study` with the scenario's operating point `fp`.
"""
ieee30_study(sc, N::Int; harmonics) = (; source_study(sc.case, N; harmonics)..., fp = sc.fp)

"""
    ybus(case, h::Real) -> (Y, idx)

The positive-sequence bus admittance matrix of `case` at a, possibly
non-integer, order `h`, for a fine frequency scan: lines `r √h + j x h` with
their charging times `h`, transformers at their ratio, bus shunts as in
`harmonic_data` (capacitive times `h`, inductive over `h`), shunt filters
`1 / (r + j(h xl − xc / h))` and the generators' subtransient impedance
`rsc √h + j xsc h`. `idx[i]` is the row of bus `i`. At the integer orders it is
the network of `harmonic_data`, which `transfer_impedances` checks.
"""
function ybus(case, h::Real)
    idx = Dict(Int(b["bus_i"]) => k for (k, b) in enumerate(case["bus"]))
    Y   = zeros(ComplexF64, length(idx), length(idx))
    for br in case["branch"]
        br["status"] > 0 || continue
        f, t = idx[Int(br["fbus"])], idx[Int(br["tbus"])]
        tm = br["ratio"] == 0 ? 1.0 : br["ratio"]
        tc = tm * cis(deg2rad(br["angle"]))
        ys = 1 / complex(br["r"] * sqrt(h), br["x"] * h)
        yc = im * br["b"] * h / 2
        Y[f, f] += (ys + yc) / abs2(tc); Y[t, t] += ys + yc
        Y[f, t] -= ys / conj(tc);        Y[t, f] -= ys / tc
    end
    for b in case["bus"]
        gs, bs = b["Gs"] / case["baseMVA"], b["Bs"] / case["baseMVA"]
        Y[idx[Int(b["bus_i"])], idx[Int(b["bus_i"])]] += gs + im * (bs >= 0 ? bs * h : bs / h)
    end
    for f in get(case, "shunt_filter", Dict{String,Any}[])
        Y[idx[Int(f["bus"])], idx[Int(f["bus"])]] += 1 / complex(f["r"], h * f["xl"] - f["xc"] / h)
    end
    for (g, sc) in zip(case["gen"], get(case, "gen_sc", Dict{String,Any}[]))
        g["status"] > 0 && (sc["rsc"] != 0 || sc["xsc"] != 0) || continue
        Y[idx[Int(g["bus"])], idx[Int(g["bus"])]] += 1 / complex(sc["rsc"] * sqrt(h), sc["xsc"] * h)
    end
    return Y, idx
end
