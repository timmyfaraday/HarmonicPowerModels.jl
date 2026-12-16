################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Deterministic harmonic hosting capacity of the large-scale transmission      #
# system of: Exact Lower Bound for Equitable Harmonic Hosting Capacity (dhhc   #
# paper), § III-B, the RTE 1888-bus system, every load a harmonic unit, for    #
#   (i)  the individual harmonic voltage limits only (default), and            #
#   (ii) all limits: individual and total harmonic distortion, root mean       #
#        square voltage and current (HPM_RTE_INSTANCE=ii, takes hours).        #
#                                                                              #
# Paper results: this script runs the model of v0.4.0, in which the            #
# fundamental is solved first and enters the hosting capacity as data. The     #
# paper's own set-up (its generator model, global angles, unscaled bus         #
# shunts, no bus coupler merge) and an analysis of every difference with the   #
# published table are in examples/dhhc at tag v0.3.0.                          #
#                                                                              #
# Settings, as environment variables:                                          #
# - HPM_RTE_INSTANCE: "i" (default) or "ii".                                   #
# - HPM_RTE_HMAX: the highest harmonic, 50 by default, e.g., 7 for a quick     #
#   check of the set-up.                                                       #
# - HPM_RTE_VECTOR_GROUP: "paper", "secondary" or both (default), see g).      #
# - HPM_RTE_PRINCIPLES: a subset of "ae,me,mm,ks", default "ae,me,mm".         #
#   Kalai-Smorodinsky bargaining needs the exact maximum of every unit on its  #
#   own, i.e., one maximum efficiency solve per unit, about 1000 here, which   #
#   takes many hours. Add "ks" to run it.                                      #
# - HPM_RTE_COUPLER_ZMAX: the bus coupler threshold of c), 1e-4 pu by default, #
#   0 keeps every coupler.                                                     #
# - HPM_ANGLE_REFERENCE=global decides the angle of every unit relative to the #
#   reference bus, as in the paper. The default is the unit's own fundamental  #
#   voltage.                                                                   #
# - HPM_SOC_SOLVER: "clarabel" (default), "gurobi" or "mosek". Gurobi and      #
#   Mosek need a licence.                                                      #
#                                                                              #
# Solvers. Clarabel is the default. It needs a reduced-accuracy gap tolerance  #
# of 1e-3, otherwise it can report a numerical error on solves that converge   #
# to a small relative gap. Gurobi is faster but not reliable on this case:     #
# which fairness principles it fails on varies with the harmonic range and the #
# data, with and without presolve, so no Gurobi setting is recommended here.   #
# For instance (ii), no solver tried (Clarabel, Gurobi, Mosek) solves every    #
# principle reliably.                                                          #
#                                                                              #
# Data: pglib_opf_case1888_rte (PGLib-OPF v23.07), C. Josz, S. Fliscounakis,   #
# J. Maeght and P. Panciatici, licensed under CC BY 4.0, see data/.            #
################################################################################
# Changes to the input data                                                    #
#                                                                              #
# The script changes the source file as follows, in this order. Everything     #
# else, e.g., the loads, the line impedances and charging, the bus shunts and  #
# the ratings, is used as given.                                               #
# a) Buses. Every bus gets the IEC 61000-3-6:2008 harmonic voltage limits, a   #
#    reference angle of 0 and a voltage band of [0.9, 1.1] pu, replacing the   #
#    per-bus bands of the source, which range from 0.66 to 1.5 pu.             #
# b) Branches. The off-nominal transformer ratios are set to 1 and the phase   #
#    shifts to 0.                                                              #
# c) Bus couplers. Lines with a series impedance below HPM_RTE_COUPLER_ZMAX    #
#    (1e-4 pu, against up to 0.73 pu elsewhere) are removed and their buses    #
#    merged, as they make the model badly scaled. A merged bus carries the sum #
#    of the loads and shunts of its buses, so it is one harmonic unit.         #
# d) Generators. Every generator is in service with a minimum active power of  #
#    0, and every bus with a generator is a PV bus (the reference stays).      #
# e) Operating point. The fundamental is an optimal power flow at minimum      #
#    generation cost. For instance (ii) it runs in a [0.9, 1.05] pu band,      #
#    while the root mean square voltage limit stays at 1.1 pu: with            #
#    [0.9, 1.1] pu dozens of buses sit at exactly 1.1 pu, which leaves them no #
#    harmonic headroom.                                                        #
# f) Generator harmonic model. The source has no short-circuit data, so every  #
#    generator gets the subtransient reactance 1 pu on its own rating          #
#    hypot(Pmax, Qmax), i.e., rsc = 0 and xsc = baseMVA / hypot(Pmax, Qmax).   #
# g) Transformers. Every branch between two voltage levels becomes a           #
#    transformer, with the branch reactance as short-circuit reactance, the    #
#    branch resistance split equally over both windings, no magnetising        #
#    branch or line charging, and solidly earthed star points. The source      #
#    gives no vector groups, so a YNyn0 is assumed where the voltage of the    #
#    rule is at least 30 kV and a YNd11 otherwise, with the rule "paper": the  #
#    primary voltage, as in the paper, i.e., all YNyn0, and "secondary": the   #
#    secondary voltage, an extension with some 300 YNd11.                      #
# h) Zero sequence. The source has no zero-sequence data, so the lines, the    #
#    generators and the bus shunts keep their positive-sequence data at the    #
#    triplen harmonics, see `zero_sequence_standins!` in examples/common.jl.   #
#    The transformers of g) follow their windings.                             #
# i) Limits. Instance (i) keeps the individual harmonic voltage limits only.   #
# j) Transformer ratings (instance (ii)). A transformer whose rating is below  #
#    120 % of its fundamental winding current at the operating point of e)     #
#    gets that rating, so that none starts out overloaded. In the source,      #
#    transformer 2315 (bus 305 to bus 1676) is overloaded, which would force   #
#    the capacity of every unit to zero under absolute equality and            #
#    Kalai-Smorodinsky bargaining.                                             #
# Every load is a harmonic unit, without a current rating.                     #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - ported from the large-case-journal branch (January to February      #
#          2025) onto the current data model                                   #
# v0.4.0 - the fixed-fundamental model of v0.4.0 on a case read by read_case,  #
#          the paper set-up left to v0.3.0                                     #
################################################################################

using HarmonicPowerModels
using Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

# settings
instance   = get(ENV, "HPM_RTE_INSTANCE", "i")
hmax       = parse(Int, get(ENV, "HPM_RTE_HMAX", "50"))
rules      = strip.(split(get(ENV, "HPM_RTE_VECTOR_GROUP", "paper,secondary"), ","))
zmax       = parse(Float64, get(ENV, "HPM_RTE_COUPLER_ZMAX", "1e-4"))
soc_solver = lowercase(get(ENV, "HPM_SOC_SOLVER", "clarabel"))
angle_reference = get(ENV, "HPM_ANGLE_REFERENCE", "local") == "global" ? GlobalAngle() : LocalAngle()

instance in ("i", "ii") || error("HPM_RTE_INSTANCE must be i or ii, got $instance.")
all(in(("paper", "secondary")), rules) ||
    error("HPM_RTE_VECTOR_GROUP must list paper and/or secondary, got $rules.")

all_principles = Dict("ae" => AbsoluteEquality(), "me" => MaximumEfficiency(),
                      "mm" => Maximin(), "ks" => KalaiSmorodinsky())
principles = [all_principles[strip(p)] for p in split(get(ENV, "HPM_RTE_PRINCIPLES", "ae,me,mm"), ",")]

# solvers
solver_nlp = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
if soc_solver == "clarabel"
    using Clarabel
    solver_soc() = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false,
                       "reduced_tol_gap_rel" => 1e-3, "reduced_tol_gap_abs" => 1e-3)
elseif soc_solver == "gurobi"
    using Gurobi
    solver_soc() = JuMP.optimizer_with_attributes(Gurobi.Optimizer, "BarConvTol" => 1e-4,
                                                  "OutputFlag" => 0)
elseif soc_solver == "mosek"
    using MosekTools
    solver_soc() = JuMP.optimizer_with_attributes(Mosek.Optimizer, "QUIET" => true)
else
    error("HPM_SOC_SOLVER must be clarabel, gurobi or mosek, got $soc_solver.")
end

################################################################################
# Changes to the input data                                                    #
################################################################################

"a) every bus gets the IEC 61000-3-6:2008 limits, reference angle 0 and [0.9, 1.1] pu"
function set_buses!(case)
    for bus in case["bus"]
        bus["Vmin"], bus["Vmax"] = 0.9, 1.1
    end
    case["bus_harmonics"] = [Dict{String,Any}("standard" => "IEC61000-3-6:2008", "ref_angle" => 0.0)
                             for _ in case["bus"]]
    return case
end

"b) every branch at ratio 1 and phase shift 0"
function set_branches!(case)
    for br in case["branch"]
        br["ratio"], br["angle"] = 0.0, 0.0
    end
    return case
end

"""
c) merge the buses joined by an in-service line below `zmax` [pu] into one, the
lowest bus id of each group, and return the number of buses merged
"""
function merge_bus_couplers!(case, zmax)
    zmax > 0 || return 0
    root = Dict(Int(b["bus_i"]) => Int(b["bus_i"]) for b in case["bus"])
    find(i) = root[i] == i ? i : (root[i] = find(root[i]))
    for br in case["branch"]
        br["status"] > 0 && hypot(br["r"], br["x"]) < zmax || continue
        a, b = find(Int(br["fbus"])), find(Int(br["tbus"]))
        a == b || (root[max(a, b)] = min(a, b))
    end

    keep = Dict(Int(b["bus_i"]) => b for b in case["bus"] if find(Int(b["bus_i"])) == Int(b["bus_i"]))
    for bus in case["bus"]
        i, k = Int(bus["bus_i"]), find(Int(bus["bus_i"]))
        i == k && continue
        for col in ("Pd", "Qd", "Gs", "Bs")
            keep[k][col] += bus[col]
        end
        keep[k]["type"] = 3 in (bus["type"], keep[k]["type"]) ? 3 : max(keep[k]["type"], bus["type"])
    end
    merged = length(case["bus"]) - length(keep)

    filter!(b -> haskey(keep, Int(b["bus_i"])), case["bus"])
    for br in case["branch"]
        br["fbus"], br["tbus"] = find(Int(br["fbus"])), find(Int(br["tbus"]))
    end
    filter!(br -> br["fbus"] != br["tbus"], case["branch"])
    for gen in case["gen"]
        gen["bus"] = find(Int(gen["bus"]))
    end
    return merged
end

"d) every generator in service from 0, every generator bus a PV bus, f) its subtransient reactance"
function set_generators!(case)
    bus = Dict(Int(b["bus_i"]) => b for b in case["bus"])
    case["gen_sc"] = Dict{String,Any}[]
    for gen in case["gen"]
        gen["status"], gen["Pmin"] = 1, 0.0
        b = bus[Int(gen["bus"])]
        b["type"] == 1 && (b["type"] = 2)
        snom = hypot(gen["Pmax"], gen["Qmax"])
        push!(case["gen_sc"], Dict{String,Any}("rsc" => 0.0,
                                               "xsc" => snom > 0 ? case["baseMVA"] / snom : 0.0))
    end
    return case
end

"""
g) a copy of `case` in which every branch between two voltage levels is a
transformer with the vector group of `rule`
"""
function with_transformers(case, rule)
    case = deepcopy(case)
    kv = Dict(Int(b["bus_i"]) => b["baseKV"] for b in case["bus"])
    case["xfmr"] = Dict{String,Any}[]
    for br in case["branch"]
        f, t = Int(br["fbus"]), Int(br["tbus"])
        kv[f] == kv[t] && continue
        star = (rule == "paper" ? max(kv[f], kv[t]) : min(kv[f], kv[t])) >= 30.0
        push!(case["xfmr"], Dict{String,Any}(
            "f_bus" => f, "t_bus" => t, "status" => br["status"], "rateA" => br["rateA"],
            "r1" => br["r"] / 2, "r2" => br["r"] / 2, "xsc" => br["x"], "gsh" => 0.0,
            "vg" => star ? "Yy0" : "Yd11", "gnd1" => 1, "gnd2" => star ? 1 : 0))
    end
    filter!(br -> kv[Int(br["fbus"])] == kv[Int(br["tbus"])], case["branch"])
    return case
end

"e) the fundamental operating point, an optimal power flow in [0.9, `vmax`] pu"
function operating_point(case, vmax)
    opf = deepcopy(case)
    foreach(b -> b["Vmax"] = vmax, opf["bus"])
    return fundamental_point(harmonic_data(opf; harmonics = [1]), solver_nlp;
                             problem = HarmonicOptimalPowerFlowProblem)
end

"""
j) raise the rating of every transformer below 120 % of its fundamental winding
current to that, and return the raised transformers by their row in `xfmr`
"""
function raise_transformer_ratings!(case, fp)
    vmin = Dict(Int(b["bus_i"]) => b["Vmin"] for b in case["bus"])
    nbr  = length(case["branch"])
    raised = Int[]
    for (k, x) in enumerate(case["xfmr"])
        e  = nbr + k
        cm = maximum(abs(fp.i_term[(e, t)]) for t in 1:2 if haskey(fp.i_term, (e, t)))
        vm = min(vmin[x["f_bus"]], vmin[x["t_bus"]])
        1.2 * cm > x["rateA"] / case["baseMVA"] / vm || continue
        x["rateA"] = 1.2 * cm * vm * case["baseMVA"]
        push!(raised, k)
    end
    return raised
end

case = read_case(joinpath(@__DIR__, "data", "case1888_rte.m"))
set_buses!(case)
set_branches!(case)
println("bus couplers below $zmax pu: $(merge_bus_couplers!(case, zmax)) buses merged")
set_generators!(case)
zero_sequence_standins!(case)

################################################################################
# Hosting capacity                                                             #
################################################################################

"the hosting capacity Ξ: the sum of the current magnitudes of all units over all harmonics"
hosting_capacity(res) = sum(abs(phasor(s, "i_unit")) for sol in values(res["solution"]["nw"])
                            for s in values(sol["unit"]) if s["type"] == "HarmonicSource")

mkpath(joinpath(@__DIR__, "output"))
H = collect(1:hmax)

rows = []
for rule in rules
    rcase = with_transformers(case, rule)
    nyd   = count(x -> x["vg"] == "Yd11", rcase["xfmr"])
    println("vector group rule $rule: $(length(rcase["xfmr"])) transformers, $nyd YNd11")

    fp = operating_point(rcase, instance == "ii" ? 1.05 : 1.1)
    if instance == "ii"
        raised = raise_transformer_ratings!(rcase, fp)
        isempty(raised) || println("transformer ratings raised to 120 % of the fundamental current: ",
                                   join(raised, ", "))
    end

    data = harmonic_data(rcase; harmonics = H)
    instance == "i" && filter!(l -> l isa VoltageIHDLimit, limits(data))

    csv = joinpath(@__DIR__, "output", "rte1888_v040_instance_$(instance)_$(rule)_h$(hmax).csv")
    write(csv, "principle,status,objective,hosting_capacity_pu,time_s\n")
    for p in principles
        time = @elapsed res = solve_hhc(data, solver_soc(), fp; principle = p, angle_reference)
        status = string(res["termination_status"])
        ok     = status in ("OPTIMAL", "ALMOST_OPTIMAL")
        row    = (; rule, principle = nameof(typeof(p)), status,
                    objective = ok ? res["objective"] : NaN,
                    capacity  = ok ? hosting_capacity(res) : NaN, time)
        push!(rows, row)
        open(io -> println(io, join((row.principle, row.status, row.objective, row.capacity, row.time), ",")),
             csv, "a")
        @printf("%-10s %-20s %-16s %12.4f %12.4f %10.1f\n", row.rule, row.principle, row.status,
                row.objective, row.capacity, row.time)
    end
end

println("\nRTE 1888-bus, instance ($instance), harmonics 2 to $hmax, $soc_solver, ",
        nameof(typeof(angle_reference)))
println("rule       principle            status            objective       Ξ [pu]   time [s]")
for r in rows
    @printf("%-10s %-20s %-16s %10.4f %12.4f %10.1f\n", r.rule, r.principle, r.status,
            r.objective, r.capacity, r.time)
end
