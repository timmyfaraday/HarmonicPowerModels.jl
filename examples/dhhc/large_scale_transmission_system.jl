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
#        square voltage and current (HPM_RTE_INSTANCE=ii, half an hour).       #
#                                                                              #
# The tables are printed and go to output/, the figures with the data they are #
# drawn from:                                                                  #
# - Table V, objective, hosting capacity Ξ and time under every fairness       #
#   principle, in tab_5_i.csv and tab_5_ii.csv,                                #
# - Fig. 4, the currents of instance (i), in fig_4.pdf and fig_4.csv,          #
# - Fig. 5, the currents of instance (ii), in fig_5.pdf and fig_5.csv,         #
# - Fig. 6, the voltage at bus 127, in fig_6.pdf and fig_6.csv,                #
# - Fig. 7, the impedance at bus 127, in fig_7.pdf and fig_7.csv, and as in    #
#   the paper, at bus 134, in fig_7_paper.pdf and fig_7_paper.csv, and         #
# - Fig. 8, the average voltage, in fig_8.pdf and fig_8.csv.                   #
# Figs. 4 and 6 to 8 are those of instance (i).                                #
#                                                                              #
# A draft erratum to the paper, not yet reviewed by all authors, with the      #
# corrected tables and figures, is in erratum_draft.pdf.                       #
#                                                                              #
# DIFFERENCES FROM THE PAPER. Those in Table V come from the accuracy of the   #
# solver, not from the network model, which is the same in the set-up of the   #
# paper.                                                                       #
# - Instance (ii): NO OPTIMAL SOLUTION WAS FOUND FOR THE PAPER. The stored     #
#   solver results behind its two values have no optimality status, and the    #
#   point behind the 3.59 of absolute equality violates the voltage limits.    #
#   Solved to optimality, absolute equality gives 12.17 and not 3.59, and      #
#   maximum efficiency 602.08 and not 575.70. Figs. 5a and 5b differ           #
#   accordingly.                                                               #
# - Instance (i): the objective values are 12.75 against 13.07 under absolute  #
#   equality, 629.06 against 630.02 under maximum efficiency, 0.04 under       #
#   maximin and 0.28 against 0.31 under Kalai-Smorodinsky bargaining, where Ξ  #
#   is 24.54 against 24.61. The last three end at the reduced accuracy of the  #
#   solver, see below, i.e., to about 0.1 %. Figs. 4, 6 and 8 show the pattern #
#   of the paper.                                                              #
# - THE 13.07 OF THE PAPER IS NOT FEASIBLE, 12.75 IS CORRECT. The stored       #
#   solution behind it (commit 3b543bd, February 2025) violates the circuit    #
#   equations by up to 0.009 pu, where the lowest voltage limit is about 0.002 #
#   pu, likely as Gurobi ran with a loose tolerance. With its currents, the    #
#   exact voltages exceed their limits at 22 of the 49 harmonics, by up to a   #
#   factor of 2.7 at the order 14. The exact solution of the same equations is #
#   12.75, within 0.11 % of the one here at every harmonic. Other settings do  #
#   not explain the 13.07: with the generator reactances growing with the      #
#   order it is 13.35, with the bus shunts 13.63 and with both 15.48. The      #
#   published points of the other three principles violate voltage limits too, #
#   by up to 29 % under maximum efficiency, 38 % under Kalai-Smorodinsky       #
#   bargaining and 39 % under maximin, and Figs. 4, 6 and 8 of the paper show  #
#   these points.                                                              #
# - The Ξ of maximin, 421.73 against 305.91, IS NOT FIXED BY ITS OBJECTIVE:    #
#   the objective is the smallest current, and many allocations share it.      #
# - Fig. 7: THE PAPER SHOWS BUS 134, NOT BUS 127. The impedance code of the    #
#   paper numbered the buses by their position, and bus 134 is the 127th.      #
#   fig_7.pdf is the correct figure, at bus 127, with the network model of     #
#   Table V. Its peak at the order 43 and dip at the order 32 are those of the #
#   voltage in Fig. 6, in the paper too. fig_7_paper.pdf repeats the figure of #
#   the paper, which also has another network model than its Table V, see      #
#   `figure_7_case`.                                                           #
#                                                                              #
# Settings, as environment variables:                                          #
# - HPM_RTE_INSTANCE: "i" (default) or "ii".                                   #
# - HPM_RTE_SETUP: "paper" (default) or "physical", see k). The files of the   #
#   physical set-up have names that end in _physical.                          #
# - HPM_RTE_HMAX: the highest harmonic, 50 by default, e.g., 7 for a quick     #
#   check of the set-up. The files then have names that end in, e.g., _h7.     #
# - HPM_RTE_VECTOR_GROUP: "paper" (default) or "secondary", see g). The files  #
#   of the latter have names that end in _secondary.                           #
# - HPM_RTE_PRINCIPLES: a subset of "ae,me,mm,ks", by default all four for     #
#   instance (i) and the "ae,me" of the paper for instance (ii). Under "ks"    #
#   instance (ii) takes one maximum efficiency solve per unit, i.e., 1000.     #
# - HPM_SOC_SOLVER: "clarabel" (default), "gurobi" or "mosek". Gurobi and      #
#   Mosek need a licence.                                                      #
#                                                                              #
# Solvers. Clarabel is the default. It needs a reduced-accuracy gap tolerance  #
# of 1e-3, otherwise it can report a numerical error on solves that converge   #
# to a small relative gap. Gurobi is faster but not reliable on this case:     #
# which fairness principles it fails on varies with the harmonic range and the #
# data, with and without presolve, so no Gurobi setting is recommended here.   #
# Clarabel solves instance (ii) under absolute equality and maximum efficiency #
# to its full accuracy, in 13 and 19 minutes.                                  #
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
# c) Bus couplers, physical set-up only. Lines with a series impedance below   #
#    1e-4 pu, against up to 0.73 pu elsewhere, are removed and their buses     #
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
# k) Set-up. The set-up of the paper differs from the default of the package,  #
#    which the physical set-up keeps, in four choices:                         #
#    - a generator has the same subtransient impedance j xsc at every          #
#      harmonic, where the physical one is j h xsc,                            #
#    - a bus shunt has its fundamental susceptance at every harmonic, where    #
#      the physical one of a capacitor grows with the order,                   #
#    - the angle of every unit is relative to the reference bus, `GlobalAngle`,#
#      where the physical one is relative to its own fundamental voltage, and  #
#    - the maximum current of a unit under Kalai-Smorodinsky bargaining holds  #
#      the voltage limit of its own bus, where the physical one holds those    #
#      of all buses.                                                           #
# Every load is a harmonic unit, without a current rating.                     #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - ported from the large-case-journal branch (January to February      #
#          2025) onto the current data model                                   #
# v0.4.0 - the fixed-fundamental model of v0.4.0 on a case read by read_case,  #
#          the paper set-up as a setting, Figs. 4 to 8, the maxima of          #
#          Kalai-Smorodinsky bargaining from the transfer impedances           #
################################################################################

using HarmonicPowerModels
using Ipopt, Plots, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

# settings
instance   = get(ENV, "HPM_RTE_INSTANCE", "i")
setup      = get(ENV, "HPM_RTE_SETUP", "paper")
hmax       = parse(Int, get(ENV, "HPM_RTE_HMAX", "50"))
rule       = get(ENV, "HPM_RTE_VECTOR_GROUP", "paper")
soc_solver = lowercase(get(ENV, "HPM_SOC_SOLVER", "clarabel"))

instance in ("i", "ii") || error("HPM_RTE_INSTANCE must be i or ii, got $instance.")
setup in ("paper", "physical") || error("HPM_RTE_SETUP must be paper or physical, got $setup.")
rule in ("paper", "secondary") || error("HPM_RTE_VECTOR_GROUP must be paper or secondary, got $rule.")

paper_setup     = setup == "paper"
zmax            = paper_setup ? 0.0 : 1e-4
angle_reference = paper_setup ? GlobalAngle() : LocalAngle()
tag             = (paper_setup ? "" : "_physical") * (rule == "paper" ? "" : "_secondary") * (hmax == 50 ? "" : "_h$hmax")

all_principles = Dict("ae" => AbsoluteEquality(), "me" => MaximumEfficiency(),
                      "mm" => Maximin(), "ks" => KalaiSmorodinsky())
labels         = Dict("ae" => "abs. eq.", "me" => "max. eff.", "mm" => "maximin", "ks" => "KS barg.")
chosen         = strip.(split(get(ENV, "HPM_RTE_PRINCIPLES", instance == "i" ? "ae,me,mm,ks" : "ae,me"), ","))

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

"""
k) hold the admittance of every generator and bus shunt of `data` over the
harmonics: that of a generator at its value 1 / (j xsc), that of a bus shunt at its
fundamental value
"""
function hold_shunts!(data)
    us, h = units(network(data)), orders(data)
    n1 = only(n for n in nw_ids(data) if h[n] == 1)
    for (u, s) in collect(us)
        s isa HarmonicPowerModels.Shunt || continue
        haskey(s.ext, :zero_sequence_of) && continue
        b = haskey(s.ext, :subtransient_of) ? maximum(n -> abs(s.b[n]) * h[n], nw_ids(data)) * -1 : s.b[n1]
        us[u] = HarmonicPowerModels.Shunt(; id = s.id, name = s.name, node = s.node, g = s.g, b, status = s.status, ext = s.ext)
    end
    return data
end

"the harmonic data of `case` at the orders `hs` in the instance chosen, with k) if `hold`, by default in the set-up of the paper"
function pose(case, hs; hold = paper_setup)
    data = harmonic_data(case; harmonics = hs)
    hold && hold_shunts!(data)
    instance == "i" && filter!(l -> l isa VoltageIHDLimit, limits(data))
    return data
end

################################################################################
# Hosting capacity                                                             #
################################################################################
"""
    unit_maxima(case, data, fp) -> Dict{Tuple{Int,Int},Float64}

The largest current `(u, n)` of every unit `u` at every network index `n` of
`data` on its own, under the individual harmonic voltage limits, from the transfer
impedances at one order after the other: those of all buses, or of its own bus
alone in the set-up of the paper, see k). Only instance (i) has no other limit.
"""
function unit_maxima(case, data, fp)
    maxima = Dict{Tuple{Int,Int},Float64}()
    index  = Dict(h => n for (n, h) in orders(harmonics_only(data)))
    for h in H[2:end]
        d   = pose(case, [1, h])
        tz  = transfer_impedances(harmonics_only(d), fp)
        ihd = Dict(l.node => l.ihd_max[h] for l in limits(d) if l isa VoltageIHDLimit)
        u_max = [get(ihd, i, Inf) * abs(fp.v[i]) for i in tz.nodes]
        for (k, u) in enumerate(tz.sources)
            own  = findfirst(==(units(network(d))[u].node), tz.nodes)
            rows = paper_setup ? (own:own) : eachindex(tz.nodes)
            maxima[(u, index[h])] = minimum(u_max[r] / abs(tz.Z[h][r, k]) for r in rows)
        end
    end
    return maxima
end
"the impedance at bus `i` of `case` at every order of `hs` [pu], from a harmonic source at that bus alone"
function impedance_at(case, i, hs, fp; hold = paper_setup)
    case = deepcopy(case)
    for (b, r) in zip(case["bus"], case["bus_harmonics"])
        b["bus_i"] == i && b["Pd"] == 0 && b["Qd"] == 0 && (b["Pd"] = 1e-6)        # a source needs a load
        r["source"] = b["bus_i"] == i ? 1 : 0
    end
    tz = transfer_impedances(harmonics_only(pose(case, [1; hs]; hold)), fp)
    return [tz.Z[h][findfirst(==(i), tz.nodes), 1] for h in hs]
end

"""
a copy of `case` with the network model behind Fig. 7 of the paper: every
generator has a short-circuit power of 2.1 GVA with an X/R ratio of 20, growing
with the order, and there are no bus shunts
"""
function figure_7_case(case)
    case = deepcopy(case)
    z = case["baseMVA"] / 2100
    r = z / hypot(1, 20)
    foreach(g -> (g["rsc"] = r; g["xsc"] = 20r), case["gen_sc"])
    foreach(b -> b["Gs"] = b["Bs"] = 0.0, case["bus"])
    return zero_sequence_standins!(case)
end

"the hosting capacity of `data` under the principle of the key `p`, with the maxima of `unit_maxima` in instance (i)"
function hosting(case, data, fp, p)
    principle = all_principles[p]
    p == "ks" && instance == "i" ||
        return solve_hhc(data, solver_soc(), fp; principle, angle_reference)
    t   = @elapsed maxima = unit_maxima(case, data, fp)
    @printf("maximum current of every unit on its own: %.1f s\n", t)
    ext = Dict{Symbol,Any}(:fundamental => fp, :principle => principle, :angle_reference => angle_reference, :i_magn_max => maxima)
    return solve_model(harmonics_only(data), HostingCapacityProblem, HarmonicIVRFormulation, solver_soc(); ext)
end

H    = collect(1:hmax)
case = read_case(joinpath(@__DIR__, "data", "case1888_rte.m"))
set_buses!(case)
set_branches!(case)
println("bus couplers below $zmax pu: $(merge_bus_couplers!(case, zmax)) buses merged")
set_generators!(case)
zero_sequence_standins!(case)
case = with_transformers(case, rule)
println("vector group rule $rule: $(length(case["xfmr"])) transformers, $(count(x -> x["vg"] == "Yd11", case["xfmr"])) YNd11")

fp = operating_point(case, instance == "ii" ? 1.05 : 1.1)
if instance == "ii"
    raised = raise_transformer_ratings!(case, fp)
    isempty(raised) || println("transformer ratings raised to 120 % of the fundamental current: ", join(raised, ", "))
end
data  = pose(case, H)
units_by_bus = sources_by_node(data)
unit  = [units_by_bus[i] for i in loaded_buses(case)]                           # the units 1 to 1000, in case order
index = Dict(h => n for (n, h) in orders(harmonics_only(data)))
hs    = H[2:end]
limit = Dict(h => maximum(l.ihd_max[h] for l in limits(data) if l isa VoltageIHDLimit) for h in hs)

# Table V: solved one principle after the other, each row printed and written as it is there
"the matrix of `f` of component `id` of the kind `kind` over the `ids` and the harmonics"
over(f, res, kind, ids) = [f(nw_solution(res, index[h])[kind]["$id"]) for id in ids, h in hs]
println("\nTable V, instance ($instance), $setup set-up, harmonics 2 to $hmax, $soc_solver")
instance == "i" && println("the 13.07 (abs. eq.) of the paper violates the circuit equations and the voltage limits, their exact solution is 12.75, see the header")
instance == "ii" && println("no optimal solution was found for the paper: its 3.59 (abs. eq.) and 575.70 (max. eff.) have no optimality status")
println("principle   status                objective       Ξ [pu]     time [s]")
rows, current, voltage = [], Dict{String,Matrix{Float64}}(), Dict{String,Matrix{Float64}}()
buses = [Int(b["bus_i"]) for b in case["bus"]]
for p in chosen
    time   = @elapsed res = hosting(case, data, fp, p)
    status = string(res["termination_status"])
    solved = status in ("OPTIMAL", "ALMOST_OPTIMAL")
    if solved
        current[p] = over(s -> abs(phasor(s, "i_unit")), res, "unit", unit)
        voltage[p] = over(s -> abs(phasor(s, "v")), res, "node", buses)
    end
    push!(rows, [labels[p], status, solved ? res["objective"] : NaN, solved ? sum(current[p]) : NaN, time])
    @printf("%-10s  %-18s %12.4f %12.4f %12.1f\n", rows[end]...)
    flush(stdout)
    write_csv(@__DIR__, "tab_5_$(instance)$(tag).csv", ["fairness_criterion", "status", "objective", "hosting_capacity_pu", "time_s"], rows)
end

# FIGURES ######################################################################
solved = [p for p in chosen if haskey(current, p)]
hticks = [2; 10:10:hmax]

# Figs. 4 and 5: the current of every 40th unit from the first, on a logarithmic
# color scale. Every cell is drawn as 10 by 10, as viewers blur the edges of a cell.
shown  = 1:40:length(unit)
fine(x, step) = [v + step * (k - 5.5) / 10 for v in x for k in 1:10]
fig    = instance == "i" ? "fig_4" : "fig_5"
write_csv(@__DIR__, "$fig$tag.csv", ["fairness_criterion"; "unit"; "bus"; ["i_magn_pu_$h" for h in hs]],
          [[labels[p]; k; loaded_buses(case)[k]; current[p][k, :]] for p in solved for k in shown])
panels = map(enumerate(solved)) do (j, p)
    heatmap(fine(hs, 1), fine(shown, 40), repeat(log10.(clamp.(current[p][shown, :], 1e-5, 1e-1)); inner = (10, 10)); PAPER..., color = :jet, clims = (-5, -1),
            title = "($("abcd"[j])) $(Dict("ae" => "absolute equality", "me" => "maximum efficiency", "mm" => "maximin", "ks" => "Kalai-Smorodinsky bargaining")[p])",
            xlabel = "harmonic \$h\$ [-]", ylabel = j == 1 ? "harmonic unit \$u\$ [-]" : "", xticks = hticks, yticks = [1; 250:250:1000],
            colorbar = j == length(solved), colorbar_title = "\$\\log_{10}\$ of the current \$I^{\\mathrm{mag}}_{u,h}\$ [pu]")
end
if !isempty(solved)
    share  = [fill(1.0, length(solved) - 1); 1.28] ./ (length(solved) + 0.28)           # the last one holds the color bar
    layout = length(solved) == 1 ? 1 : grid(1, length(solved); widths = share)
    write_figure(@__DIR__, "$fig$tag.pdf", plot(panels...; layout, size = (310 * length(solved) + 90, 300),
                                                left_margin = 5Plots.mm, bottom_margin = 6Plots.mm))
end

if instance == "i"
    colors = Dict("ae" => :blue, "me" => :darkorange, "mm" => :deeppink, "ks" => :limegreen)

    "the figure and file `name` of the voltage `v[p]` per harmonic under every principle, with the limit"
    function voltage_figure(name, v, ylims, exponents)
        write_csv(@__DIR__, "$name$tag.csv", ["harmonic"; [labels[p] for p in solved]; "ihd limit"], [[h; [v[p][k] for p in solved]; limit[h]] for (k, h) in enumerate(hs)])
        plt = plot(; PAPER..., yscale = :log10, ylims, yticks = decades(exponents), xlims = (1, hmax + 1), xticks = hticks, size = (620, 330),
                   xlabel = "harmonic \$h\$ [-]", ylabel = "voltage magnitude \$|\\bar{U}|\$ [pu]", legend = :outerbottom, legend_column = 5)
        series = [[(labels[p], v[p], colors[p]) for p in solved]; ("ihd limit", [limit[h] for h in hs], :black)]
        for (label, y, color) in series
            plot!(plt, hs, max.(y, ylims[1]); label, color, linestyle = :dot, marker = :circle, markersize = 2.8, markerstrokewidth = 0)
        end
        write_figure(@__DIR__, "$name$tag.pdf", plt)
    end

    bus = 127
    row = findfirst(==(bus), buses)
    row === nothing && error("bus $bus is merged into another one")
    voltage_figure("fig_6", Dict(p => voltage[p][row, :] for p in solved), (1e-7, 1e-1), -7:-1)
    voltage_figure("fig_8", Dict(p => vec(sum(voltage[p]; dims = 1)) ./ length(buses) for p in solved), (1e-5, 1e-1), -5:-1)

    "the figure and file `name` of the impedance `z` at bus `i` per harmonic"
    function impedance_figure(name, i, z)
        write_csv(@__DIR__, "$name$tag.csv", ["harmonic", "z_magn_pu"], collect(zip(hs, z)))
        write_figure(@__DIR__, "$name$tag.pdf",
            plot(hs, z; PAPER..., color = :black, label = "", yscale = :log10, ylims = (1e-3, 1e2), yticks = decades(-3:2), xlims = (2, hmax), xticks = hticks,
                 size = (620, 290), xlabel = "harmonic \$h\$ [-]", ylabel = "impedance magnitude \$|\\bar{Z}_{$i,h}|\$ [pu]"))
    end

    # Fig. 7: fig_7 is the correct result, at bus 127. fig_7_paper repeats the
    # paper, the 127th bus in the order of the bus numbers, i.e., bus 134
    impedance_figure("fig_7", bus, abs.(impedance_at(case, bus, hs, fp)))
    if zmax == 0
        bus_paper = sort(Int[b["bus_i"] for b in case["bus"]])[bus]
        println("\nFig. 7 of the paper shows bus $bus_paper, the $(bus)th bus, and not bus $bus")
        impedance_figure("fig_7_paper", bus_paper, abs.(impedance_at(figure_7_case(case), bus_paper, hs, fp; hold = false)))
    end
end
println("\ntable and figures written to output/")
