################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Exact Lower Bound for Equitable Harmonic Hosting Capacity                    #
# Numerical illustration: large-scale transmission system (RTE 1888-bus)       #
#                                                                              #
# Reproduces the table "Objective value, harmonic hosting capacity and         #
# computation time for the Rte 1888 bus test system" for the four fairness     #
# principles, for                                                              #
#   (i)  individual harmonic voltage (ihd) limits only (default), and          #
#   (ii) ihd, thd and rms limits (set HPM_RTE_INSTANCE=ii, takes hours).       #
#                                                                              #
# The paper solves the second-order cone model with Gurobi v11.0.3. This       #
# script uses the open-source Clarabel by default, which solves every case     #
# below to residuals of about 1e-12. Set HPM_SOC_SOLVER=gurobi to use Gurobi,  #
# which needs a licence, see difference 6 below, or HPM_SOC_SOLVER=mosek to    #
# use Mosek, which also needs a licence. Clarabel does not solve instance (ii) #
# reliably: 10 of its 16 solves stop with SLOW_PROGRESS.                       #
#                                                                              #
# Set HPM_RTE_HMAX to a small number, e.g., 7, for a quick check of the set-up.#
#                                                                              #
# Paper set-up switch. HPM_PAPER_SETUP=true reproduces the model of the code   #
# used for the paper (large-case-journal 3b543bd), see differences 3, 5, 7 and #
# 9 below: the generator admittance -j / xsc at every harmonic, global         #
# harmonic angles, bus shunts at their fundamental value and no bus coupler    #
# merge. The default is the current model. With the switch, instance (i)       #
# gives 629.25 for max. eff. against the published 630.02.                     #
#                                                                              #
# HPM_RTE_VECTOR_GROUP selects the transformer vector groups: "paper" for the  #
# set-up of the paper and "secondary" for its extension, see below. By default #
# both run one after the other, and the results are printed next to the        #
# published values.                                                            #
#                                                                              #
# Data: pglib_opf_case1888_rte (PGLib-OPF v23.07), C. Josz, S. Fliscounakis,   #
# J. Maeght and P. Panciatici, licensed under CC BY 4.0, see data/.            #
################################################################################
# Changes to the input data                                                    #
#                                                                              #
# The script changes the source file as follows, in this order. Everything     #
# else, e.g., the loads, the line impedances and charging, the 45 bus shunts   #
# and the ratings, is used as given.                                           #
# a) Buses. Every bus gets the IEC 61000-3-6:2008 harmonic voltage limits, a   #
#    reference angle of 0 and a voltage band of [0.9, 1.1] pu, replacing the   #
#    per-bus bands of the source, which range from 0.66 to 1.5 pu.             #
# b) Branches. The 405 off-nominal transformer taps (0.74 to 1.14) are set to  #
#    1, and the phase shifts of the 4 lines that have one are set to 0.        #
# c) Bus couplers. The 10 lines below 1e-4 pu are removed and their buses      #
#    merged, see difference 7 below (HPM_RTE_COUPLER_ZMAX=0 skips this).       #
# d) Generators. The 7 generators out of service are switched on, every        #
#    minimum active power is set to 0 (295 were non-zero), and the 4 load      #
#    buses whose generator was out of service become generator buses           #
#    (PowerModels' parser already does this for the other 4).                  #
# e) Operating point. The bus voltages and the generator set-points are        #
#    replaced by the solution of a current-voltage optimal power flow. For     #
#    instance (ii) that power flow uses a voltage band of [0.9, 1.05] pu,      #
#    while the rms voltage limit stays at 1.1 pu: with [0.9, 1.1] pu it puts   #
#    dozens of buses at exactly 1.1 pu, which leaves them no harmonic voltage  #
#    headroom and gives zero capacity under abs. eq. and KS barg.              #
# f) Generator harmonic model. The source has no short-circuit data, so each   #
#    generator gets rsc = 0 and xsc = 1 / Snom, see difference 3 below.        #
# g) Transformers. The 551 branches between two voltage levels become          #
#    transformers, with the branch reactance as short-circuit reactance, the   #
#    branch resistance split equally over both windings, no magnetising        #
#    branch, solidly earthed star points and the vector group of the chosen    #
#    rule, see difference 1 below. These branches have no line charging.       #
# h) Harmonic data. replicate derives the harmonic networks. Instance (i)      #
#    does not build the thd, rms voltage and rms current limits.               #
# i) Zero sequence. The source has no zero-sequence data, so the lines, the    #
#    generators and the 45 bus shunts keep their positive-sequence data at     #
#    the triplen harmonics (zero_sequence_fallback), as in the paper. The      #
#    transformers of g) follow their winding rules.                            #
# j) Transformer ratings. A transformer whose rating is below 120 % of its     #
#    fundamental winding current in the power flow of the hosting capacity     #
#    model, i.e., with the transformers of g), gets that rating. In            #
#    the source, transformer 2315 (bus 305 to bus 1676) carries 7.63 pu        #
#    against a rating of 6.74 pu, see difference 8 below. This raises 9        #
#    transformers at the operating point of instance (i) and 23 at that of     #
#    instance (ii).                                                            #
# Every load (1000) is a harmonic unit. As in the paper, the units have no     #
# current rating in the hosting capacity model.                                #
#                                                                              #
################################################################################
# Differences from the published results                                       #
#                                                                              #
# Instance (i), H = {2, ..., 50}, objective / Ξ [pu] / time [s]:               #
#   fairness crit.   published (Gurobi)       Clarabel, rule "paper"           #
#   abs. eq.         13.07 / 13.07 / 307.5    12.04 / 12.04 / 171.9            #
#   max. eff.        630.02 / 630.02 / 142.7  436.02 / 436.02 / 83.8           #
#   maximin          0.04 / 305.91 / 101.07   0.04 / 269.84 / 125.5            #
#   KS barg.         0.31 / 24.61 / 131.9     2.09 / 41.26 / 370.0             #
#   fairness crit.   Clarabel, rule "secondary"                                #
#   abs. eq.         12.17 / 12.17 / 114.9                                     #
#   max. eff.        487.17 / 487.17 / 99.3                                    #
#   maximin          0.04 / 291.34 / 116.2                                     #
#   KS barg.         2.14 / 43.73 / 347.9                                      #
# Times include building the model, and for KS barg. about 250 s for the       #
# maximum current of each unit. Computed on 1 December 2026, Apple M5.         #
#                                                                              #
# Instance (ii), H = {2, ..., 50}, objective / Ξ [pu] / time [s], with the     #
# operating point of e) in [0.9, 1.05] pu and the ratings of j):               #
#   fairness crit.   published (Gurobi)       Clarabel, rule "paper"           #
#   abs. eq.         3.59 / 3.59 / 85 h       11.35 / 11.35 / 2921 (a)         #
#   max. eff.        575.70 / 575.70 / 4.6 h  412.48 / 412.48 / 1777           #
#   maximin          not published            0.04 / 255.31 / 2770 (a)         #
#   KS barg.         not published            2.06 / 38.78 / 2424 (a)          #
#   fairness crit.   Clarabel, rule "secondary"                                #
#   abs. eq.         numerical error, Mosek gives 11.48 / 11.48 / 197          #
#   max. eff.        460.37 / 460.37 / 2346                                    #
#   maximin          0.04 / 274.55 / 3068 (a)                                  #
#   KS barg.         numerical error, Mosek stalls (SLOW_PROGRESS)             #
# (a) ALMOST_OPTIMAL. Mosek (HPM_SOC_SOLVER=mosek) gives 11.35 for abs. eq.    #
#     of rule "paper", as Clarabel, and stalls on the other principles.        #
# Computed on 7 December 2026 (commit 2c0bcea), Apple M5.                      #
# The published instance (ii) values are not certified optima. The raw Gurobi  #
# results behind the table (large-case-journal, deprecated/results, commit     #
# 3b543bd) end with primal status UNKNOWN_RESULT_STATUS for abs. eq. (after    #
# 85 h, i.e., the published time is in hours), max. eff. (4.6 h) and maximin,  #
# and with NUMERICAL_ERROR for KS barg. The stored abs. eq. point is           #
# infeasible, e.g., 15.9 pu at bus 448 at h = 8, so 3.59 is no valid hosting   #
# capacity. The max. eff. gap has the causes of instance (i), see below: with  #
# the paper's generator model, global angles, unscaled bus shunts and no       #
# coupler merge (side script, Clarabel, rule "paper", 12 December 2026),       #
# instance (ii) gives, objective / Xi [pu] / time [min]:                       #
#   abs. eq.         12.20 / 12.20 / 43               (published 3.59)         #
#   max. eff.        601.74 / 601.74 / 30             (published 575.70)       #
#   maximin          0.0385 / 382.27 / 42 (a)                                  #
#   KS barg.         2.10 / 44.73 / 50 (a)                                     #
# The max. eff. optimum lies 4.5 % above the published value, at a feasible    #
# point (largest harmonic rms voltage 0.056 pu), so the published run most     #
# likely stopped short of the optimum. Under every principle the paper's       #
# set-up raises Xi, by 7 to 50 %.                                              #
#                                                                              #
# 1) Vector groups. The paper assigns YNyn0 when the primary voltage is at     #
#    least 30 kV and YNd11 otherwise, which on this case gives YNyn0 for all   #
#    551 transformers. Rule "paper" reproduces this set-up. Rule "secondary"   #
#    extends the paper with the arguably more realistic secondary voltage,     #
#    which gives 298 YNd11 transformers.                                       #
# 2) Lossless delta windings in the zero sequence. Of the YNd11 of rule        #
#    "secondary", 248 are derived from branches with br_r = 0. A delta winding #
#    with zero resistance got no zero sequence equation, so its internal       #
#    voltage, and through the core the zero sequence voltages of the grid,     #
#    were free, and the solver chose them to its advantage. The model now      #
#    holds that internal voltage at zero, i.e., an ideal zero sequence short   #
#    (v0.3.0), so these transformers are only modelled correctly since then.   #
#    For H = {2, ..., 7} with Clarabel, the correction lowers Ξ from 5.18 to   #
#    4.45 (abs. eq.), from 136.64 to 87.33 (max. eff.) and from 73.44 to 45.77 #
#    (maximin). Rule "paper" has no delta windings, so it is not affected.     #
#                                                                              #
# The other known differences with the code used for the paper apply to both   #
# rules. Differences 3 and 5 explain the instance (i) gap. With the paper's    #
# generator model, global angles and unscaled bus shunts (side script,         #
# Clarabel, rule "paper", 12 December 2026), instance (i) gives:               #
#   variant                              abs. eq.   max. eff.                  #
#   this script                          12.05      435.99                     #
#   + paper generator model              12.56      499.73                     #
#   + global angles                      12.42      563.37                     #
#   + both                               13.31      633.36                     #
#   + both + unscaled bus shunts         12.77      629.16                     #
#   published (Gurobi)                   13.07      630.02                     #
# The script with HPM_PAPER_SETUP=true gives 12.77 and 629.25 (as the side     #
# script without the coupler merge), and for maximin 0.04 / Xi 383.32 and for  #
# KS barg. 2.10 / Xi 46.75, against 0.04 / 305.91 and 0.31 / 24.61 published.  #
# The KS gap comes from difference 4, the maximin gap was not analysed.        #
# Without the coupler merge of 7), max. eff. gives 629.25. The angle reference #
# adds about 130 and the generator model about 65, more together than apart,   #
# as they interact; the shunt scaling of 9) takes off about 4. Our shortfall   #
# sat at the odd harmonics, e.g., the total unit current at h = 13 was 21.0    #
# against 33.4 stored, which the angle reference explains, while h = 2         #
# matched (6.31 against 6.34). The abs. eq. residual of 2.3 % is within the    #
# objective error of Gurobi at BarConvTol 1e-4, see 6). The bus ihd limits are #
# the same in both codes, ihdmax times the fundamental vm, and the paper's     #
# operating point also used [0.9, 1.1] pu. Each of the three choices of this   #
# script is the more physical one, so its lower capacity is a modelling        #
# choice, not an error. In the stored solution of the paper the generator      #
# currents were not linked to the network (no generator current constraint),   #
# so they sat at arbitrary values of up to 15 pu, without effect on the        #
# capacity.                                                                    #
# 3) Generators. The paper does not state a harmonic generator model. The code #
#    used for the paper (large-case-journal 3b543bd) added a frequency-        #
#    independent shunt susceptance b = -1 / xd, xd = 1 / Snom on the system    #
#    base, at every harmonic, i.e., an impedance j xd at every h. This script  #
#    uses the subtransient impedance j xd h, which grounds h times less.       #
# 4) Kalai-Smorodinsky bargaining. The maximum current of each unit is now the #
#    exact single-unit maximum over the ihd limits of all buses, rather than   #
#    the limit at the unit's own bus, which was an upper bound.                #
# 5) Harmonic angle reference. Since the paper, harmonic angles are by default #
#    relative to each unit's own fundamental voltage (local reference), rather #
#    than to the reference bus (global reference, used in the paper).          #
#    The code used for the paper put every unit at angle 0 in the network      #
#    frame, e.g., all 378 active units at h = 5. The local reference spreads   #
#    them from -61 to 152 degrees, so their injections cancel less.            #
# 6) Solver. The values above were computed with Clarabel. It needs a          #
#    reduced-accuracy gap tolerance of 1e-3, otherwise it reports a numerical  #
#    error on abs. eq. and maximin, although these converge to a relative gap  #
#    below 3e-6. Gurobi (BarConvTol 1e-4) is 1.5 to 3 times faster, but        #
#    leaves equality residuals of 1e-4 to 3e-3 and objectives about 1% off     #
#    Clarabel's. With its default presolve it fails on maximin, and with       #
#    presolve off it fails on abs. eq. and KS barg., so the script switches    #
#    presolve off for maximin only. Even so, Gurobi is not reliable on this    #
#    case: with H = {2, ..., 7} it fails on abs. eq. and KS barg., which it    #
#    solves with H = {2, ..., 50}.                                             #
# 7) Bus couplers. Ten lines have a series impedance below 1e-4 pu, i.e.,      #
#    bus couplers, against up to 0.73 pu elsewhere. That spread of more than   #
#    four orders of magnitude makes the model badly scaled, so their buses     #
#    are merged (HPM.merge_bus_couplers!) before the fundamental power flow.   #
#    The voltage error is at most 1e-4 pu times the coupler current, which is  #
#    negligible against the ihd limits. Set HPM_RTE_COUPLER_ZMAX=0 to keep     #
#    them. The paper did not merge them.                                       #
# 8) Transformer current limits (instance (ii)). Since v0.3.0 the second-      #
#    order cone model limits the rms current of both windings of every         #
#    transformer, which the code used for the paper did not build. In the      #
#    source data, transformer 2315 is overloaded at the fundamental, which     #
#    would force its harmonic current to zero, and with it the capacity of     #
#    every unit under absolute equality and Kalai-Smorodinsky bargaining.      #
#    Change j) raises its rating, so the instance stays comparable with the    #
#    paper. With the source rating and Clarabel, the transformer limits lower  #
#    the maximum efficiency capacity of rule "secondary" from 393.36 to 379.22.#
# 9) Bus shunts. Since the paper, replicate scales a capacitive bus shunt      #
#    with h and an inductive one with 1/h. The code used for the paper kept    #
#    them at their fundamental value.                                          #
#                                                                              #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - ported from the large-case-journal branch (January to February      #
#          2025) onto the current data model                                   #
################################################################################

# environment: this folder carries its own Project.toml, so the script runs
# from a base Julia installation
using Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

# load pkgs
using HarmonicPowerModels
using PowerModels
using JuMP
using Ipopt
using Printf

# pkg const
const PMs = PowerModels
const HPM = HarmonicPowerModels

# silence the warnings of PowerModels
PMs.silence()

# settings
instance    = get(ENV, "HPM_RTE_INSTANCE", "i")             # "i" or "ii"
soc_solver  = lowercase(get(ENV, "HPM_SOC_SOLVER", "clarabel")) # "clarabel", "gurobi" or "mosek"
hmax        = parse(Int, get(ENV, "HPM_RTE_HMAX", "50"))    # highest harmonic
# HPM_RTE_VECTOR_GROUP selects the vector group rule(s), run one after the other:
# "paper" reproduces the set-up of the paper, "secondary" extends it, see the
# differences from the published results above
rules       = [strip(r) for r in
                split(get(ENV, "HPM_RTE_VECTOR_GROUP", "paper,secondary"), ",")]
all(r -> r in ("paper", "secondary"), rules) ||
    error("HPM_RTE_VECTOR_GROUP must list paper and/or secondary, got $rules.")
all_principles = Dict("ae" => "absolute equality", "me" => "maximum efficiency",
                      "mm" => "maximin", "ks" => "Kalai-Smorodinsky bargaining")
# HPM_RTE_PRINCIPLES selects a subset, e.g., "ae,me,mm". Kalai-Smorodinsky needs
# the maximum current of every unit on its own. As in the paper, it is computed
# from the harmonic transfer impedance (ks_cmdmax = "impedance", about a minute)
# rather than with one maximum efficiency solve per unit (about 1000 here, hours).
principles  = [all_principles[strip(p)] for p in 
                split(get(ENV, "HPM_RTE_PRINCIPLES", "ae,me,mm,ks"), ",")]

# solvers
solver_nlp = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
## the second-order cone solver per fairness principle, see difference 6
if soc_solver == "gurobi"
    using Gurobi
    solver_soc(principle) = JuMP.optimizer_with_attributes(Gurobi.Optimizer,
                                "BarConvTol" => 1e-4,
                                "Presolve" => principle == "maximin" ? 0 : -1,
                                "OutputFlag" => 0)
elseif soc_solver == "mosek"
    using MosekTools
    solver_soc(principle) = JuMP.optimizer_with_attributes(Mosek.Optimizer,
                                "QUIET" => true)
elseif soc_solver == "clarabel"
    using Clarabel
    solver_soc(principle) = JuMP.optimizer_with_attributes(Clarabel.Optimizer,
                                "verbose" => false,
                                "reduced_tol_gap_rel" => 1e-3,
                                "reduced_tol_gap_abs" => 1e-3)
else
    error("HPM_SOC_SOLVER must be clarabel, gurobi or mosek, got $soc_solver.")
end

# read-in data
path = joinpath(@__DIR__, "data", "case1888_rte.m")
data = PMs.parse_file(path)

## bus: IEC 61000-3-6:2008 limits and a [0.9, 1.1] pu voltage band, change a)
for bus in values(data["bus"])
    bus["standard"]     = "IEC61000-3-6:2008"
    bus["ref_angle"]    = 0.0
    bus["vmax"]         = 1.1
    bus["vmin"]         = 0.9
end

## branch: no tap ratio or phase shift, change b)
for branch in values(data["branch"])
    branch["tap"]       = 1.0
    branch["shift"]     = 0.0
end

## bus couplers, change c): merge the buses joined by a near-zero impedance
## line, see the differences from the published results above
# paper set-up switch, see the header
paper_setup  = parse(Bool, get(ENV, "HPM_PAPER_SETUP", "false"))
zmax_coupler = parse(Float64, get(ENV, "HPM_RTE_COUPLER_ZMAX", paper_setup ? "0" : "1e-4"))
if zmax_coupler > 0.0
    merged = HPM.merge_bus_couplers!(data; zmax=zmax_coupler)
    println("bus couplers below $zmax_coupler pu: $(length(merged)) buses merged")
end

## gen: switch on all generators, allow them to go down to zero output, change d)
for gen in values(data["gen"])
    gen["gen_status"]   = 1
    gen["pmin"]         = 0.0
    gen_bus = data["bus"]["$(gen["gen_bus"])"]
    gen_bus["bus_type"] == 1 && (gen_bus["bus_type"] = 2)   # keep the slack bus
end

# fundamental operating point, change e): a current-voltage optimal power flow
# gives a feasible operating point, which is then fixed as the generator
# set-points. For instance (ii) it runs in a [0.9, 1.05] pu band, so that every bus
# keeps headroom below the rms voltage limit of 1.1 pu
data_opf = deepcopy(data)
if instance == "ii"
    for bus in values(data_opf["bus"]); bus["vmax"] = 1.05; end
end
result_opf = PMs.solve_opf_iv(data_opf, PMs.IVRPowerModel, solver_nlp)
result_opf["termination_status"] in (PMs.LOCALLY_SOLVED, PMs.ALMOST_LOCALLY_SOLVED) ||
    error("The fundamental optimal power flow did not solve: $(result_opf["termination_status"]).")
sol_opf = result_opf["solution"]

for (nb, bus) in data["bus"]
    vr, vi = sol_opf["bus"][nb]["vr"], sol_opf["bus"][nb]["vi"]
    bus["vm"]   = hypot(vr, vi)
    bus["va"]   = atan(vi, vr)
end

for (ng, gen) in data["gen"]
    gen["pg"]   = sol_opf["gen"][ng]["pg"]
    gen["qg"]   = sol_opf["gen"][ng]["qg"]
    gen["vg"]   = data["bus"]["$(gen["gen_bus"])"]["vm"]

    # subtransient reactance, change f): 1 pu on the machine base (empirical
    # value, Heuck, Dettmann and Schulz / Oswald and Oeding), i.e., Sbase / Snom on
    # the system base. At harmonic h it is scaled to h * xsc by replicate.
    snom = hypot(gen["pmax"], gen["qmax"])
    gen["rsc"]  = 0.0
    gen["xsc"]  = snom > 0.0 ? 1.0 / snom : 0.0
end

# zero sequence, change i): no zero-sequence data in the source, so the
# positive-sequence data of the lines, generators and bus shunts stand in
data["zero_sequence_fallback"] = true

# transformers, change g): every branch between two voltage levels becomes a
# transformer.
# The source file does not give the vector group. A YNyn0 is assumed when the
# rule's voltage is at least 30 kV and a YNd11 otherwise, with
#   "paper":     the primary voltage, as in the paper, i.e., all 551 YNyn0,
#   "secondary": the secondary voltage, an extension, i.e., 298 YNd11.
function add_transformers(data, rule)
    data = deepcopy(data)
    data["xfmr"] = Dict{String, Any}()
    for (nb, branch) in data["branch"]
        f_kv = data["bus"]["$(branch["f_bus"])"]["base_kv"]
        t_kv = data["bus"]["$(branch["t_bus"])"]["base_kv"]
        f_kv == t_kv && continue

        v_rule = rule == "paper" ? max(f_kv, t_kv) : min(f_kv, t_kv)
        star   = v_rule >= 30.0

        data["xfmr"][nb] = Dict{String, Any}(
            "index"     => parse(Int, nb),
            "f_bus"     => branch["f_bus"],
            "t_bus"     => branch["t_bus"],
            "xsc"       => branch["br_x"],
            "gsh"       => 0.0,
            "r1"        => branch["br_r"] / 2,
            "r2"        => branch["br_r"] / 2,
            "vg"        => star ? "Yy0" : "Yd11",
            "gnd1"      => 1,
            "gnd2"      => star ? 1 : 0,
            "re1"       => 0.0,
            "xe1"       => 0.0,
            "re2"       => 0.0,
            "xe2"       => 0.0,
            "rateA"     => branch["rate_a"] * data["baseMVA"]  # replicate divides by baseMVA
        )
        delete!(data["branch"], nb)
    end
    return data
end

# transformer ratings, change j): a rating of at least 120 % of the fundamental
# winding current, taken from the same fundamental power flow on the transformer
# model that the hosting capacity solve runs, so that no transformer starts out
# overloaded. Returns the transformers whose rating is raised.
function raise_transformer_ratings!(rdata)
    hd1 = HPM.replicate(deepcopy(rdata), H=[1])
    HPM.update_hdata_with_fundamental_hpf_results!(hd1, dHHC_SOC, solver_nlp)
    raised = String[]
    for (x, xf) in hd1["nw"]["1"]["xfmr"]
        cm = max(xf["ctm_fr"], xf["ctm_to"])
        1.2 * cm > xf["c_rating"] || continue
        # replicate sets c_rating = rateA / baseMVA / vmin
        vmin = min(rdata["bus"]["$(xf["f_bus"])"]["vmin"], rdata["bus"]["$(xf["t_bus"])"]["vmin"])
        rdata["xfmr"][x]["rateA"] = 1.2 * cm * vmin * rdata["baseMVA"]
        push!(raised, x)
    end
    return sort(raised, by = x -> parse(Int, x))
end

# paper set-up, see the header: the model of the code used for the paper, i.e.,
# global harmonic angles, the generator admittance -j / xsc at every harmonic
# (difference 3) and the bus shunts at their fundamental value (difference 9)
function apply_paper_setup!(hdata)
    hdata["angle_reference"] = "global"
    fund = hdata["nw"]["1"]
    for (nw, ntw) in hdata["nw"]
        nw == "1" && continue
        for gen in values(ntw["gen"])
            xsc = get(gen, "xsc", 0.0)
            xsc > 0.0 || continue
            gen["gsc"], gen["bsc"] = 0.0, -1.0 / xsc
        end
        for (ns, shunt) in get(ntw, "shunt", Dict{String,Any}())
            shunt["gs"] = fund["shunt"][ns]["gs"]
            shunt["bs"] = fund["shunt"][ns]["bs"]
        end
    end
    return hdata
end

# harmonic set
H = collect(1:hmax)

# solve the second-order cone harmonic hosting capacity problem per principle
## hosting capacity lower bound Ξ: the sum of the unit current magnitudes over
## all units and all harmonics except the fundamental
function hosting_capacity(result)
    return sum(load["cmd"] for (nw, ntw) in result["solution"]["nw"] if nw ≠ "1"
                           for load in values(ntw["load"]))
end

mkpath(joinpath(@__DIR__, "output"))

tables = Dict{String, Vector{Any}}()
for rule in rules
    rdata = add_transformers(data, rule)
    raised = raise_transformer_ratings!(rdata)
    isempty(raised) ||
        println("transformer ratings raised to 120 % of the fundamental current: ",
                join(raised, ", "))
    nyd   = count(x -> x["vg"] == "Yd11", values(rdata["xfmr"]))
    println("vector group rule $rule: $(length(rdata["xfmr"])) transformers, $nyd YNd11")

    csv = joinpath(@__DIR__, "output", "rte1888_instance_$(instance)_$(rule)_h$(hmax)" *
                                       (paper_setup ? "_paper_setup" : "") * ".csv")
    open(csv, "w") do io
        println(io, "principle,status,objective,hosting_capacity_pu,time_s")
    end

    table = tables[rule] = []
    for principle in principles
        rdata["principle"] = principle

        hdata = HPM.replicate(rdata, H=H)
        hdata["ks_cmdmax"] = "impedance"
        paper_setup && apply_paper_setup!(hdata)

        # instance (i): only the individual harmonic voltage limits (49). The
        # thd, rms voltage and rms current limits are not built at all.
        if instance == "i"
            hdata["hhc_limits"] = Dict("voltage_rms" => false,
                                       "voltage_thd" => false,
                                       "current_rms" => false)
        end

        time = @elapsed result = HPM.solve_hhc(hdata, dHHC_SOC, solver_soc(principle), solver_nlp)

        status = result["termination_status"]
        ok     = status in (PMs.OPTIMAL, PMs.ALMOST_OPTIMAL, PMs.LOCALLY_SOLVED)
        push!(table, (  principle   = principle,
                        status      = string(status),
                        objective   = ok ? result["objective"] : NaN,
                        capacity    = ok ? hosting_capacity(result) : NaN,
                        time        = time))

        # write each row as soon as its principle is solved
        row = last(table)
        open(csv, "a") do io
            println(io, "$(row.principle),$(row.status),$(row.objective),$(row.capacity),$(row.time)")
        end
        @printf("%-10s %-30s %-16s %12.2f %12.2f %12.1f\n", rule, row.principle,
                row.status, row.objective, row.capacity, row.time)
    end
end

# print the published values next to those of each rule (the rows are already
# in output/), objective / Ξ [pu] / time, in s for instance (i) and h for (ii)
published = Dict(
    ("i",  "absolute equality")            => (13.07,  13.07,  307.5),
    ("i",  "maximum efficiency")           => (630.02, 630.02, 142.7),
    ("i",  "maximin")                      => (0.04,   305.91, 101.07),
    ("i",  "Kalai-Smorodinsky bargaining") => (0.31,   24.61,  131.9),
    ("ii", "absolute equality")            => (3.59,   3.59,   85.3),
    ("ii", "maximum efficiency")           => (575.70, 575.70, 4.6))
cell(v) = @sprintf("%8.2f /%8.2f /%8.1f", v...)
println()
println("RTE 1888-bus, instance ($instance), harmonics 2 to $hmax, $soc_solver",
        paper_setup ? ", paper set-up" : "")
println("objective / Ξ [pu] / time [s], published values for H = {2, ..., 50}")
@printf("%-30s %-28s", "fairness principle", "published")
for rule in rules; @printf(" %-28s", "rule $rule"); end
println()
for principle in principles
    pub = get(published, (instance, principle), (NaN, NaN, NaN))
    @printf("%-30s %-28s", principle, cell(pub))
    for rule in rules
        i = findfirst(row -> row.principle == principle, tables[rule])
        row = tables[rule][i]
        @printf(" %-28s", cell((row.objective, row.capacity, row.time)))
    end
    println()
end
