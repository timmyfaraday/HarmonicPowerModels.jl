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
# The paper solves the second-order cone model with Gurobi v11.0.3. Gurobi     #
# needs a licence. Set HPM_SOC_SOLVER=clarabel to use Clarabel instead, which  #
# is open source but much slower on this case.                                 #
#                                                                              #
# Set HPM_RTE_HMAX to a small number, e.g., 7, for a quick check of the set-up.#
#                                                                              #
# Data: pglib_opf_case1888_rte (PGLib-OPF v23.07), C. Josz, S. Fliscounakis,   #
# J. Maeght and P. Panciatici, licensed under CC BY 4.0, see data/.            #
################################################################################
# Differences from the published results                                       #
#                                                                              #
# Instance (i), H = {2, ..., 50}, objective / Ξ [pu] / time [s]:               #
#   fairness crit.   paper (Gurobi)             this script (Clarabel)         #
#   abs. eq.         13.07 / 13.07 / 307.5      11.96 / 11.96 / 3132.6         #
#   max. eff.        630.02 / 630.02 / 142.7    462.53 / 462.53 / 2416.5       #
#   maximin          0.04 / 305.91 / 101.07     0.03 / 276.64 / 2813.5 (*)     #
#   KS barg.         0.31 / 24.61 / 131.9       pending                        #
#   (*) Clarabel reported ALMOST_OPTIMAL.                                      #
#                                                                              #
# The known differences with the code used for the paper are listed below.     #
# Their individual contributions at H = {2, ..., 50} were not separated,       #
# except where a number is given.                                              #
#                                                                              #
# 1) Vector groups. The paper assigns YNyn0 when the primary voltage is at     #
#    least 30 kV and YNd11 otherwise, which on this case gives YNyn0 for all   #
#    551 transformers. This script deliberately uses the secondary voltage     #
#    instead, as more realistic, which gives 298 YNd11 transformers.           #
# 2) Lossless delta windings in the zero sequence. Of the YNd11 of item 1,     #
#    248 are derived from branches with br_r = 0. A delta winding with zero    #
#    resistance got no zero sequence equation, so its internal voltage, and    #
#    through the core the zero sequence voltages of the grid, were free, and   #
#    the solver chose them to its advantage. The model now holds that          #
#    internal voltage at zero, i.e., an ideal zero sequence short (v0.3.0),    #
#    so these transformers are only modelled correctly since then. For         #
#    H = {2, ..., 7} with Clarabel, the correction lowers Ξ from 5.18 to 4.45  #
#    (abs. eq.), from 136.64 to 87.33 (max. eff.) and from 73.44 to 45.77      #
#    (maximin). The paper itself had no delta windings on this case.           #
# 3) Generators. The paper does not state a harmonic generator model. The code #
#    used for the paper set the harmonic admittance to                         #
#    g = sqrt(1 + xr^2) / (Snom sqrt(h)) and b = sqrt(1 + 1/xr^2) / (Snom h),  #
#    with xr the reactance to resistance ratio. This script uses the           #
#    subtransient impedance j x h with x = 1 / Snom on the system base.        #
# 4) Kalai-Smorodinsky bargaining. The maximum current of each unit is now the #
#    exact single-unit maximum over the ihd limits of all buses, rather than   #
#    the limit at the unit's own bus, which was an upper bound.                #
# 5) Harmonic angle reference. Since the paper, harmonic angles are by default #
#    relative to each unit's own fundamental voltage (local reference), rather #
#    than to the reference bus (global reference, used in the paper).          #
# 6) Solver. The values above were computed with Clarabel, which explains the  #
#    longer computation times. With Gurobi this case needs Presolve = 0, and   #
#    Gurobi then returned points with equality residuals up to 5e-4.           #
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
soc_solver  = lowercase(get(ENV, "HPM_SOC_SOLVER", "gurobi"))   # "gurobi" or "clarabel"
hmax        = parse(Int, get(ENV, "HPM_RTE_HMAX", "50"))    # highest harmonic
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
if soc_solver == "gurobi"
    using Gurobi
    solver_soc = JuMP.optimizer_with_attributes(Gurobi.Optimizer,
                                                "BarConvTol" => 1e-4,
                                                "Presolve" => 0,    # presolve stalls the barrier on this case
                                                "OutputFlag" => 0)
elseif soc_solver == "clarabel"
    using Clarabel
    solver_soc = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
else
    error("HPM_SOC_SOLVER must be gurobi or clarabel, got $soc_solver.")
end

# read-in data
path = joinpath(@__DIR__, "data", "case1888_rte.m")
data = PMs.parse_file(path)

## bus: IEC 61000-3-6:2008 limits and a [0.9, 1.1] pu voltage band
for bus in values(data["bus"])
    bus["standard"]     = "IEC61000-3-6:2008"
    bus["ref_angle"]    = 0.0
    bus["vmax"]         = 1.1
    bus["vmin"]         = 0.9
end

## branch: no tap ratio or phase shift
for branch in values(data["branch"])
    branch["tap"]       = 1.0
    branch["shift"]     = 0.0
end

## gen: switch on all generators, allow them to go down to zero output
for gen in values(data["gen"])
    gen["gen_status"]   = 1
    gen["pmin"]         = 0.0
    gen_bus = data["bus"]["$(gen["gen_bus"])"]
    gen_bus["bus_type"] == 1 && (gen_bus["bus_type"] = 2)   # keep the slack bus
end

# fundamental operating point: a current-voltage optimal power flow gives a
# feasible operating point, which is then fixed as the generator set-points
result_opf = PMs.solve_opf_iv(data, PMs.IVRPowerModel, solver_nlp)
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

    # subtransient reactance: 1 pu on the machine base (empirical value,
    # Heuck, Dettmann and Schulz / Oswald and Oeding), i.e., Sbase / Snom on
    # the system base. At harmonic h it is scaled to h * xsc by replicate.
    snom = hypot(gen["pmax"], gen["qmax"])
    gen["rsc"]  = 0.0
    gen["xsc"]  = snom > 0.0 ? 1.0 / snom : 0.0
end

# transformers: every branch between two voltage levels becomes a transformer.
# The source file does not give the vector group, so a YNyn0 is assumed when the
# secondary voltage is at least 30 kV and a YNd11 otherwise, i.e., 298 YNd11.
# The paper uses the primary voltage instead, see the differences from the
# published results above.
data["xfmr"] = Dict{String, Any}()
for (nb, branch) in data["branch"]
    f_kv = data["bus"]["$(branch["f_bus"])"]["base_kv"]
    t_kv = data["bus"]["$(branch["t_bus"])"]["base_kv"]
    f_kv == t_kv && continue

    secondary_star = min(f_kv, t_kv) >= 30.0

    data["xfmr"][nb] = Dict{String, Any}(
        "index"     => parse(Int, nb),
        "f_bus"     => branch["f_bus"],
        "t_bus"     => branch["t_bus"],
        "xsc"       => branch["br_x"],
        "gsh"       => 0.0,
        "r1"        => branch["br_r"] / 2,
        "r2"        => branch["br_r"] / 2,
        "vg"        => secondary_star ? "Yy0" : "Yd11",
        "gnd1"      => 1,
        "gnd2"      => secondary_star ? 1 : 0,
        "re1"       => 0.0,
        "xe1"       => 0.0,
        "re2"       => 0.0,
        "xe2"       => 0.0,
        "rateA"     => branch["rate_a"] * data["baseMVA"]  # replicate divides by baseMVA
    )
    delete!(data["branch"], nb)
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
csv = joinpath(@__DIR__, "output", "rte1888_instance_$(instance)_h$(hmax).csv")
open(csv, "w") do io
    println(io, "principle,status,objective,hosting_capacity_pu,time_s")
end

table = []
for principle in principles
    data["principle"] = principle

    hdata = HPM.replicate(data, H=H)
    hdata["ks_cmdmax"] = "impedance"

    # instance (i): relax the thd and rms limits so only the ihd limits bind
    if instance == "i"
        for bus in values(hdata["nw"]["1"]["bus"])
            bus["thdmax"]   = 1e3
            bus["vmaxrms"]  = 1e3
        end
        for branch in values(hdata["nw"]["1"]["branch"])
            branch["c_rating"] = 1e3
        end
    end

    time = @elapsed result = HPM.solve_hhc(hdata, dHHC_SOC, solver_soc, solver_nlp)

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
    @printf("%-30s %-16s %12.2f %12.2f %12.1f\n", row.principle, row.status, row.objective, row.capacity, row.time)
end

# print the table (the rows are already in output/)
println()
println("RTE 1888-bus, instance ($instance), harmonics 2 to $hmax, $soc_solver")
@printf("%-30s %-16s %12s %12s %12s\n", "fairness principle", "status", "objective", "Ξ [pu]", "time [s]")
for row in table
    @printf("%-30s %-16s %12.2f %12.2f %12.1f\n", row.principle, row.status, row.objective, row.capacity, row.time)
end

