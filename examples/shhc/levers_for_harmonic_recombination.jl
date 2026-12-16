################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Stochastic harmonic hosting capacity (shhc paper), § IV-B: levers for        #
# harmonic recombination, Fig. fig:populations. N = 21 harmonic units on two   #
# networks, the purely inductive IEEE 30-bus system and the same with all      #
# 33 kV lines as underground cables (cables at mv), for three converter        #
# populations: all diode bridges, all thyristor bridges (firing delay sampled  #
# per unit) and a mix of both, alternating over the units (11 diode, 10        #
# thyristor). Per network and population, the total hosting capacity of the    #
# reduced hosting capacity, eq. (reduced_hosting), under three aggregation     #
# rules: arithmetic summation, the mean angle and the exact 95 % quantile,     #
# and the equivalent summation exponent of the 95 % quantile per harmonic,     #
# against the indicative exponents of IEC 61000-3-6 (1.4 below the 10th, 2.0   #
# above).                                                                      #
#                                                                              #
# Output: the table, also in output/levers.csv.                                #
# Paper results: examples/shhc at tag v0.3.0.                                  #
#                                                                              #
# Changes to the input data: data/ieee30_inductive.m and                       #
# data/ieee30_inductive_cables_mv.m are data/30bus_network_shhc_pv.m without   #
# line charging, and the latter with the 33 kV lines as cables, see their      #
# headers. Each has its own operating point, an optimal power flow with the    #
# buses in [0.94, 1.05] pu and the reactive limits of every generator lifted,  #
# see `operating_point`.                                                       #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - one self-contained script per subsection                            #
################################################################################

using HarmonicPowerModels
using Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)

H     = [1, 5, 7, 11, 13, 17, 19, 23, 25]
N     = 21
TYPES = converter_angles(joinpath(@__DIR__, "data", "converter_angles.toml"); harmonics = H[2:end])

NETWORKS    = [("base", "ieee30_inductive.m"), ("cables at mv", "ieee30_inductive_cables_mv.m")]
POPULATIONS = ["diode", "thyristor", "mix"]

"the converter type of every unit: all diode, all thyristor, or alternating from diode"
population(units, pop) = Dict(u => TYPES[pop == "mix" ? (iseven(i) ? "thyristor" : "diode") : pop]
                              for (i, u) in enumerate(units))

iec_alpha(h) = h < 10 ? 1.4 : 2.0

rows = Any[]
for (name, file) in NETWORKS
    case = read_case(joinpath(@__DIR__, "data", file))
    st   = (; source_study(case, N; harmonics = H)..., fp = operating_point(case, ipopt; vmin = 0.94, lift_q = :all))
    for pop in POPULATIONS
        r = reduced_hosting(st, population(st.units, pop))
        push!(rows, (name, pop, [sum(r[h][k] for h in H[2:end]) for k in (:arith, :det, :q95)],
                     [r[h][:q95_alpha] for h in H[2:end]]))
    end
end

# RESULTS ######################################################################
println("total hosting capacity Σ_h I_h [pu] and the equivalent summation exponent of the 95 % quantile")
@printf("%-13s %-10s %11s %11s %11s  %s\n", "network", "population", "arithmetic", "mean angle", "95 %",
        join((@sprintf("α%-5d", h) for h in H[2:end]), " "))
for (name, pop, tot, α) in rows
    @printf("%-13s %-10s %11.4e %11.4e %11.4e  %s\n", name, pop, tot..., join((@sprintf("%-6.2f", a) for a in α), " "))
end
@printf("%-13s %-10s %35s  %s\n", "IEC 61000-3-6", "", "", join((@sprintf("%-6.2f", iec_alpha(h)) for h in H[2:end]), " "))

output = mkpath(joinpath(@__DIR__, "output"))
open(joinpath(output, "levers.csv"), "w") do io
    println(io, join(["network", "population", "arith", "det", "q95", ["alpha$h" for h in H[2:end]]...], ","))
    for (name, pop, tot, α) in rows
        println(io, join([name, pop, (@sprintf("%.6e", t) for t in tot)..., α...], ","))
    end
end
