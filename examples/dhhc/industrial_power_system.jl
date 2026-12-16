################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Deterministic harmonic hosting capacity of the industrial network of: Exact  #
# Lower Bound for Equitable Harmonic Hosting Capacity (dhhc paper), § III-A:   #
# a section of a real-world industrial phase-balanced power system across      #
# five voltage levels, with four transformers, three cables and four harmonic  #
# units, at the harmonics 3, 5 and 7, under the four fairness principles.      #
#                                                                              #
# Paper results: this script runs the model of v0.4.0, in which the            #
# fundamental is solved first and enters the hosting capacity as data. The     #
# paper's own set-up (the joint non-linear and second-order cone models, the   #
# global angle reference, the isolated Kalai-Smorodinsky maxima) and Tables    #
# III and IV are reproduced by examples/dhhc at tag v0.3.0.                    #
#                                                                              #
# HPM_ANGLE_REFERENCE=global decides the angle of every source relative to the #
# reference bus, as in the paper; the default decides it relative to the       #
# source's own fundamental voltage.                                            #
#                                                                              #
# Changes to the input data:                                                   #
# - The case has no zero-sequence data for its lines and generators, so their  #
#   positive-sequence data stand in at h = 3, as in the paper, see             #
#   `zero_sequence_standins!` in examples/common.jl.                           #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.4.0 - the fixed-fundamental model of v0.4.0, typed principles, the paper  #
#          set-up left to v0.3.0                                               #
################################################################################

using HarmonicPowerModels
using Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

solver = HarmonicPowerModels.JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)

H    = [1, 3, 5, 7]
case = zero_sequence_standins!(read_case(joinpath(@__DIR__, "data", "industrial_network_hhc.m")))
data = harmonic_data(case; harmonics = H)

angle_reference = get(ENV, "HPM_ANGLE_REFERENCE", "local") == "global" ? GlobalAngle() : LocalAngle()

# the fundamental first, then the hosting capacity at the harmonics around it
fp = fundamental_point(data, solver)
principles = (AbsoluteEquality(), MaximumEfficiency(), Maximin(), KalaiSmorodinsky())
results    = [(p, solve_hhc(data, solver, fp; principle = p, angle_reference)) for p in principles]

# RESULTS ######################################################################
println("angle reference: ", nameof(typeof(angle_reference)))
println("\nprinciple            status                objective   solve time [s]")
for (p, res) in results
    @printf("%-20s %-20s %10.6f   %8.3f\n", nameof(typeof(p)), res["termination_status"],
            res["objective"], res["solve_time"])
end

for (p, res) in results
    println("\n", nameof(typeof(p)), ": the current of every harmonic source")
    println("unit   h   |I| [pu]     ∠I [deg]")
    for sol in sort(collect(values(res["solution"]["nw"])); by = s -> s["h"])
        for (u, s) in sort(collect(sol["unit"]); by = x -> parse(Int, first(x)))
            s["type"] == "HarmonicSource" || continue
            i = phasor(s, "i_unit")
            # a zero current has no angle
            ang = abs(i) > 1e-9 ? @sprintf("%8.2f", rad2deg(angle(i))) : "       -"
            @printf("%4s  %2d   %.7f   %s\n", u, sol["h"], abs(i), ang)
        end
    end
end
