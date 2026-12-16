################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Harmonic power flow of the two-bus example of: Harmonic Optimal Power Flow   #
# with Transformer Excitation, F. Geth and T. Van Acker, p. 7, § IV.A.         #
#                                                                              #
# Paper results: this script runs the model of v0.4.0. The paper's own set-up #
# and results are reproduced by examples/hopf_pscc at tag v0.3.0.              #
#                                                                              #
# Changes to the input data:                                                   #
# - The case has no zero-sequence data, so the positive-sequence line and      #
#   generator data stand in at the triplen harmonic, as in the paper, see      #
#   `zero_sequence_standins!` in examples/common.jl.                           #
# Bus type 4 is the clean bus: the fundamental reference that is an ideal      #
# source of zero voltage at every harmonic.                                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.4.0 - on the v0.4.0 data and solution layout                              #
################################################################################

using HarmonicPowerModels
using Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

solver = HarmonicPowerModels.JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)

# data: the harmonics 1 and 3
H    = [1, 3]
case = zero_sequence_standins!(read_case(joinpath(@__DIR__, "data", "two_bus_example_hpf.m")))
data = harmonic_data(case; harmonics = H)

# the harmonic power flow
result = solve_hpf(data, solver)
println("harmonic power flow: ", result["termination_status"])

# RESULTS ######################################################################
h = orders(data)
v(n, i) = phasor(nw_solution(result, n)["node"]["$i"], "v")
nodes   = sort(parse.(Int, collect(keys(nw_solution(result, 1)["node"]))))

println("\nnode  h   |U| [pu]   ∠U [deg]   RMS [pu]   THD [%]")
for i in nodes
    rms = sqrt(sum(abs2(v(n, i)) for n in nw_ids(data)))
    thd = sqrt(sum(abs2(v(n, i)) for n in nw_ids(data) if h[n] != 1)) / abs(v(1, i))
    for n in nw_ids(data)
        @printf("%4d %2d  %9.3f  %9.3f", i, h[n], abs(v(n, i)), rad2deg(angle(v(n, i))))
        h[n] == 1 ? @printf("  %9.3f  %8.3f\n", rms, 100thd) : println()
    end
end

println("\nunit  type              h   P [pu]   Q [pu]   |I| [pu]")
for n in nw_ids(data), (u, s) in sort(collect(nw_solution(result, n)["unit"]); by = first)
    @printf("%4s  %-16s %2d  %7.3f  %7.3f  %8.3f\n", u, s["type"], h[n], s["p_unit"], s["q_unit"],
            abs(phasor(s, "i_unit")))
end

println("\nedge  h   P_fr [pu]  Q_fr [pu]  |I_fr| [pu]  P_loss [pu]")
for n in nw_ids(data), (e, s) in sort(collect(nw_solution(result, n)["edge"]); by = first)
    fr, to = s["terminal"]["1"], s["terminal"]["2"]
    @printf("%4s %2d  %9.3f  %9.3f  %11.3f  %11.3f\n", e, h[n], fr["p_term"], fr["q_term"],
            abs(phasor(fr, "i_term")), fr["p_term"] + to["p_term"])
end
