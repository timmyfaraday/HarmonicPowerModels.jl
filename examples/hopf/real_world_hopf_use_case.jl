################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Harmonic optimal power flow of the industrial network of: Harmonic Optimal   #
# Power Flow with Transformer Excitation, F. Geth and T. Van Acker, p. 7,      #
# § IV.B. The active filter at bus 6 minimizes the voltage distortion there,   #
# without and with the magnetising current of the four transformers.          #
#                                                                              #
# Paper results: this script runs the model of v0.4.0. The paper's own set-up #
# (ideal slack at bus 1, the legacy magnetising current base) and results are  #
# reproduced by examples/hopf_pscc at tag v0.3.0.                              #
#                                                                              #
# Magnetising current. By default a core draws a fixed admittance, its         #
# susceptance at the fundamental over `h` at harmonic `h`, from its core data. #
# HPM_MAGNETISING=voltage_dependent uses the voltage-dependent model instead:  #
# the exact Fourier series of the current through the B-H curve, excited by    #
# the voltage at the orders 1 and 5. The B-H curve keeps its last slope past   #
# its points.                                                                  #
#                                                                              #
# Changes to the input data:                                                   #
# - The case has no zero-sequence data, so the positive-sequence line and      #
#   generator data stand in at the triplen harmonics, as in the paper, see     #
#   `zero_sequence_standins!` in examples/common.jl.                           #
# - The core of transformer 4 (690 V, 240 turns) has a cross section of        #
#   0.005 m², not the 0.001 m² of the paper: with 0.001 m² its flux density    #
#   reaches 7.5 T at 1 pu, far past the end of its B-H curve (1.86 T), with    #
#   0.005 m² it is 1.5 T, as for the other three cores.                        #
# - The core-loss conductance gsh of the data file is in pu (it held percent   #
#   values before v0.3.0).                                                     #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.3.0 - paper set-up switch, results printed                                #
# v0.4.0 - on the v0.4.0 data, the transformer excitation as data, the paper   #
#          set-up left to v0.3.0, corrected core of transformer 4              #
################################################################################

using HarmonicPowerModels
using Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

solver = HarmonicPowerModels.JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)

H    = [1, 3, 5, 7, 9, 13]
case = zero_sequence_standins!(read_case(joinpath(@__DIR__, "data", "industrial_network_hopf.m")))
nbr  = length(case["branch"])            # the xfmr rows follow the branch rows

# the B-H curve of the cores, symmetric through the origin
B⁺ = [0.144, 0.200, 0.260, 0.328, 0.400, 0.504, 0.600, 0.695, 1.528, 1.716, 1.776, 1.816, 1.828, 1.832, 1.845, 1.856, 1.860]
H⁺ = [3.000, 4.000, 5.000, 6.000, 7.000, 8.000, 9.000, 10.00, 20.00, 30.00, 40.00, 50.00, 60.00, 70.00, 80.00, 90.00, 100.0]
powercore = BHCurve(vcat(-reverse(B⁺), 0.0, B⁺), vcat(-reverse(H⁺), 0.0, H⁺))

cores = [TransformerExcitation(; transformer = nbr + 1, bh = powercore, l_core = 11.4, a_core = 0.5,   n_turns = 500),
         TransformerExcitation(; transformer = nbr + 2, bh = powercore, l_core = 8.0,  a_core = 0.2,   n_turns = 300),
         TransformerExcitation(; transformer = nbr + 3, bh = powercore, l_core = 3.1,  a_core = 0.07,  n_turns = 240),
         TransformerExcitation(; transformer = nbr + 4, bh = powercore, l_core = 1.0,  a_core = 0.005, n_turns = 240)]  # 0.001 in the paper, see the header

magnetising = get(ENV, "HPM_MAGNETISING", "fixed") == "voltage_dependent" ?
              VoltageDependentMagnetising([1, 5]) : FixedMagnetising()

data_wo = harmonic_data(case; harmonics = H)
data_w  = harmonic_data(case; harmonics = H, excitations = cores, magnetising)

objective = VoltageDistortion([6])
results   = [("without magnetisation", data_wo, solve_hopf(data_wo, solver; objective)),
             ("with magnetisation, $(nameof(typeof(magnetising)))", data_w, solve_hopf(data_w, solver; objective))]

# RESULTS ######################################################################
for (name, data, res) in results
    h = orders(data)
    println("\n", name, ": ", res["termination_status"], ", objective ", res["objective"])
    v(n, i) = phasor(nw_solution(res, n)["node"]["$i"], "v")
    println("node   |U1| [pu]   ∠U1 [deg]   THD [%]")
    for i in sort(parse.(Int, collect(keys(nw_solution(res, 1)["node"]))))
        thd = sqrt(sum(abs2(v(n, i)) for n in nw_ids(data) if h[n] != 1)) / abs(v(1, i))
        @printf("%4d   %9.6f   %9.2f   %7.3f\n", i, abs(v(1, i)), rad2deg(angle(v(1, i))), 100thd)
    end
    for (u, s) in sort(collect(nw_solution(res, 1)["unit"]); by = first)
        s["type"] in ("Generator", "IdealSource") || continue
        @printf("%s %s at h = 1: %.6f %+.6fj pu\n", s["type"], u, s["i_unit_real"], s["i_unit_imag"])
    end
end
