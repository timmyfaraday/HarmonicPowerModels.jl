################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Paper set-up switch. HPM_PAPER_SETUP=true reproduces the set-up of the       #
# paper, the default is the current model. They differ in two points:          #
# a) Grid impedance. The data file holds the short-circuit impedance of the    #
#    grid on branch 0-1 (Ssc = 2.1 GVA, X/R = 20). The paper places the ideal  #
#    slack at bus 1, so the paper set-up sets that branch to r = x = 1e-6 pu.  #
# b) Magnetising current base. Up to v0.2 the magnetising current was put in   #
#    per unit with baseMVA * 10e6 / Vbase, 10 sqrt(3) times the phase base     #
#    current, so it was about 17 times too small. The paper used that base,    #
#    the paper set-up keeps it (xfmr_magn["legacy_current_base"]).             #
#                                                                              #
# Changes to the input data, in both set-ups:                                  #
# - The case has no zero-sequence data, so zero_sequence_fallback keeps the    #
#   positive-sequence line and generator data at the triplen harmonics, as     #
#   in the paper.                                                              #
# - The script reads the data with HarmonicPowerModels' parse_file, which      #
#   maps bus_type 4 to a clean bus: the fundamental reference (V = 1 pu at     #
#   angle 0) that is an ideal ground (V = 0) at every harmonic. PowerModels'   #
#   own parse_file, used before, took that bus as inactive.                    #
# - The core-loss conductance gsh of the data file is in pu since v0.3.0. It   #
#   held percent values before, i.e., about 9 MW of core loss.                 #
#                                                                              #
# Results (12 December 2026), with magnetisation, all solves LOCALLY_SOLVED:   #
#                      paper set-up          default        paper (Table VIII) #
#   |U1| buses 2-3     0.979 / -34.86        0.969 / -36.71   0.979 / -34.86   #
#   |U1| buses 6-8     0.980 / -65.07        0.970 / -66.92   0.979 / -65.07   #
#   THD every bus      0.000 %               0.001 % or less  about 1e-7       #
#   slack current *    0.64351 - j0.16929    0.64460 - j0.18652                #
#   * without magnetisation, the paper gives 0.64354 + j0.16839 for the        #
#     power, i.e., the conjugate at 1 pu.                                      #
# The magnetising currents of the paper set-up match Table VI within a few     #
# percent at every harmonic, e.g., 4.72e-5 at h = 1 for transformer 1. The     #
# default gives about 17 times these values, i.e., 10 sqrt(3), as intended,    #
# e.g., 8.04e-4 for transformer 1 at h = 1.                                    #
#                                                                              #
# Known differences with the paper that are left as they are:                  #
# - Transformer 3 at h = 1: 1.78e-6 against 1.8e-5 in Table VI, while its      #
#   other harmonics match, so the paper most likely has a typo.                #
# - The fundamental reactive power of the active filter is 4 (without          #
#   magnetisation) to 145 (with) times that of Table VII, with the same sign   #
#   and zero active power. The objective only minimises the THD at bus 6, so   #
#   the fundamental reactive power of the filter is not determined by the      #
#   optimisation, and Ipopt returns any of the equally optimal values.         #
#                                                                              #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.3.0 - paper set-up switch, results printed                                #
################################################################################

"""
Example considering optimal harmonic power flow for an industrial power system
taken from:
>   Harmonic Optimal Power Flow with Transformer Excitation by F. Geth and T. 
    Van Acker, pg. 7, § IV.B.
Please note that the current implementation is no longer exactly corresponding 
to the one presented in the paper.
- short-circuit impedance of the inf. grid added in the data (removed by the
  paper set-up, see the header)
- ihd and thd limits relative to standard, rather than hard coded
"""

# load pkgs
using HarmonicPowerModels, PowerModels
using Dierckx
using Ipopt
using Printf

# pkg cte
const PMs = PowerModels
const HPM = HarmonicPowerModels

# set the solver
solver = Ipopt.Optimizer

# read-in data
path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hopf.m")
data = HPM.parse_file(path)    # maps bus_type 4 to a clean bus, see the header
data["zero_sequence_fallback"] = true    # no zero-sequence data, see the header

# paper set-up switch, see the header
paper_setup = parse(Bool, get(ENV, "HPM_PAPER_SETUP", "false"))
if paper_setup
    data["branch"]["1"]["br_r"] = 1e-6  # a) ideal slack at bus 1, as in the paper
    data["branch"]["1"]["br_x"] = 1e-6
end

# define the set of considered harmonics
H = [1, 3, 5, 7, 9, 13]

# build xfmr magnetization data
B⁺  = [0.144, 0.200, 0.260, 0.328, 0.400, 0.504, 0.600, 0.695, 1.528, 1.716, 1.776, 1.816, 1.828, 1.832, 1.845, 1.856, 1.860]
H⁺  = [3.000, 4.000, 5.000, 6.000, 7.000, 8.000, 9.000, 10.00, 20.00, 30.00, 40.00, 50.00, 60.00, 70.00, 80.00, 90.00, 100.0]
Bᵗ  = vcat(reverse(-B⁺),0.0,B⁺)
Hᵗ  = vcat(reverse(-H⁺),0.0,H⁺) 
BH_powercore_h100_23 = Dierckx.Spline1D(Bᵗ, Hᵗ; k=3, bc="nearest")
magn = Dict("Hᴱ"    => [1, 5], 
            "Hᴵ"    => [1, 3, 5, 7, 9, 13],
            "Emax"  => 1.1,
            "IDH"   => [1.0, 0.06],
            "pcs"   => [21, 11],
            "xfmr"  => Dict(1 => Dict(  "l"     => 11.4,
                                        "A"     => 0.5,
                                        "N"     => 500,
                                        "BH"    => BH_powercore_h100_23,
                                        "Vbase" => 150000),
                            2 => Dict(  "l"     => 8.0,
                                        "A"     => 0.2,
                                        "N"     => 300,
                                        "BH"    => BH_powercore_h100_23,
                                        "Vbase" => 36000),
                            3 => Dict(  "l"     => 3.1,
                                        "A"     => 0.07,
                                        "N"     => 240,
                                        "BH"    => BH_powercore_h100_23,
                                        "Vbase" => 10000),
                            4 => Dict(  "l"     => 1.0,
                                        "A"     => 0.001,
                                        "N"     => 240,
                                        "BH"    => BH_powercore_h100_23,
                                        "Vbase" => 690)
                            ),
            "legacy_current_base" => paper_setup   # b) see the header
            )

# solve HOPF problem w/o xfmr magnitization
hdata_wo = HPM.replicate(data, H=H, bus_id=6)
results_wo = HPM.solve_hopf(hdata_wo, PMs.IVRPowerModel, solver)

# solve HOPF problem w. xfmr magnitization
hdata_w = HPM.replicate(data, H=H, xfmr_magn=magn, bus_id=6)
results_w = HPM.solve_hopf(hdata_w, PMs.IVRPowerModel, solver)

# RESULTS ######################################################################
println("set-up: ", paper_setup ? "paper" : "current model")
for (case, res) in (("without magnetisation", results_wo), ("with magnetisation", results_w))
    sol = res["solution"]["nw"]
    println("\n", case, ": ", res["termination_status"], ", objective ", res["objective"])

    # bus voltages at the fundamental (Table VIII) and the voltage THD
    println("bus   |U1| [pu]   angle [deg]   THD [%]")
    for b in sort(parse.(Int, collect(keys(sol["1"]["bus"]))))
        v(h)  = sol["$h"]["bus"]["$b"]["vr"] + im * sol["$h"]["bus"]["$b"]["vi"]
        thd   = sqrt(sum(abs2(v(h)) for h in H if h ≠ 1)) / abs(v(1))
        @printf("%3d   %9.6f   %11.2f   %7.3f\n", b, abs(v(1)), rad2deg(angle(v(1))), 100thd)
    end

    # slack generator current at the fundamental
    g = sol["1"]["gen"]["1"]
    @printf("slack current at h = 1: %.6f %+.6fj\n", g["crg"], g["cig"])

    # magnetising current per transformer and harmonic (Table VI)
    if res === results_w
        println("xfmr  |Im| at h = ", join(H, ", "))
        for x in sort(parse.(Int, collect(keys(sol["1"]["xfmr"]))))
            im_h = [hypot(sol["$h"]["xfmr"]["$x"]["cmrx"], sol["$h"]["xfmr"]["$x"]["cmix"]) for h in H]
            println(x, "     ", join([@sprintf("%.3e", i) for i in im_h], "  "))
        end
    end
end
