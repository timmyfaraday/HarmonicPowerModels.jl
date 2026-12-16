################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Robust harmonic hosting capacity (rhhc paper), harmonics with uncertain      #
# current angles: the choice of the risk factor, Fig. fig:risk_factor. On the  #
# nominal purely inductive IEEE 30-bus system, i.e., without parameter         #
# uncertainty, with N = 21 diode bridges and the harmonics 5 to 25, the        #
# Cantelli and the Gaussian risk factor on exact moments against the exact     #
# (1 - ε) quantile of the reduced hosting capacity, for the risk levels        #
# ε = 0.01, 0.02, 0.05, 0.10 and 0.20:                                         #
#   (a) the total hosting capacity relative to the exact quantile, and         #
#   (b) the violation probability of the binding individual harmonic voltage   #
#       limit at the hosting capacity, by Monte Carlo with 20 000 samples.     #
#                                                                              #
# Output: the table, also in output/risk_factor.csv.                           #
#                                                                              #
# Changes to the input data: data/ieee30_inductive.m is the IEEE 30-bus system #
# of the shhc paper without line charging, see its header. The operating       #
# point is an optimal power flow with the buses in [0.94, 1.05] pu and the     #
# reactive limits of every generator lifted, see `operating_point`.            #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - one self-contained script per subsection                            #
################################################################################

using HarmonicPowerModels
using Clarabel, Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
conic = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

H     = [1, 5, 7, 11, 13, 17, 19, 23, 25]
N     = 21
TYPES = converter_angles(joinpath(@__DIR__, "data", "converter_angles.toml"); harmonics = H[2:end])

case  = read_case(joinpath(@__DIR__, "data", "ieee30_inductive.m"))
st    = (; source_study(case, N; harmonics = H)..., fp = operating_point(case, ipopt; vmin = 0.94, lift_q = :all))
kinds = Dict(u => TYPES["diode"] for u in st.units)

rows = Any[]
for ε in (0.01, 0.02, 0.05, 0.10, 0.20)
    exact = sum(r[:q95] for r in values(reduced_hosting(st, kinds; prob = 1 - ε)))
    for (name, bound) in (("Cantelli", CantelliBound(ε)), ("Gaussian", GaussianBound(ε)))
        res = solve_shhc_reduced(st.data, conic, st.fp, population_angles(kinds); moments = ExactMoments(), bound)
        I   = res["solution"]["i_unit_magn"]
        r   = reduced_hosting(st, kinds; eval_I = I)
        push!(rows, (ε, name, sum(values(I)), exact, maximum(r[h][:viol] for h in H[2:end])))
    end
end

# RESULTS ######################################################################
@printf("%5s  %-9s %13s %13s %9s %11s\n", "ε", "factor", "hosting [pu]", "exact [pu]", "ratio", "violation")
for (ε, name, host, exact, viol) in rows
    @printf("%5.2f  %-9s %13.6e %13.6e %9.4f %11.4f\n", ε, name, host, exact, host / exact, viol)
end

output = mkpath(joinpath(@__DIR__, "output"))
open(joinpath(output, "risk_factor.csv"), "w") do io
    println(io, "eps,factor,hosting,exact,viol")
    for (ε, name, host, exact, viol) in rows
        println(io, join((ε, name, @sprintf("%.6e", host), @sprintf("%.6e", exact), @sprintf("%.4f", viol)), ","))
    end
end
