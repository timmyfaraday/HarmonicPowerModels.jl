################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Stochastic harmonic hosting capacity (shhc paper), § IV-A: equivalence of    #
# the methods, Table tab:equivalence, on the purely inductive IEEE 30-bus      #
# system, the harmonics 5 to 25 and diode bridges:                             #
#   1. point mass (every angle at its mean, N = 4): the reduced second-order   #
#      cone program against the full quadratically constrained program and     #
#      the reduced hosting capacity at the mean angles;                        #
#   2. with uncertainty (N = 4): reduced against full, for the Cantelli and    #
#      the Gaussian risk factor;                                               #
#   3. reduction (N = 21): the reduced program at a point mass against the     #
#      reduced hosting capacity at the mean angles, and with the empirical     #
#      risk factor against the exact 95 % quantile.                            #
# The reduced program is solved with Clarabel, the full one with Ipopt. The    #
# script runs for about half an hour.                                          #
#                                                                              #
# Output: the table, also in output/equivalence.csv.                           #
# Paper results: examples/shhc at tag v0.3.0.                                  #
#                                                                              #
# Changes to the input data: data/ieee30_inductive.m is the IEEE 30-bus        #
# system of the paper (30bus_network_shhc_pv.m at tag v0.3.0) without line     #
# charging, see its header. The operating point is an optimal power flow with  #
# the buses in [0.94, 1.05] pu and the reactive limits of every generator      #
# lifted, see `operating_point`.                                               #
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
TYPES = converter_angles(joinpath(@__DIR__, "data", "converter_angles.toml"); harmonics = H[2:end])
case  = read_case(joinpath(@__DIR__, "data", "ieee30_inductive.m"))
fp    = operating_point(case, ipopt; vmin = 0.94, lift_q = :all)

"the first `N` loads as harmonic units, all diode bridges"
function study(N)
    st = source_study(case, N; harmonics = H)
    return (; st..., fp, kinds = Dict(u => TYPES["diode"] for u in st.units))
end

"the total hosting current Σ_h I_h of the reduced program"
reduced_total(res) = sum(values(res["solution"]["i_unit_magn"]))

"the total hosting current Σ_h I_h of unit `u` at the mean of the full program"
full_total(res, u) = sum(s["i_unit_magn"] for sol in values(res["solution"]["nw"]) if sol["k"] == 1
                         for (k, s) in sol["unit"] if k == "$u")

rows = Any[]
row!(check, N, a, b, va, vb) = push!(rows, (check, N, a, b, va, vb))

# 1. point mass
st    = study(4)
point = population_angles(st.kinds; point = true)
red   = reduced_total(solve_shhc_reduced(st.data, conic, st.fp, point))
full  = full_total(solve_shhc(st.data, ipopt, st.fp, point; principle = AbsoluteEquality()), st.units[1])
mean_angle = sum(r[:det] for r in values(reduced_hosting(st, st.kinds)))
row!("point mass", 4, "reduced (SOC)", "full (QCQP)", red, full)
row!("point mass", 4, "reduced (SOC)", "reduced hosting, mean angle", red, mean_angle)

# 2. with uncertainty
angles = population_angles(st.kinds)
for (name, bound) in (("Cantelli", CantelliBound(0.05)), ("Gaussian", GaussianBound(0.05)))
    red_b  = reduced_total(solve_shhc_reduced(st.data, conic, st.fp, angles; bound))
    full_b = full_total(solve_shhc(st.data, ipopt, st.fp, angles; principle = AbsoluteEquality(), bound),
                        st.units[1])
    row!("stochastic, $name", 4, "reduced (SOC)", "full (QCQP)", red_b, full_b)
end

# 3. reduction
st = study(21)
r  = reduced_hosting(st, st.kinds)
red_point = reduced_total(solve_shhc_reduced(st.data, conic, st.fp, population_angles(st.kinds; point = true)))
red_emp   = reduced_total(solve_shhc_calibrated(st.data, conic, st.fp, population_angles(st.kinds);
                                                ε = 0.05, moments = ExpansionMoments(), samples = 20_000))
row!("reduction", 21, "reduced (SOC), point mass", "reduced hosting, mean angle", red_point,
     sum(r[h][:det] for h in keys(r)))
row!("reduction", 21, "reduced (SOC), empirical", "reduced hosting, exact 95 % quantile", red_emp,
     sum(r[h][:q95] for h in keys(r)))

# RESULTS ######################################################################
@printf("%-20s %3s  %-26s %-37s %14s %14s %10s\n", "check", "N", "method a", "method b", "a", "b", "b/a-1 [%]")
for (check, N, a, b, va, vb) in rows
    @printf("%-20s %3d  %-26s %-37s %14.8e %14.8e %10.2e\n", check, N, a, b, va, vb, 100(vb / va - 1))
end

output = mkpath(joinpath(@__DIR__, "output"))
open(joinpath(output, "equivalence.csv"), "w") do io
    println(io, "check,N,method_a,method_b,value_a,value_b,rel_diff_pct")
    for (check, N, a, b, va, vb) in rows
        println(io, join((check, N, a, b, @sprintf("%.8e", va), @sprintf("%.8e", vb),
                          @sprintf("%.2e", 100(vb / va - 1))), ","))
    end
end
