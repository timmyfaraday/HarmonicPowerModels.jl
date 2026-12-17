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
# Output: Fig. 2 of the paper in output/fig_risk_factor.pdf, drawn from the    #
# table, also in output/fig_risk_factor.csv.                                   #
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
using Clarabel, Ipopt, Plots, Printf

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

write_csv(@__DIR__, "fig_risk_factor.csv",
          ("eps", "factor", "hosting_pu", "exact_pu", "difference_percent", "violation_probability"),
          ((ε, name, @sprintf("%.6e", host), @sprintf("%.6e", exact), @sprintf("%.4f", 100(host / exact - 1)), viol)
           for (ε, name, host, exact, viol) in rows))

LEVELS = unique(first.(rows))
FLOOR  = 1.5e-4                                 # where the figure draws a violation probability of zero
style  = (; PAPER..., xscale = :log10, xlims = (0.008, 0.25), xticks = ([0.01, 0.05, 0.2], ["0.01", "0.05", "0.2"]),
          xlabel = "risk level \$\\varepsilon\$")
pa = plot([0.008, 0.25], [0, 0]; color = :gray70, label = "target", ylims = (-15, 2), ylabel = "difference [%]",
          title = "(a) hosting capacity relative to\nthe exact (1 - ε) quantile", legend = :bottomright, style...)
pb = plot([0.008, 0.25], [0.008, 0.25]; color = :gray70, label = "", yscale = :log10, ylims = (1e-4, 0.35),
          yticks = ([FLOOR, 1e-3, 1e-2, 1e-1], ["0", "\$10^{-3}\$", "\$10^{-2}\$", "\$10^{-1}\$"]),
          ylabel = "probability [-]", title = "(b) violation probability of\nthe binding limit", style...)
for (name, look) in (("Cantelli", (linestyle = :solid, marker = :circle, markercolor = :white)),
                     ("Gaussian", (linestyle = :dash, marker = :square, markercolor = :black)))
    mine = [r for r in rows if r[2] == name]
    plot!(pa, LEVELS, [100(r[3] / r[4] - 1) for r in mine]; color = :black, label = name, look...)
    plot!(pb, LEVELS, [max(r[5], FLOOR) for r in mine]; color = :black, label = "", look...)
end
write_figure(@__DIR__, "fig_risk_factor.pdf",
             plot(pa, pb; layout = (1, 2), size = (640, 270), bottom_margin = 5Plots.mm, left_margin = 3Plots.mm))
