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
# reduced hosting capacity, eq. (reduced_hosting), under four aggregation      #
# rules: arithmetic summation, the exact 95 % quantile, the mean angle and the #
# summation law of IEC 61000-3-6, and the equivalent summation exponent of the 95 % quantile per harmonic,     #
# against the indicative exponents of IEC 61000-3-6 (1.4 below the 10th, 2.0   #
# above).                                                                      #
#                                                                              #
# Output: the table, and Fig. 4 of the paper in output/fig_populations.pdf,    #
# drawn from output/fig_populations_a.csv and output/fig_populations_bc.csv.   #
# Figs. 2 and 3 and Tables II and III of the paper, the Monte Carlo study of   #
# the converters and the Beta distributions fitted to it, are not reproduced:  #
# the converter model is not part of the package. Their result, the shape and  #
# the supports of Tables II and III, is data/converter_angles.toml.            #
# Paper results: examples/shhc at tag v0.3.0.                                  #
#                                                                              #
# Changes to the input data: data/ieee30_inductive.m and                       #
# data/ieee30_inductive_cables_mv.m are the IEEE 30-bus system of the paper    #
# (30bus_network_shhc_pv.m at tag v0.3.0) without line charging, and the       #
# latter with the 33 kV lines as cables, see their headers. Each has its own   #
# operating point, an optimal power flow with the buses in [0.94, 1.05] pu and #
# the reactive limits of every generator lifted, see `operating_point`.        #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - one self-contained script per subsection                            #
################################################################################

using HarmonicPowerModels
using Ipopt, Plots, Printf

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

RULES = (:arith, :q95, :det, :iec)

rows = Any[]
for (name, file) in NETWORKS
    case = read_case(joinpath(@__DIR__, "data", file))
    st   = (; source_study(case, N; harmonics = H)..., fp = operating_point(case, ipopt; vmin = 0.94, lift_q = :all))
    for pop in POPULATIONS
        r = reduced_hosting(st, population(st.units, pop))
        push!(rows, (name, pop, [sum(r[h][k] for h in H[2:end]) for k in RULES],
                     [r[h][:q95_alpha] for h in H[2:end]]))
    end
end

# RESULTS ######################################################################
println("total hosting capacity Σ_h I_h [pu] and the equivalent summation exponent of the 95 % quantile")
@printf("%-13s %-10s %11s %11s %11s %11s  %s\n", "network", "population", "arithmetic", "95 %", "mean angle", "IEC law",
        join((@sprintf("α%-5d", h) for h in H[2:end]), " "))
for (name, pop, tot, α) in rows
    @printf("%-13s %-10s %11.4e %11.4e %11.4e %11.4e  %s\n", name, pop, tot..., join((@sprintf("%-6.2f", a) for a in α), " "))
end
@printf("%-13s %-10s %47s  %s\n", "IEC 61000-3-6", "", "", join((@sprintf("%-6.2f", iec_exponent(h)) for h in H[2:end]), " "))

write_csv(@__DIR__, "fig_populations_a.csv",
          ("network", "population", "arithmetic_1e-3pu", "quantile95_1e-3pu", "mean_angle_1e-3pu", "iec_1e-3pu"),
          ((name, pop, (@sprintf("%.4f", 1e3t) for t in tot)...) for (name, pop, tot, _) in rows))
write_csv(@__DIR__, "fig_populations_bc.csv", ("network", "population", "h", "exponent", "iec_exponent"),
          ((name, pop, h, @sprintf("%.4f", a), iec_exponent(h)) for (name, pop, _, α) in rows for (h, a) in zip(H[2:end], α)))

pa = plot(; PAPER..., xlims = (0.4, 6.6), ylims = (0, 14.5), yticks = 0:2:10, legend = :top, legend_columns = 2,
          xticks = (1:6, [(i == 2 ? "thyristor\nbase" : i == 5 ? "thyristor\ncables at mv" : r[2]) for (i, r) in enumerate(rows)]),
          ylabel = "\$\\sum_{h} I_{h}\\ [10^{-3}\\ \\mathrm{pu}]\$", title = "(a) hosting capacity per aggregation rule")
for (k, (label, look)) in enumerate((("arithmetic sum (α = 1)", (color = :white,)), ("95 % chance bound", (color = :gray70,)),
                                     ("mean angle", (color = :black,)), ("IEC summation law", (color = :white, fillstyle = :/))))
    bar!(pa, (1:6) .+ 0.2(k - 2.5), [1e3r[3][k] for r in rows]; bar_width = 0.17, linecolor = :black, linewidth = 0.8,
         label, look...)
end
vline!(pa, [3.5]; color = :gray70, label = "")
LOOKS = Dict("diode"     => (linestyle = :solid, marker = :circle, markercolor = :black),
             "thyristor" => (linestyle = :dash,  marker = :square, markercolor = :black),
             "mix"       => (linestyle = :dot,   marker = :utriangle, markercolor = :black))
exponents = map((("base", "(b) exponent, base"), ("cables at mv", "(c) exponent, cables at mv"))) do (net, title)
    plt = plot([0.6, 2.5, 2.5, 8.4], [1.4, 1.4, 2.0, 2.0]; PAPER..., color = :gray70, linewidth = 1.6, label = "IEC",
               xlims = (0.6, 8.4), ylims = (0.95, 2.1), xticks = (1:8, string.(H[2:end])), yticks = 1:0.5:2, title,
               xlabel = "harmonic order \$h\$", ylabel = net == "base" ? "exponent \$\\alpha_{h}\$ [-]" : "",
               legend = net == "base" ? (0.45, 0.80) : false)
    for (name, pop, _, α) in rows
        name == net && plot!(plt, 1:8, α; color = :black, label = pop, LOOKS[pop]...)
    end
    plt
end
write_figure(@__DIR__, "fig_populations.pdf",
             plot(pa, exponents...; layout = grid(1, 3; widths = (0.46, 0.27, 0.27)), size = (1050, 290),
                  bottom_margin = 7Plots.mm, left_margin = 5Plots.mm))
