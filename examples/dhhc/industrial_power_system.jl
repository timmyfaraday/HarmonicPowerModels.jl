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
# The tables are printed and go to output/, the figure with its data:          #
# - Fig. 3, the bus and excitation voltage phasors under Kalai-Smorodinsky     #
#   bargaining, in fig_3.pdf and fig_3.csv,                                    #
# - Table III, the harmonic currents under Kalai-Smorodinsky bargaining, in    #
#   tab_3.csv, and                                                             #
# - Table IV, the objective values and solve times, in tab_4.csv.              #
# Tables I and II of the paper hold no results.                                #
#                                                                              #
# Paper results. Every current of Table III at the orders 5 and 7 is that of   #
# the paper, and so are the objective values of absolute equality and maximin. #
# The currents of u3 and u4 at order 3 are 0.3 and 1.2 % below the paper,      #
# which gives those of a zero-sequence path without winding resistance, so the #
# objective values of maximum efficiency and Kalai-Smorodinsky bargaining      #
# differ in the fifth or sixth digit. The "nl" model of the paper also decides #
# the fundamental. Version 0.4.0 takes the fundamental as data, so "nl" stands #
# here for the same problem handed to a non-linear solver, Ipopt, and "soc"    #
# for the second-order cone problem handed to a conic solver, Clarabel. The    #
# joint model is in examples/dhhc at tag v0.3.0.                               #
#                                                                              #
# The set-up follows the paper in two choices that are not the default of the  #
# package:                                                                     #
# - The angle of every source is relative to the reference bus, `GlobalAngle`. #
#   HPM_ANGLE_REFERENCE=local decides it relative to the fundamental voltage   #
#   of the source instead.                                                     #
# - The maximum of a source under Kalai-Smorodinsky bargaining is computed     #
#   with every other load removed from the network, the fundamental included,  #
#   see `isolated_maxima`. HPM_KS_MAXIMA=exact keeps the fundamental of all    #
#   loads, the default of the package.                                         #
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
#          the angle reference and maxima of the paper, Tables III and IV and  #
#          Fig. 3                                                              #
################################################################################

using HarmonicPowerModels
using Clarabel, Ipopt, Plots, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

# the two solvers of Table IV: "nl" hands the second-order cones to Ipopt as
# non-convex quadratic constraints, "soc" hands them to a conic solver
solvers = ("nl"  => JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0, "tol" => 1e-10,
                                                   "bound_relax_factor" => 0.0),
           "soc" => JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false, "tol_gap_abs" => 1e-10,
                                                   "tol_gap_rel" => 1e-10, "tol_feas" => 1e-10))
solver_nlp = first(solvers).second

H    = [1, 3, 5, 7]
case = zero_sequence_standins!(read_case(joinpath(@__DIR__, "data", "industrial_network_hhc.m")))
data = harmonic_data(case; harmonics = H)
unit = sources_by_node(data)
name = Dict(unit[i] => "u$k" for (k, i) in enumerate(loaded_buses(case)))      # as the paper names them

angle_reference = get(ENV, "HPM_ANGLE_REFERENCE", "global") == "local" ? LocalAngle() : GlobalAngle()
isolated        = get(ENV, "HPM_KS_MAXIMA", "isolated") != "exact"

# COMPUTATION ##################################################################
"""
    isolated_maxima(optimizer) -> Dict{Tuple{Int,Int},Float64}

The largest current `(u, n)` of every harmonic source `u` at every network index
`n` when every other load is removed from the network, fundamental included.
"""
function isolated_maxima(optimizer)
    maxima = Dict{Tuple{Int,Int},Float64}()
    for i in loaded_buses(case)
        alone = deepcopy(case)
        foreach(b -> b["bus_i"] == i || (b["Pd"] = b["Qd"] = 0.0), alone["bus"])
        d   = harmonic_data(alone; harmonics = H)
        res = solve_hhc(d, optimizer, fundamental_point(d, solver_nlp); principle = MaximumEfficiency(), angle_reference)
        for (n, sol) in res["solution"]["nw"]
            maxima[(unit[i], parse(Int, n))] = sol["unit"]["$(sources_by_node(d)[i])"]["i_unit_magn"]
        end
    end
    return maxima
end

"the hosting capacity under `principle` with its solve times: the maxima (pre.), the fundamental (fpf) and the problem (hhc)"
function hosting(principle, optimizer)
    t_fpf = @elapsed fp = fundamental_point(data, solver_nlp)
    if principle isa KalaiSmorodinsky && isolated
        t_pre = @elapsed maxima = isolated_maxima(optimizer)
        ext   = Dict{Symbol,Any}(:fundamental => fp, :principle => principle, :angle_reference => angle_reference,
                                 :i_magn_max => maxima)
        t_hhc = @elapsed res = solve_model(harmonics_only(data), HostingCapacityProblem, HarmonicIVRFormulation, optimizer; ext)
    else
        t_pre = 0.0
        t_hhc = @elapsed res = solve_hhc(data, optimizer, fp; principle, angle_reference)
    end
    return (; res, t_pre, t_fpf, t_hhc)
end

principles = ("abs. eq." => AbsoluteEquality(), "max. eff." => MaximumEfficiency(), "maximin" => Maximin(),
              "KS barg." => KalaiSmorodinsky())
foreach(p -> foreach(s -> hosting(p.second, s.second), solvers), principles)          # compile first
results = [(p, s, hosting(principle, solver)) for (p, principle) in principles for (s, solver) in solvers]

# RESULTS ######################################################################
println("angle reference: ", nameof(typeof(angle_reference)), ", maxima: ", isolated ? "isolated" : "exact")

# Table III: the currents the sources draw under Kalai-Smorodinsky bargaining
ks    = only(r.res for (p, s, r) in results if p == "KS barg." && s == "nl")
order = Dict(harmonic_order(harmonics_only(data), n) => n for n in nw_ids(harmonics_only(data)))
sol(h) = nw_solution(ks, order[h])
drawn(u, h) = -phasor(sol(h)["unit"]["$u"], "i_unit")                          # the paper counts a current as drawn
deg(z) = round(rad2deg(angle(z)); digits = 1) + 0.0

println("\nTable III: harmonic currents under Kalai-Smorodinsky bargaining\nunit",
        join(@sprintf("   |I| [pu]  ∠I [°] h=%d", h) for h in H[2:end]))
tab_3 = [[name[unit[i]]; [f(drawn(unit[i], h)) for h in H[2:end] for f in (abs, deg)]] for i in loaded_buses(case)]
for row in tab_3
    println(rpad(row[1], 4), join(@sprintf("  %.7f %7.1f    ", row[2k], row[2k + 1]) for k in 1:3))
end
write_csv(@__DIR__, "tab_3.csv", ["unit"; ["$(q)_$h" for h in H[2:end] for q in ("i_magn_pu", "i_angl_deg")]], tab_3)

# Table IV: the objective values and solve times
println("\nTable IV: objective value and solve times [s]\nobj.       mod.  status              obj. value        pre.     fpf     hhc    tot.")
for (p, s, r) in results
    @printf("%-9s  %-4s  %-18s  %.12f  %6.3f  %6.3f  %6.3f  %6.3f\n", p, s, r.res["termination_status"],
            r.res["objective"], r.t_pre, r.t_fpf, r.t_hhc, r.t_pre + r.t_fpf + r.t_hhc)
end
write_csv(@__DIR__, "tab_4.csv", ["objective", "model", "status", "objective_value", "time_pre_s", "time_fpf_s", "time_hhc_s", "time_total_s"],
          [[p, s, r.res["termination_status"], r.res["objective"], r.t_pre, r.t_fpf, r.t_hhc, r.t_pre + r.t_fpf + r.t_hhc]
           for (p, s, r) in results])

# FIGURE #######################################################################
"""
    excitation(x, h)

The excitation voltage of transformer `x` at the order `h`, behind the leakage of
winding 1. At a triplen order the earthed winding 2 feeds the core instead, and
the delta winding 1 closes it, so the excitation voltage is the share of the
voltage of bus 2 over the leakage of winding 1. It is zero, and left out, where
winding 2 is not earthed.
"""
function excitation(x, h)
    row  = case["xfmr"][x]
    z_1  = complex(row["r1"] * sqrt(h), row["xsc"] * h)
    if h % 3 != 0
        i = phasor(sol(h)["edge"]["$(length(case["branch"]) + x)"]["terminal"]["1"], "i_term")
        return phasor(sol(h)["node"]["$(Int(row["f_bus"]))"], "v") - z_1 * i
    end
    row["gnd2"] == 1 || return complex(0.0)
    z_star = 1 / (1 / z_1 + row["gsh"])
    z_2    = row["r2"] * sqrt(h) + 3 * complex(row["re2"], row["xe2"] * h)
    return phasor(sol(h)["node"]["$(Int(row["t_bus"]))"], "v") * z_star / (z_2 + z_star)
end

phasors(h) = [[("U_$i", phasor(sol(h)["node"]["$i"], "v")) for i in 1:8]; [("E_$x", excitation(x, h)) for x in 1:4]]
write_csv(@__DIR__, "fig_3.csv", ["harmonic", "voltage", "real_pu", "imag_pu", "magnitude_pu", "angle_deg"],
          [[h, label, real(v), imag(v), abs(v), rad2deg(angle(v))] for h in H[2:end] for (label, v) in phasors(h)])

println("\nFig. 3: voltage phasors [pu, °]")
foreach(h -> println("h = $h  ", join(("$l " * @sprintf("%.4f∠%.1f", abs(v), rad2deg(angle(v))) for (l, v) in phasors(h) if !iszero(v)), "  ")), H[2:end])

# one line per group of phasors that all but coincide, with a dot at its tip, in
# black for a bus and in gray for an excitation voltage, numbered as in the paper
U(i)   = "\\bar{U}_{$i,h}"
E(x)   = "\\bar{E}_{$x,h}"
tex(l) = "\$" * join(l, " \\approx ") * "\$"
tips   = [("U_1", tex([U(1)]), 1), ("E_1", tex([E(1)]), 1), ("U_2", "(i)", -1), ("U_4", "(ii)", -1), ("E_3", tex([E(3)]), -1),
          ("U_6", "(iii)", 1), ("U_8", "(iv)", 1)]             # the last entry: the label left or right of a tip at h = 5
groups = Dict(3 => [("U_2", tex([U(2), U(3), U(4), U(5)]), 1), ("U_6", tex([U(6), U(7), U(8)]), -1), ("E_3", tex([E(3), E(4)]), 1)],
              5 => [(k, l, startswith(l, "(") || k == "E_3" ? d : -d) for (k, l, d) in tips],
              7 => [(k, l, startswith(l, "(") || k == "E_3" ? -d : d) for (k, l, d) in tips])
key    = ["(i) " * tex([U(2), U(3)]), "(ii) " * tex([E(2), U(4), U(5)]), "(iii) " * tex([U(6), U(7)]), "(iv) " * tex([E(4), U(8)])]
title  = Dict(3 => "(a) zero sequence, h = 3", 5 => "(b) negative sequence, h = 5", 7 => "(c) positive sequence, h = 7")
panels = map(H[2:end]) do h
    v   = Dict(phasors(h))
    plt = plot(; PAPER..., title = title[h], xlims = (-0.05, 0.05), ylims = (-0.055, 0.045), xticks = -0.04:0.02:0.04,
               yticks = -0.04:0.02:0.04, xlabel = "real part [pu]", ylabel = h == 3 ? "imaginary part [pu]" : "", legend = false)
    hline!(plt, [0.0]; color = :gray70, linewidth = 0.8)
    vline!(plt, [0.0]; color = :gray70, linewidth = 0.8)
    for (k, label, side) in groups[h]
        z, color = v[k], startswith(k, "E") ? :gray55 : :black
        plot!(plt, [0.0, real(z)], [0.0, imag(z)]; color, linewidth = 1.2)
        scatter!(plt, [real(z)], [imag(z)]; color, markersize = 3.5, markerstrokewidth = 0)
        annotate!(plt, real(z) + 0.0025 * side, imag(z), text(label, 7, "Computer Modern", side == 1 ? :left : :right))
    end
    h == 3 || foreach(k -> annotate!(plt, h == 5 ? -0.047 : 0.005, 0.04 - 0.006 * (k - 1), text(key[k], 8, "Computer Modern", :left)), 1:4)
    plt
end
write_figure(@__DIR__, "fig_3.pdf", plot(panels...; layout = (1, 3), size = (1150, 400), left_margin = 6Plots.mm, bottom_margin = 6Plots.mm))
println("\ntables and figure written to output/")
