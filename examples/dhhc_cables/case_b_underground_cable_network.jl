################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Impact of Underground Cables on Harmonic Hosting Capacity, § III-C:          #
# Case B, underground cable network.                                           #
#                                                                              #
# Three methods allocate harmonic current to the loads of the IEEE 30-bus      #
# system, at the harmonics 2 to 50,                                            #
# - IEEE 519: the current limits of IEEE 519-2022 by short-circuit ratio,      #
# - IEC 61000: the voltage limit of each bus over its driving-point impedance, #
#   shared by the loads in proportion to their fundamental current,            #
# - HHC: the harmonic hosting capacity under absolute equality,                #
# for case B, the underground cable network: the network with its line         #
# charging, which stands in for underground cables.                            #
# IEEE 519 and IEC 61000 are checked with a harmonic power flow. The figures   #
# go to output/ with the data they are drawn from, at the medium-voltage bus 17#
# and the high-voltage bus 4:                                                  #
# - Fig. 4, the allocated current, in fig_4.pdf and fig_4.csv,                 #
# - Fig. 5, the resulting voltage, in fig_5.pdf and fig_5.csv, and             #
# - Fig. 1, the nodal impedance of case A and case B every 5 Hz,               #
#   in fig_1.pdf and fig_1.csv, see `impedance_matrix` in examples/common.jl.  #
#                                                                              #
# Paper results: the figures match those of the paper. The caption of its Fig. #
# 1 swaps the two colors: as in its legend, case A is orange and case B is     #
# blue. The script runs the model of v0.4.0, in which the fundamental is       #
# solved first and enters the hosting capacity as data. The script of the      #
# paper is in examples/dhhc_pes_gm at tag v0.3.0.                              #
#                                                                              #
# Changes to the input data:                                                   #
# - Every bus gets the IEEE 519-2022 voltage limits of its voltage level and a #
#   reference angle of 0.                                                      #
# - Every generator gets a short-circuit impedance from a short-circuit power  #
#   of 2.1 GVA and an X/R ratio of 20.                                         #
# - Branches 13 and 22 get a rating of 0.25 √3 / 0.9 pu.                       #
# - The case has no zero-sequence data, so the positive-sequence data stand in #
#   at the triplen harmonics, see `zero_sequence_standins!` in                 #
#   examples/common.jl.                                                        #
# - The reference buses, i.e., those of the generators, are clean buses in the #
#   power flows and the hosting capacity: their harmonic voltage is zero,      #
#   eqs. (4) and (5) of the paper. The impedance keeps the generators.         #
# - HHC: only the individual harmonic voltage limits are enforced, and every   #
#   current is injected in phase, `GlobalAngle`, as in § III-A.3 and § II-C.   #
# - IEEE 519 and IEC 61000: the spectrum of every load is the current          #
#   allocated to it, relative to its fundamental current.                      #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - init                                                                #
# v0.4.0 - the fixed-fundamental model of v0.4.0, the impedance scan by        #
#          transfer_impedances at the harmonic orders, one script per case     #
################################################################################

using HarmonicPowerModels
using Clarabel, Ipopt, Plots, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

solver_nlp = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
solver_soc = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

H  = collect(1:50)
Hh = H[2:end]

################################################################################
# Input data                                                                   #
################################################################################

case = read_case(joinpath(@__DIR__, "data", "30bus_network_hhc.m"))
case["bus_harmonics"] = [Dict{String,Any}("ref_angle" => 0.0,
                                          "standard"  => bus["baseKV"] > 69.0 ? "IEEE519-2022-69/161kV" :
                                                                                "IEEE519-2022-1/69kV")
                         for bus in case["bus"]]

ssc, xr = 2.1e9, 20
case["gen_sc"] = [Dict{String,Any}("rsc" => 100e6 / ssc / sqrt(1 + xr^2),
                                   "xsc" => 100e6 / ssc / sqrt(1 + 1 / xr^2)) for _ in case["gen"]]

for e in (13, 22)
    case["branch"][e]["rateA"] = 0.25 * sqrt(3) / 0.9 * case["baseMVA"]
end

zero_sequence_standins!(case)

# the short-circuit current [pu] and the fundamental load current [pu] of every bus
i_sc   = [0.163, 14.94, 11.828, 12.944, 4.849, 10.76, 8.024, 5.19, 6.093, 6.09,
          2.366, 5.342, 2.556, 3.55, 4.64, 4.234, 4.713, 3.426, 3.42, 3.669, 4.82,
          4.806, 3.516, 4.033, 2.89, 1.312, 3.117, 8.267, 1.601, 1.461]
i_load = [hypot(bus["Pd"], bus["Qd"]) / case["baseMVA"] for bus in case["bus"]]
loaded = findall(>(0), i_load)

"""
    ieee519_current_limit(kv, ratio, h)

The individual harmonic current limit of IEEE 519-2022 [pu of the load
current] at a bus of `kv` with short-circuit ratio `ratio` at order `h`.
"""
function ieee519_current_limit(kv, ratio, h)
    isfinite(ratio) && 2 <= h <= 50 || return 0.0
    band = searchsortedlast([2, 11, 17, 23, 35], h)
    row  = searchsortedlast([0, 20, 50, 100, 1000], ratio)
    lv   = [0.04 0.02  0.015 0.006 0.003;
            0.07 0.035 0.025 0.010 0.005;
            0.10 0.045 0.040 0.015 0.007;
            0.12 0.055 0.050 0.020 0.010;
            0.15 0.070 0.060 0.025 0.014]
    hv   = [0.020 0.0100 0.0075 0.0030 0.0015;
            0.035 0.0175 0.0125 0.0050 0.0025;
            0.050 0.0225 0.0200 0.0075 0.0035;
            0.060 0.0275 0.0250 0.0100 0.0050;
            0.075 0.0350 0.0300 0.0125 0.0070]
    return (kv < 69.0 ? lv : hv)[row, band]
end

"a copy of `case` with the spectrum `spectrum[b][h]` at every loaded bus `b`"
function with_spectrum(case, spectrum)
    case = deepcopy(case)
    for b in loaded, h in Hh
        case["bus_harmonics"][b]["nh_$h"] = spectrum[b][h]
    end
    return case
end

################################################################################
# The three methods per case                                                   #
################################################################################

"the magnitude of `key` of entry `id` of `table` per harmonic of a result"
function magnitudes(res, table, id, key)
    xs = Dict(sol["h"] => abs(phasor(sol[table]["$id"], key)) for sol in values(res["solution"]["nw"]))
    return [xs[h] for h in Hh]
end

"the driving-point impedance, the allocated current and the voltage per method at every loaded bus"
function solve_case(case)
    data = harmonic_data(case; harmonics = H)
    fp   = fundamental_point(data, solver_nlp)
    tz   = transfer_impedances(harmonics_only(data), fp)
    unit = sources_by_node(data)
    # the driving-point impedance: the voltage at the bus of a source per unit it injects
    zb   = Dict(b => let r = findfirst(==(b), tz.nodes), s = findfirst(==(unit[b]), tz.sources)
                          [abs(tz.Z[h][r, s]) for h in Hh]
                      end for b in loaded)

    # IEEE 519, and IEC 61000: the voltage limit over the impedance, shared by fundamental current
    ieee  = Dict(b => Dict(h => ieee519_current_limit(case["bus"][b]["baseKV"], i_sc[b] / i_load[b], h)
                           for h in Hh) for b in loaded)
    share = Dict(b => i_load[b] / sum(i_load) for b in loaded)
    iec   = Dict(b => Dict(h => (case["bus"][b]["baseKV"] <= 69.0 ? 0.03 : 0.015) * share[b] /
                                zb[b][h - 1] / i_load[b] for h in Hh) for b in loaded)

    # the voltages with the reference buses held at zero at the harmonics
    held = deepcopy(case)
    foreach(b -> b["type"] == 3 && (b["type"] = 4), held["bus"])
    hpf(spectrum) = solve_hpf(harmonic_data(with_spectrum(held, spectrum); harmonics = H), solver_nlp)
    res_ieee, res_iec = hpf(ieee), hpf(iec)
    data = harmonic_data(held; harmonics = H)
    filter!(lim -> lim isa HarmonicPowerModels.VoltageIHDLimit, limits(data))
    unit = sources_by_node(data)
    res_hhc = solve_hhc(data, solver_soc, fundamental_point(data, solver_nlp); principle = AbsoluteEquality(),
                        angle_reference = GlobalAngle())
    for (name, res) in (("IEEE 519", res_ieee), ("IEC 61000", res_iec), ("HHC", res_hhc))
        @printf("  %-10s %s\n", name, res["termination_status"])
    end

    allocated(spectrum, b) = [spectrum[b][h] * i_load[b] for h in Hh]
    current = Dict(b => [allocated(ieee, b), allocated(iec, b),
                         magnitudes(res_hhc, "unit", unit[b], "i_unit")] for b in loaded)
    voltage = Dict(b => [magnitudes(res, "node", b, "v") for res in (res_ieee, res_iec, res_hhc)]
                   for b in loaded)
    return (; zb, current, voltage)
end

println("case B, underground cable network")
res = solve_case(case)

################################################################################
# Figures                                                                      #
################################################################################

output_rows(quantity) = ((h, (@sprintf("%.6e", quantity[b][m][k]) for b in (17, 4) for m in 1:3)...) for (k, h) in enumerate(Hh))
METHODS = ("IEEE 519-2022", "IEC 61000-3-6:2008", "optimization approach")
header  = ["h"; [m * level for level in (", bus 17 [pu]", ", bus 4 [pu]") for m in METHODS]]
write_csv(@__DIR__, "fig_4.csv", header, output_rows(res.current))
write_csv(@__DIR__, "fig_5.csv", header, output_rows(res.voltage))

# the three methods by color, the medium-voltage bus 17 solid with diamonds, the high-voltage bus 4 dotted with circles
COLORS = (:orange, :blue, :green)
LEVELS = ((17, "MV", (linestyle = :solid, marker = :diamond)), (4, "HV", (linestyle = :dot, marker = :circle)))
style  = (; PAPER..., yscale = :log10, yminorgrid = true, xlims = (0, 51), xticks = 0:10:50, xlabel = "harmonic order \$h\$ [-]",
          legend = :outerright, size = (1000, 260), bottom_margin = 7Plots.mm, left_margin = 7Plots.mm, markersize = 3)
curves!(plt, quantity) = for (b, level, look) in LEVELS, (m, method) in enumerate(METHODS)
    plot!(plt, Hh, quantity[b][m]; color = COLORS[m], label = "$method, $level", look...)
end

plt = plot(; style..., ylabel = "\$I^{\\mathrm{ihd}}_{u,h}\$ [pu]", ylims = (1e-5, 1.2e-2), yticks = decades(-5:-2))
curves!(plt, res.current)
write_figure(@__DIR__, "fig_4.pdf", plt)

plt = plot(; style..., ylabel = "\$U^{\\mathrm{ihd}}_{i,h}\$ [pu]", ylims = (1e-4, 2e-1), yticks = decades(-4:-1))
for (lim, level, linestyle) in ((0.03, "MV", :solid), (0.015, "HV", :dash))
    plot!(plt, [0, 50], [lim, lim]; color = :black, linewidth = 2, linestyle, label = "limit, $level")
end
curves!(plt, res.voltage)
write_figure(@__DIR__, "fig_5.pdf", plt)

# Fig. 1, the nodal impedance of both networks, every 5 Hz
SCAN  = 1.0:0.1:50.0
lines = deepcopy(case)
foreach(br -> br["b"] = br["b0"] = 0.0, lines["branch"])
"the driving-point impedance of buses 17 and 4 of `net` over `SCAN`"
function scan(net)
    fp = fundamental_point(harmonic_data(net; harmonics = [1]), solver_nlp)
    Z  = [impedance_matrix(net, fp, h) for h in SCAN]
    return Dict(b => [abs(z[b, b]) for z in Z] for b in (17, 4))
end
NETWORKS = (("case A, inductive network", :orange, scan(lines)), ("case B, underground cable network", :blue, scan(case)))
write_csv(@__DIR__, "fig_1.csv", ["h"; ["$name, bus $b [pu]" for b in (17, 4) for (name, _, _) in NETWORKS]],
          ((@sprintf("%.1f", h), (@sprintf("%.6e", z[b][k]) for b in (17, 4) for (_, _, z) in NETWORKS)...)
           for (k, h) in enumerate(SCAN)))
plt = plot(; PAPER..., yscale = :log10, yminorgrid = true, xlims = (0, 51), ylims = (1e-2, 1.1e1), yticks = decades(-2:1),
           xticks = [1; 10:10:50], xlabel = "harmonic order \$h\$ [-]", ylabel = "\$Z_{h}\$ [pu]", legend = :bottomright,
           size = (560, 380))
for (b, level, linestyle) in ((17, "MV bus", :solid), (4, "HV bus", :dash)), (name, color, z) in NETWORKS
    plot!(plt, SCAN, z[b]; color, linestyle, label = "$name, $level")
end
write_figure(@__DIR__, "fig_1.pdf", plt)

println("figures written to output/")
