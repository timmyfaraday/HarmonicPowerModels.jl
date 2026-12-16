################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Impact of Underground Cables on Harmonic Hosting Capacity, § III-B:          #
# Case A, overhead line network.                                               #
#                                                                              #
# Three methods allocate harmonic current to the loads of the IEEE 30-bus      #
# system, at the harmonics 2 to 50,                                            #
# - IEEE 519: the current limits of IEEE 519-2022 by short-circuit ratio,      #
# - IEC 61000: the voltage limit of each bus over its driving-point impedance, #
#   shared by the loads in proportion to their fundamental current,            #
# - HHC: the harmonic hosting capacity under absolute equality,                #
# for case A, the overhead line network: the network without line charging.    #
# IEEE 519 and IEC 61000 are checked with a harmonic power flow. The figures   #
# go to output/: the allocated current and the voltage at the high-voltage     #
# bus 4 and the medium-voltage bus 17, and their driving-point impedance.      #
#                                                                              #
# Paper results: this script runs the model of v0.4.0, in which the            #
# fundamental is solved first and enters the hosting capacity as data. The     #
# script of the paper, with its 5 Hz impedance scan, is in examples/           #
# dhhc_pes_gm at tag v0.3.0. Here the impedance scan is at the harmonic        #
# orders 1 to 50, see `transfer_impedances`.                                   #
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
# - The line charging of every branch is set to zero.                          #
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

    hpf(spectrum) = solve_hpf(harmonic_data(with_spectrum(case, spectrum); harmonics = H), solver_nlp)
    res_ieee, res_iec = hpf(ieee), hpf(iec)
    res_hhc = solve_hhc(data, solver_soc, fp; principle = AbsoluteEquality())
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

foreach(br -> br["b"] = 0.0, case["branch"])

println("case A, overhead line network")
res = solve_case(case)

################################################################################
# Figures                                                                      #
################################################################################

output  = mkpath(joinpath(@__DIR__, "output"))
methods = ["IEEE 519" "IEC 61000" "HHC"]
style   = (fontfamily = "Computer Modern", yaxis = :log10, yminorgrid = true,
           xlabel = "harmonic \$h\$ [-]", linewidth = 3)
wide    = (xlim = (0, 51), legend = :outerright, size = (1200, 266), markersize = 2,
           left_margin = 10Plots.mm, bottom_margin = 10Plots.mm)

for (level, b) in (("hv", 4), ("mv", 17))
    plt = plot(Hh, res.current[b]; label = methods, marker = :square,
               ylabel = "current \$|I^{ihd}_{h}|\$ [pu]", ylim = (1e-5, 1e-1), style..., wide...)
    savefig(plt, joinpath(output, "ihd_ind_$(level).pdf"))

    lim = case["bus"][b]["baseKV"] <= 69.0 ? 0.03 : 0.015
    plt = plot([0, 50], [lim, lim]; color = :black, label = "harmonic voltage limit", style..., wide...)
    plot!(plt, Hh, res.voltage[b]; label = methods, marker = :square,
          ylabel = "voltage \$|U^{ihd}_{h}|\$ [pu]", ylim = (1e-5, 1e0))
    savefig(plt, joinpath(output, "v_ind_$(level).pdf"))
end

plt = plot(Hh, [res.zb[4], res.zb[17]]; label = ["HV node" "MV node"], linestyle = [:solid :dot],
           color = RGB(0, 102/255, 51/255), ylabel = "impedance \$Z_{h}\$ [pu]",
           ylim = (1e-2, 1e1), legend = :bottomright, style...)
savefig(plt, joinpath(output, "zh_ind.pdf"))

println("figures written to ", output)
