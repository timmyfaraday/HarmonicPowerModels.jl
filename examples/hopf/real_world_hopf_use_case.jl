################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# The industrial network of: Harmonic Optimal Power Flow with Transformer      #
# Excitation, F. Geth and T. Van Acker, p. 7, § IV.B, in two cases:            #
# 1) the harmonic power flow without the active filter, and                    #
# 2) the harmonic optimal power flow in which the active filter at bus 6       #
#    minimizes the voltage distortion there, with and without the magnetizing  #
#    current of the transformers.                                              #
#                                                                              #
# The tables are printed and go to output/, the figures with the data they are #
# drawn from:                                                                  #
# - Table I, harmonic content of the excitation current, in tab_1.csv,         #
# - Fig. 2, from excitation voltage to magnetizing current, in fig_2.pdf, with #
#   the waveforms in fig_2.csv,                                                #
# - Table III, harmonic loads, in tab_3.csv,                                   #
# - Table IV, external system generator and filter, in tab_4.csv,              #
# - Fig. 9, B-H curve of the cores, in fig_9.pdf and fig_9.csv,                #
# - Table V, bus voltages of case 1, in tab_5.csv and tab_5_paper.csv,         #
# - Table VI, excitation voltages and magnetizing currents, in tab_6.csv,      #
# - Table VII, active and reactive power of the active filter, in tab_7.csv,   #
# - Table VIII, bus voltages of case 2, in tab_8.csv.                          #
# Table II is that of harmonic_power_flow_example.jl.                          #
#                                                                              #
# Magnetizing current. The exact Fourier series of the current through the B-H #
# curve, excited by the voltage at the orders 1 and 5, where the paper fits    #
# splines to samples of it. The B-H curve keeps its last slope past its        #
# points. HPM_MAGNETISING=fixed uses the default of the package instead: a     #
# fixed admittance, its susceptance at the fundamental over `h` at harmonic    #
# `h`, from the same core data.                                                #
#                                                                              #
# A draft erratum to the paper, not yet reviewed by all authors, with the      #
# corrected tables, is in erratum_draft.pdf.                                   #
#                                                                              #
# DIFFERENCES FROM THE PAPER. In Tables V and VI the paper is wrong, and the   #
# results of this script are correct:                                          #
# - Table V: the paper omits the scaling of the susceptance of the two         #
#   capacitor banks with the harmonic order. It holds the susceptance at its   #
#   fundamental value, where that of a capacitor at order h is h times as      #
#   large. The correct voltages are in tab_5.csv: that at order 7 is higher    #
#   and that at order 13 lower than in the paper, as the parallel resonance    #
#   lies between the two. tab_5_paper.csv repeats the omission, see            #
#   `fixed_capacitors!`, only to show that it explains the paper: it gives the #
#   magnitudes of the paper, and its angles within a degree.                   #
# - Table VI: the magnetizing currents of the paper are in a wrong current     #
#   base and have the opposite sign. The base makes them too small by 10 √3,   #
#   i.e., 17, and the sign is that of the flux, see `magnetising_current`. At  #
#   the fundamental, the currents here are 19, 17 and 1.7 times those of the   #
#   paper. The last one points to a misprint: the 1.8e-5 of transformer 3 is   #
#   likely 1.8e-6. At the harmonics the ratio varies from 11 to 36, likely as  #
#   the paper has another fifth harmonic in the excitation voltage, see Table  #
#   V, and fits splines. The voltage bases are those of the buses, e.g., 155   #
#   and not 150 kV.                                                            #
# The other differences are small:                                             #
# - Table I: the paper cites its values from a handbook, they are printed next #
#   to those of the first three cores here.                                    #
# - Tables VII and VIII: THE FILTER IS HELD TO ITS RATING of 600 A in Table    #
#   IV, as the root mean square current over the fundamental and the           #
#   harmonics. The paper lists the rating but does not enforce it: its         #
#   equation (47) limits the current of the branches only. The harmonic        #
#   currents of the loads alone need about 640 A for the zero harmonic         #
#   voltages of its Table VIII. At 600 A the total harmonic distortion at bus  #
#   6 is 0.06 %, against 1.4 % without the filter. The fundamental reactive    #
#   power of the filter, about 2 A in the paper, is then practically zero: it  #
#   would take up part of the rating.                                          #
# The fundamental voltages are those of the paper in Tables V, VI and VIII.    #
#                                                                              #
# Changes to the input data:                                                   #
# - Bus 1 is the ideal slack of the paper: the short-circuit impedance of the  #
#   external system between the buses 0 and 1 of the data file is set to zero, #
#   up to 1e-6 pu.                                                             #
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
# v0.4.0 - on the v0.4.0 data, the transformer excitation as data, corrected   #
#          core of transformer 4                                               #
#          the ideal slack of the paper, case 1, every table and figure        #
################################################################################

using HarmonicPowerModels
using Ipopt, Plots, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

solver = HarmonicPowerModels.JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)

H    = [1, 3, 5, 7, 9, 13]
case = zero_sequence_standins!(read_case(joinpath(@__DIR__, "data", "industrial_network_hopf.m")))
nbr  = length(case["branch"])            # the xfmr rows follow the branch rows
for c in ("r", "x", "r0", "x0")          # the ideal slack at bus 1, see the header
    case["branch"][1][c] = 1e-6
end

# the B-H curve of the cores, symmetric through the origin
B⁺ = [0.144, 0.200, 0.260, 0.328, 0.400, 0.504, 0.600, 0.695, 1.528, 1.716, 1.776, 1.816, 1.828, 1.832, 1.845, 1.856, 1.860]
H⁺ = [3.000, 4.000, 5.000, 6.000, 7.000, 8.000, 9.000, 10.00, 20.00, 30.00, 40.00, 50.00, 60.00, 70.00, 80.00, 90.00, 100.0]
powercore = BHCurve(vcat(-reverse(B⁺), 0.0, B⁺), vcat(-reverse(H⁺), 0.0, H⁺))

cores = [TransformerExcitation(; transformer = nbr + 1, bh = powercore, l_core = 11.4, a_core = 0.5,   n_turns = 500),
         TransformerExcitation(; transformer = nbr + 2, bh = powercore, l_core = 8.0,  a_core = 0.2,   n_turns = 300),
         TransformerExcitation(; transformer = nbr + 3, bh = powercore, l_core = 3.1,  a_core = 0.07,  n_turns = 240),
         TransformerExcitation(; transformer = nbr + 4, bh = powercore, l_core = 1.0,  a_core = 0.005, n_turns = 240)]  # 0.001 in the paper, see the header

magnetising = get(ENV, "HPM_MAGNETISING", "voltage_dependent") == "fixed" ?
              FixedMagnetising() : VoltageDependentMagnetising([1, 5])

# COMPUTATION ##################################################################
"hold the susceptance of every capacitor bank of `data` at its value at the fundamental, as the paper did"
function fixed_capacitors!(data)
    us, n1 = units(network(data)), only(n for (n, h) in orders(data) if h == 1)
    for (u, s) in collect(us)
        s isa HarmonicPowerModels.Shunt || continue
        us[u] = HarmonicPowerModels.Shunt(; id = s.id, name = s.name, node = s.node, g = s.g, b = s.b[n1],
                                          status = s.status, ext = s.ext)
    end
    return data
end

# the filter at bus 6, rated 600 A at 690 V in Table IV, in pu, see the header
rated = 600.0
case["filter"][1]["c_rating"] = rated * sqrt(3) * only(b["baseKV"] for b in case["bus"] if b["bus_i"] == 6) / (1e3 * case["baseMVA"])

unfiltered = delete!(deepcopy(case), "filter")
data_1     = harmonic_data(unfiltered; harmonics = H, excitations = cores, magnetising)
data_1p    = fixed_capacitors!(harmonic_data(unfiltered; harmonics = H, excitations = cores, magnetising))
data_2     = harmonic_data(case; harmonics = H, excitations = cores, magnetising)
data_wo    = harmonic_data(case; harmonics = H)

case_1  = solve_hpf(data_1, solver)
case_1p = solve_hpf(data_1p, solver)
case_2  = solve_hopf(data_2, solver; objective = VoltageDistortion([6]))
case_wo = solve_hopf(data_wo, solver; objective = VoltageDistortion([6]))

println("case 1, harmonic power flow without active filter:       ", case_1["termination_status"])
println("case 1 with the capacitor banks of the paper:            ", case_1p["termination_status"])
println("case 2, harmonic optimal power flow with active filter:  ", case_2["termination_status"])
println("case 2 without magnetizing current:                      ", case_wo["termination_status"])

# RESULTS ######################################################################
index     = Dict(h => n for (n, h) in orders(data_1))       # the network index of every order
buses     = 1:8

"the phasor `key` of component `id` of the kind `kind` at the order `h`"
at(res, h, kind, id, key) = phasor(nw_solution(res, index[h])[kind]["$id"], key)

"the total harmonic distortion of the voltage at bus `i` [pu]"
distortion(res, i) = sqrt(sum(abs2(at(res, h, "node", i, "v")) for h in H if h != 1)) / abs(at(res, 1, "node", i, "v"))

"a unit of the type `T` in a solution, as its identifier"
unit_of_type(res, T) = only(u for (u, s) in nw_solution(res, index[1])["unit"] if s["type"] == T)

"print and write the bus voltages of `res`, Tables V and VIII: a voltage below 5e-4 pu has no angle"
function bus_voltages(name, title, res)
    shown = [1, 5, 7, 13]
    println("\n", title, "\n i", join(@sprintf("   |U%-2d|    ∠U%-2d  ", h, h) for h in shown), "    THD")
    for i in buses
        @printf("%2d", i)
        for h in shown
            v = at(res, h, "node", i, "v")
            abs(v) < 5e-4 ? @printf("   %.3f        -", abs(v)) : @printf("   %.3f  %7.2f", abs(v), rad2deg(angle(v)))
        end
        @printf("   %.1e\n", distortion(res, i))
    end
    write_csv(@__DIR__, name, ["bus"; ["$(q)_$h" for h in H for q in ("u_magn", "u_angl_deg")]; "thd"],
              [[i; [f(at(res, h, "node", i, "v")) for h in H for f in (abs, rad2deg ∘ angle)]; distortion(res, i)]
               for i in buses])
end

# Table I: the excitation current of the first three cores against the values the paper cites
cited   = Dict(3 => 0.20, 5 => 0.06, 7 => 0.02, 9 => 0.007, 11 => 0.003)
v_base  = Dict(Int(b["bus_i"]) => Float64(b["baseKV"]) for b in case["bus"])
primary = [Int(x["f_bus"]) for x in case["xfmr"]]
hs      = sort(collect(keys(cited)))
current(x, e, h_exc, h_out) = magnetising_current(cores[x], v_base[primary[x]], case["baseMVA"], h_exc, e, h_out)
content = [("cited in the paper", [cited[h] for h in hs])]
for x in 1:3, e in (1.0, 1.1)
    i = abs.(current(x, [e, 0.0], [1], [1; hs]))
    push!(content, (@sprintf("transformer %d at %.1f pu", x, e), i[2:end] ./ i[1]))
end
println("\nTable I: harmonic content of the excitation current, relative to the fundamental\n",
        rpad("harmonic number h", 26), join(@sprintf("%8d", h) for h in hs))
foreach(((name, c),) -> println(rpad(name, 26), join(@sprintf("%8.4f", x) for x in c)), content)
write_csv(@__DIR__, "tab_1.csv", ["source"; ["h_$h" for h in hs]], [[name; c] for (name, c) in content])

# Table III: the harmonic loads
hh    = setdiff(H, 1)
loads = [(b["bus_i"], b["Pd"], b["Qd"], [100 * s["nh_$h"] for h in hh])
         for (b, s) in zip(case["bus"], case["bus_harmonics"]) if b["Pd"] != 0 || b["Qd"] != 0]
println("\nTable III: harmonic loads\n bus  P [MW]  Q [Mvar]", join(@sprintf("  r_%-2d [%%]", h) for h in hh))
for (i, p, q, r) in loads
    @printf("%4d  %6.3f  %8.3f%s\n", i, p, q, join(@sprintf("  %8.0f", x) for x in r))
end
@printf(" sum  %6.3f  %8.3f\n", sum(l[2] for l in loads), sum(l[3] for l in loads))
write_csv(@__DIR__, "tab_3.csv", ["bus"; "p_mw"; "q_mvar"; ["r_$(h)_percent" for h in hh]],
          [[[Int(i); p; q; r] for (i, p, q, r) in loads];
           [["sum"; sum(l[2] for l in loads); sum(l[3] for l in loads); fill("", length(hh))]]])

# Table IV: the external system and the filter, rated 600 A at 690 V
s_max = sqrt(3) * v_base[6] * rated / 1e3
units_4 = [("external system (gen.)", 1, Inf, Inf, Inf), ("filter", 6, s_max, s_max, rated)]
println("\nTable IV: external system generator and filter data\nunit                    bus  Pmax [MW]  Qmax [Mvar]  I rated [A]")
foreach(u -> @printf("%-22s  %3d  %9.3f  %11.3f  %11.0f\n", u...), units_4)
write_csv(@__DIR__, "tab_4.csv", ["unit", "bus", "p_max_mw", "q_max_mvar", "i_rated_a"], units_4)

# Table V: case 1. tab_5.csv is the correct result. tab_5_paper.csv repeats the
# omission of the paper, the capacitor banks without the scaling with the order.
bus_voltages("tab_5.csv", "Table V, correct: case 1, bus voltages [pu/°], the capacitor banks scaled with the harmonic order", case_1)
bus_voltages("tab_5_paper.csv", "Table V, as in the paper, wrong: case 1, bus voltages [pu/°], the capacitor banks not scaled with the harmonic order", case_1p)

# Table VI: the excitation voltage is that behind the leakage of winding 1, and
# the magnetizing current that of the core under the excitation at the orders 1 and 5.
# The currents of the paper are wrong, in base and in sign, see the header.
function excitation(res, x, h)
    f = case["xfmr"][x]
    i = phasor(nw_solution(res, index[h])["edge"]["$(nbr + x)"]["terminal"]["1"], "i_term")
    return at(res, h, "node", primary[x], "v") - complex(f["r1"] * sqrt(h), f["xsc"] * h) * i
end
deg(z) = rad2deg(angle(z))
tab_6 = map(1:3) do x
    e1, e5 = excitation(case_1, x, 1), excitation(case_1, x, 5)
    (x, e1, e5, current(x, [real(e1), imag(e1), real(e5), imag(e5)], [1, 5], H))
end
println("\nTable VI, correct: excitation voltages and magnetizing currents [pu/°], those of the paper have a wrong base and sign\n x   |E1|    ∠E1   |E5|     |I1|    ∠I1",
        join(@sprintf("     |I%-2d|", h) for h in hh))
for (x, e1, e5, i) in tab_6
    @printf("%2d  %.3f %6.1f  %.3f  %.1e %6.1f%s\n", x, abs(e1), deg(e1), abs(e5), abs(i[1]), deg(i[1]),
            join(@sprintf("   %.1e", abs(y)) for y in i[2:end]))
end
write_csv(@__DIR__, "tab_6.csv", ["transformer"; "e_magn_1"; "e_angl_deg_1"; "e_magn_5"; "i_magn_1"; "i_angl_deg_1"; ["i_magn_$h" for h in hh]],
          [[x; abs(e1); deg(e1); abs(e5); abs(i[1]); deg(i[1]); abs.(i[2:end])] for (x, e1, e5, i) in tab_6])

# the power of the external system, and the harmonic currents it takes in case 1
for (name, res) in (("case 1", case_1), ("case 2", case_2), ("case 2 without magnetizing current", case_wo))
    g = nw_solution(res, index[1])["unit"][unit_of_type(res, "Generator")]
    @printf("\nexternal system, %s: %.5f %+.5fj pu", name, g["p_unit"], g["q_unit"])
end
println()
for (name, res) in (("case 1", case_1), ("case 1 with the capacitor banks of the paper", case_1p))
    i1 = Dict(h => -phasor(nw_solution(res, index[h])["edge"]["1"]["terminal"]["2"], "i_term") for h in H)
    println("\ncurrents into bus 1, ", name)
    foreach(h -> @printf("  h = %2d: %.4f %+.4fj pu\n", h, real(i1[h]), imag(i1[h])), (1, 5, 7, 13))
    @printf("  total harmonic distortion %.2f %%\n", 100 * sqrt(sum(abs2(i1[h]) for h in hh)) / abs(i1[1]))
end

# Table VII: the power the active filter consumes
println("\nTable VII: active and reactive power consumed by the active filter [pu], with and without magnetizing current\n",
        " "^8, join(@sprintf("%12s", "h=$h") for h in H))
tab_7 = [(name, q, [-nw_solution(res, index[h])["unit"][unit_of_type(res, "ActiveFilter")]["$(q)_unit"] for h in H])
         for (name, res) in (("with", case_2), ("w/o", case_wo)) for q in ("p", "q")]
foreach(((name, q, x),) -> println(rpad(name, 6), uppercase(q), " ", join(@sprintf("%12.2e", y) for y in x)), tab_7)
write_csv(@__DIR__, "tab_7.csv", ["magnetizing_current"; "power"; ["h_$h" for h in H]], [[name; q; x] for (name, q, x) in tab_7])

# Table VIII: case 2, and the current of the filter, at its rating
for (name, res) in (("with", case_2), ("without", case_wo))
    f = [nw_solution(res, index[h])["unit"][unit_of_type(res, "ActiveFilter")] for h in H]
    @printf("\nactive filter, %s magnetizing current: %.0f A root mean square, rated %.0f A\n", name,
            sqrt(sum(abs2(phasor(g, "i_unit")) for g in f)) * 1e5 / (sqrt(3) * v_base[6]), rated)
end
bus_voltages("tab_8.csv", "Table VIII: case 2, bus voltages [pu/°]", case_2)

# FIGURES ######################################################################
# Fig. 9: the B-H curve
b = range(-B⁺[end], B⁺[end]; length = 401)
write_csv(@__DIR__, "fig_9.csv", ["h_a_per_m", "b_t"], collect(zip(powercore.(b), b)))
fig_9 = plot(powercore.(b), b; PAPER..., color = :gray50, linewidth = 3, label = "", size = (520, 320),
             xlabel = "magnetic field intensity \$H\$ [A/m]", ylabel = "magnetic flux density \$B\$ [T]",
             xlims = (-105, 105), ylims = (-2.1, 2.1), xticks = -100:20:100, yticks = -2:0.5:2)
hline!(fig_9, [0.0]; color = :black, linewidth = 0.8, label = "")
vline!(fig_9, [0.0]; color = :black, linewidth = 0.8, label = "")
write_figure(@__DIR__, "fig_9.pdf", fig_9)

# Fig. 2: transformer 1 over half a period, under a purely fundamental excitation of 1 pu
core = cores[1]
ω    = 2pi * 50
Ê    = sqrt(2 / 3) * v_base[primary[1]]                                        # [kV]
B̂    = 1e3 * Ê / (core.a_core * core.n_turns * ω)                              # [T]
t    = range(0, 10; length = 201)                                             # [ms]
e_t  = [-Ê * cos(ω * τ / 1e3) for τ in t]
b_t  = [ B̂ * sin(ω * τ / 1e3) for τ in t]
h_t  = powercore.(b_t)
i_t  = core.l_core / core.n_turns .* h_t
write_csv(@__DIR__, "fig_2.csv", ["t_ms", "e_kv", "b_t", "h_a_per_m", "i_m_a"], collect(zip(t, e_t, b_t, h_t, i_t)))

line    = (; PAPER..., color = :black, label = "")
b_lim   = (0, 1.15 * B̂)
h_lim   = (0, 1.15 * maximum(h_t))
blank   = plot(; framestyle = :none)
panel_e = plot(t, e_t; line..., xlabel = "\$t\$ [ms]", ylabel = "\$e\$ [kV]")
panel_b = plot(t, b_t; line..., ylims = b_lim, xlabel = "\$t\$ [ms]", ylabel = "\$B\$ [T]")
panel_c = plot(powercore.(range(0, b_lim[2]; length = 201)), range(0, b_lim[2]; length = 201); line..., xlims = h_lim,
               ylims = b_lim, xlabel = "\$H\$ [A/m]", ylabel = "\$B\$ [T]", title = "B-H curve")
panel_h = plot(h_t, t; line..., xlims = h_lim, yflip = true, xlabel = "\$H\$ [A/m]", ylabel = "\$t\$ [ms]")
panel_i = plot(i_t, t; line..., xlims = (0, 1.15 * maximum(i_t)), yflip = true, xlabel = "\$i^{\\mathrm{m}}\$ [A]", ylabel = "\$t\$ [ms]")
fig_2   = plot(panel_e, blank, blank, panel_b, panel_c, blank, blank, panel_h, panel_i; layout = (3, 3), size = (820, 640))
write_figure(@__DIR__, "fig_2.pdf", fig_2)
println("\ntables and figures written to output/")
