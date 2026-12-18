################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Robust harmonic hosting capacity (rhhc paper), zero-sequence harmonics and   #
# transformer earthing, Fig. fig:zero_sequence. Network model (iii), i.e., the #
# 33 kV cables and the 132 kV lines computed by LineCableModels from the       #
# register in data/register over 4 uncertain inputs, with N = 21 harmonic      #
# units at every order from 2 to 50, including the 16 zero-sequence orders,    #
# without recombination: the unit contributions align in the worst case, so    #
# the angles of the units and the risk factor do not act. Five variants differ #
# only in the windings and earthing of the transformers with a 33 kV winding:  #
#   (a) YNyn0, the 33 kV stars solidly earthed,                                #
#   (b) YNyn0, the 33 kV stars earthed through 19.05 Ω (1 kA), i.e.,           #
#       model (iii),                                                           #
#   (c) Dyn11, the delta on the 132 kV side and the 33 kV stars as in (b),     #
#   (d) YNd11, the delta on the 33 kV side, the 33 kV star of the condenser    #
#       step-up unearthed, and                                                 #
#   (e) YNy0, every 33 kV star unearthed.                                      #
# Per variant, the nominal and the robust hosting capacity per harmonic and    #
# their totals per sequence, and the a posteriori check on 256 random points   #
# of the box.                                                                  #
#                                                                              #
# Output: the tables, and Fig. 1 of the paper in output/fig_zero_sequence.pdf, #
# drawn from output/fig_zero_sequence.csv. Paper results: the cases            #
# ieee30-zs-ynyn-solid, ieee30-zs-ynyn-resistance, ieee30-zs-dyn,              #
# ieee30-zs-ynd and ieee30-zs-unearthed of archive/lcm in the fork             #
# amaurigmartins/HarmonicPowerModels.jl, branch feat/lcm-archive               #
# (examples/rhhc-variants at tag archive/examples-v0.4).                       #
#                                                                              #
# Run time: 17 minutes with `julia -t 10` on an Apple M5.                      #
#                                                                              #
# Changes to the input data: data/ieee30_cables_mv.m is the IEEE 30-bus system #
# of the shhc paper without line charging and with its 33 kV lines as cables,  #
# see its header, with the route length, product and formation of every line.  #
# The operating point is that of this case, an optimal power flow with the     #
# buses in [0.94, 1.05] pu and the reactive limits of every generator lifted,  #
# see `operating_point`, kept as the dispatch of every variant, see            #
# `dispatch!`. Every variant then                                              #
#   a) writes the vector groups and earthing of the transformers of its row of #
#      `VARIANTS`, the three-winding unit at bus 6 as the branches 11 and 14   #
#      to its star point, bus 9, which earths its windings in the zero         #
#      sequence (`star_point`),                                                #
#   b) writes the zero-sequence impedance of the generators, `GENERATORS`:     #
#      each connects through a YNd step-up of 0.12 pu on 0.2 times its         #
#      short-circuit power at X/R = 40, and the synchronous condensers at      #
#      buses 11 and 13 sit behind their own delta step-ups (branches 13 and    #
#      16), so their zero sequence is open, and                                #
#   c) replaces the fundamental π-section of every line of the register by the #
#      nominal positive-sequence π-section of LineCableModels.                 #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - one self-contained script per subsection, the lines read from the   #
#          register by the LineCableModels extension                           #
################################################################################

using HarmonicPowerModels, LineCableModels
using Clarabel, Ipopt, Plots, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

rhhc_session!()

const JuMP = HarmonicPowerModels.JuMP

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0, "sb" => "yes")
conic = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

H        = collect(2:50)
N        = 21
REGISTER = joinpath(@__DIR__, "data", "register")
NAMES    = [:R20_U33, :eps_U33, :t_ins_U33, :rho_EARTH]
moments  = WorstCaseMoments()
bound    = GaussianBound(0.05)
# the angles do not act in the worst case: the diode bridge where its table has the order, a point elsewhere
DIODE    = converter_angles(joinpath(@__DIR__, "data", "converter_angles.toml");
                            harmonics = [5, 7, 11, 13, 17, 19, 23, 25])["diode"]
angles   = AngleUncertainty(; support = Dict(h => get(DIODE.support, h, (0.0, 0.0)) for h in H), shape = DIODE.shape)

# a) the transformers per variant, branch => (vector group, earthed from, earthed to, earthing resistance from [Ω], to [Ω])
VARIANTS = [
    ("(a)", Dict(11 => ("Yy0", 1, 0, 0.0, 0.0), 12 => ("Yy0", 1, 1, 0.0, 0.0), 13 => ("Yd11", 0, 0, 0.0, 0.0),
                 14 => ("Yy0", 0, 1, 0.0, 0.0), 15 => ("Yy0", 1, 1, 0.0, 0.0), 16 => ("Yd11", 1, 0, 0.0, 0.0),
                 36 => ("Yy0", 1, 1, 0.0, 0.0))),
    ("(b)", Dict(11 => ("Yy0", 1, 0, 0.0, 0.0), 12 => ("Yy0", 1, 1, 0.0, 19.05), 13 => ("Yd11", 0, 0, 0.0, 0.0),
                 14 => ("Yy0", 0, 1, 0.0, 19.05), 15 => ("Yy0", 1, 1, 0.0, 19.05), 16 => ("Yd11", 1, 0, 19.05, 0.0),
                 36 => ("Yy0", 1, 1, 0.0, 19.05))),
    ("(c)", Dict(11 => ("Dy11", 0, 0, 0.0, 0.0), 12 => ("Dy11", 0, 1, 0.0, 19.05), 13 => ("Yd11", 0, 0, 0.0, 0.0),
                 14 => ("Yy0", 0, 1, 0.0, 19.05), 15 => ("Dy11", 0, 1, 0.0, 19.05), 16 => ("Yd11", 1, 0, 19.05, 0.0),
                 36 => ("Dy11", 0, 1, 0.0, 19.05))),
    ("(d)", Dict(11 => ("Yy0", 1, 0, 0.0, 0.0), 12 => ("Yd11", 1, 0, 0.0, 0.0), 13 => ("Yd11", 0, 0, 0.0, 0.0),
                 14 => ("Yd11", 0, 0, 0.0, 0.0), 15 => ("Yd11", 1, 0, 0.0, 0.0), 16 => ("Yd11", 0, 0, 0.0, 0.0),
                 36 => ("Yd11", 1, 0, 0.0, 0.0))),
    ("(e)", Dict(11 => ("Yy0", 1, 0, 0.0, 0.0), 12 => ("Yy0", 1, 0, 0.0, 0.0), 13 => ("Yd11", 0, 0, 0.0, 0.0),
                 14 => ("Yy0", 0, 0, 0.0, 0.0), 15 => ("Yy0", 1, 0, 0.0, 0.0), 16 => ("Yd11", 0, 0, 0.0, 0.0),
                 36 => ("Yy0", 1, 0, 0.0, 0.0)))]
STAR_POINT = 9

# b) the zero-sequence impedance of the generators [pu], gen row => (rsc0, xsc0), Inf: open
GENERATORS = Dict(1 => (0.00075, 0.03),   # 0.12 pu on 400 MVA, Ssc = 2 GVA, X/R = 40
                  2 => (0.00075, 0.03),
                  3 => (0.0075,  0.3),    # 0.12 pu on 40 MVA, Ssc = 200 MVA, X/R = 40
                  4 => (0.0075,  0.3),
                  5 => (0.0,     Inf),    # condenser behind branch 13
                  6 => (0.0,     Inf))    # condenser behind branch 16

source = read_case(joinpath(@__DIR__, "data", "ieee30_cables_mv.m"))
fp0    = operating_point(source, ipopt; vmin = 0.94, lift_q = :all)

"the variant of the transformer windings `table`, with its operating point"
function study(table)
    case = windings!(deepcopy(source), table)
    case["bus_harmonics"][findfirst(b -> Int(b["bus_i"]) == STAR_POINT, case["bus"])]["star_point"] = 1
    for (g, (rsc0, xsc0)) in GENERATORS
        case["gen_sc"][g]["rsc0"], case["gen_sc"][g]["xsc0"] = rsc0, xsc0
    end
    lines = register_lines(REGISTER, case, source["branch_line"], NAMES)
    nominal_fundamental!(case, lines)
    st = source_study(case, N; harmonics = [1; H], line_models = lines.lines(nominal_point(lines.box)))
    dispatch!(st.case, fp0, source)
    fp = fundamental_point(harmonic_data(st.case; harmonics = [1]), ipopt; problem = HarmonicPowerFlowProblem)
    return (; st..., fp, lines)
end

SEQUENCES = (PositiveSequence(), NegativeSequence(), ZeroSequence())
total(I, seq) = sum((I[h] for h in H if harmonic_sequence(h) == seq); init = 0.0)

results = Any[]
for (name, table) in VARIANTS
    st  = study(table)
    nom = nominal_capacity(st.data, st.fp, angles, st.lines, conic; moments, bound)
    rs  = RobustSetup(st.data, st.fp, angles, st.lines; moments, bound)
    t   = @elapsed rob = solve_rhhc(rs, conic; posterior = 256)
    push!(results, (; name, nominal = nom["master_solution"]["i_unit_magn"], robust = rob["solution"]["i_unit_magn"],
                    total_nominal = nom["upper_bound"], rob, t))
end

# RESULTS ######################################################################
@printf("%-8s %10s %10s %5s %6s %10s %9s %s\n", "variant", "nominal", "robust", "iter", "time", "posterior",
        "violated", "signed off")
for r in results
    pr = r.rob["posterior"]
    @printf("%-8s %10.6f %10.6f %5d %6.0f %+10.2e %8.1f%% %s\n", r.name, r.total_nominal, r.rob["lower_bound"],
            r.rob["iterations"], r.t, pr.max_violation, 100pr.violated_fraction, r.rob["signed_off"])
end
println("\nper sequence, Σ_h I_h nominal → robust [pu]")
for r in results
    @printf("%-8s %s\n", r.name, join((@sprintf("%s %.6f → %.6f", nameof(typeof(s)), total(r.nominal, s), total(r.robust, s))
                                       for s in SEQUENCES), ", "))
end
println("\nrobust hosting capacity per harmonic [pu]")
@printf("%4s%s\n", "h", join((@sprintf("%13s", r.name) for r in results)))
for h in H
    @printf("%4d%s\n", h, join((@sprintf("%13.6e", r.robust[h]) for r in results)))
end

write_csv(@__DIR__, "fig_zero_sequence.csv",
          ["h"; "sequence"; [k * r.name for r in results for k in ("nominal_pu ", "robust_pu ")]],
          ([h; nameof(typeof(harmonic_sequence(h)));
            [@sprintf("%.8e", x[h]) for r in results for x in (r.nominal, r.robust)]] for h in H))

LOOKS = [(linestyle = :solid, marker = :circle, markercolor = :white), (linestyle = :dash, marker = :square, markercolor = :black),
         (linestyle = :dot, marker = :utriangle, markercolor = :black), (linestyle = :dashdot, marker = :diamond, markercolor = :black),
         (linestyle = :dashdotdot, marker = :xcross, markercolor = :black)]
plt = plot(; PAPER..., yscale = :log10, xlims = (1.5, 50.5), ylims = (3e-5, 4e-3), yticks = decades(-4:-3),
           xticks = [2; 5:5:50], xlabel = "harmonic order \$h\$", ylabel = "hosting capacity \$I_{h}\$ [pu]",
           legend = :outertop, legend_columns = 5, size = (640, 290), bottom_margin = 4Plots.mm, left_margin = 4Plots.mm)
for h in H
    harmonic_sequence(h) == ZeroSequence() &&
        vspan!(plt, [h - 0.5, h + 0.5]; color = :gray, alpha = 0.25, linewidth = 0, label = "")
end
for (r, look) in zip(results, LOOKS)
    plot!(plt, H, [r.robust[h] for h in H]; color = :black, look..., markersize = 2.5,
          label = @sprintf("%s %.1f", r.name, 1e3sum(values(r.robust))))
end
write_figure(@__DIR__, "fig_zero_sequence.pdf", plt)
