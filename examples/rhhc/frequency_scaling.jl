################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Robust harmonic hosting capacity (rhhc paper), harmonics with uncertain      #
# current angles: the frequency scaling of the fundamental parameters, Fig.    #
# fig:scaling. Network model (iv), i.e., the 33 kV cables and the 132 kV lines #
# computed by LineCableModels from the register in data/register over all 23   #
# physical inputs, with N = 21 diode bridges, the characteristic harmonics 5   #
# to 25, exact moments and the Gaussian risk factor at ε = 0.05, against the   #
# scaling rule of the lumped line, the resistance times √h and the reactance   #
# and susceptance times h, applied to its nominal 50 Hz π-sections:            #
#   (a) the series resistance and reactance of the exact π-section over the    #
#       full route, i.e., z l sinh(γl)/(γl), of a 500 mm² cable (branch 17)    #
#       and a Lion line (branch 1) at the nominal point,                       #
#       physical relative to the rule, from h = 1 to 25 in steps of 0.05, and  #
#       the zero-sequence resistance at h = 15 relative to h = 1,              #
#   (b) the driving-point impedance at bus 3 of the positive-sequence network, #
#       physical and scaled, from h = 2 to 26 in steps of 0.05, see            #
#       `impedance_matrix`,                                                    #
#   (c) the nominal hosting capacity of the scaled model and the violation of  #
#       its allocation on the physical model at the nominal point, and         #
#   (d) the robust hosting capacity over the R, L and C factor intervals of    #
#       each family, `FACTORS`, applied to the scaled model and to the nominal #
#       frequency response of LineCableModels, each checked on the physical    #
#       model at 1024 random points of its box, against the physical robust    #
#       hosting capacity.                                                      #
#                                                                              #
# Output: the tables, and Fig. 4 of the paper in output/fig_scaling.pdf, drawn #
# from output/fig_scaling_a.csv and output/fig_scaling_b.csv; (c) and (d),     #
# text in the paper, in output/scaling.csv.                                    #
# Paper results: the cases ieee30-full-exact, ieee30-full-exact-scaled and     #
# ieee30-full-exact-factor and findings.jl of archive/lcm in the fork          #
# amaurigmartins/HarmonicPowerModels.jl, branch feat/lcm-archive               #
# (examples/rhhc-variants at tag archive/examples-v0.4).                       #
#                                                                              #
# Run time: 3 minutes with `julia -t 10` on an Apple M5.                       #
#                                                                              #
# Changes to the input data: data/ieee30_cables_mv.m is the IEEE 30-bus system #
# of the shhc paper without line charging and with its 33 kV lines as cables,  #
# see its header, with the route length, product and formation of every line.  #
# The operating point is that of this case, an optimal power flow with the     #
# buses in [0.94, 1.05] pu and the reactive limits of every generator lifted,  #
# see `operating_point`, kept as the dispatch of the network model, see        #
# `dispatch!`. The network model then                                          #
#   a) writes the vector groups and earthing of the transformers, `WINDINGS`,  #
#      as network_models.jl, and                                               #
#   b) replaces the fundamental π-section of every line of the register by the #
#      nominal positive-sequence π-section of LineCableModels.                 #
# The factor intervals of `FACTORS` are the hull of the positive-sequence      #
# ratios of R, L and C to their nominal values over the box and the            #
# frequencies of the case, per family, from                                    #
# data/surrogate/ieee30-full-exact.toml of that archive (its reduce.jl).       #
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

H        = [5, 7, 11, 13, 17, 19, 23, 25]
N        = 21
REGISTER = joinpath(@__DIR__, "data", "register")
DIODE    = converter_angles(joinpath(@__DIR__, "data", "converter_angles.toml"); harmonics = H)["diode"]
angles   = AngleUncertainty(; support = DIODE.support, shape = DIODE.shape)
moments  = ExactMoments()
bound    = GaussianBound(0.05)
FULL     = [:Rscreen_U33, :theta_ACSR, :eps_semicon_U33, :t_ins_U33, :rho_EARTH, :t_sc1_U33, :eps_U33,
            :ambient_O132, :R20_U33, :rho_aluminium_ACSR, :lay_outer_ACSR, :lay_inner_ACSR, :theta_U33,
            :d_steel_ACSR, :diameter_O132, :rho_steel_ACSR, :mu_steel_ACSR, :rho_steel_O132, :d_c_U33,
            :t_sc2_U33, :mu_steel_O132, :t_jkt_U33, :d_aluminium_ACSR]

# a) the transformers, branch => (vector group, earthed from, earthed to, earthing resistance from [Ω], to [Ω])
WINDINGS = Dict(11 => ("Yy0",  1, 0, 0.0,   0.0),     # bus 6 to the star point 9, 132 kV winding
                12 => ("Yy0",  1, 1, 0.0,   19.05),
                13 => ("Yd11", 0, 0, 0.0,   0.0),     # star point 9 to the condenser at bus 11
                14 => ("Yy0",  0, 1, 0.0,   19.05),   # star point 9 to bus 10, 33 kV winding
                15 => ("Yy0",  1, 1, 0.0,   19.05),
                16 => ("Yd11", 1, 0, 19.05, 0.0),     # bus 12 to the condenser at bus 13
                36 => ("Yy0",  1, 1, 0.0,   19.05))

# the factor intervals of R, L and C per family, name => (nominal, lower, upper)
FACTORS = [:kR_ACSR => (1.0, 0.8623096825708542, 1.2682189163872188),
           :kL_ACSR => (1.0, 0.9962618928782407, 1.005315726528468),
           :kC_ACSR => (1.0, 0.9981387764625804, 1.0018618771950403),
           :kR_U33  => (1.0, 0.9031342364062734, 1.2323618743221811),
           :kL_U33  => (1.0, 0.9205434341153378, 1.1543234302904137),
           :kC_U33  => (1.0, 0.8324072347466095, 1.1052049853966204)]

source = read_case(joinpath(@__DIR__, "data", "ieee30_cables_mv.m"))
fp0    = operating_point(source, ipopt; vmin = 0.94, lift_q = :all)

case  = windings!(deepcopy(source), WINDINGS)
lines = register_lines(REGISTER, case, source["branch_line"], FULL)
nominal_fundamental!(case, lines)
st = source_study(case, N; harmonics = [1; H], line_models = lines.lines(nominal_point(lines.box)))
dispatch!(st.case, fp0, source)
fp = fundamental_point(harmonic_data(st.case; harmonics = [1]), ipopt; problem = HarmonicPowerFlowProblem)

nominal_models = lines.lines(nominal_point(lines.box))
family(b)      = startswith(only(r["line"] for r in source["branch_line"] if r["branch"] == b), "U33") ? :U33 : :ACSR
factor_box     = ParameterBox(FACTORS...)
k(p, name, b)  = getproperty(p, Symbol(name, "_", family(b)))

# the lumped lines of the nominal 50 Hz π-sections, scaled by the factors
scaled = UncertainLines(factor_box,
    p -> Dict(b => ScaledLine(LumpedLine(); r = k(p, :kR, b), x = k(p, :kL, b), b = k(p, :kC, b))
              for b in keys(nominal_models)))
# the nominal frequency response of LineCableModels, scaled by the factors
function scale(zy, p, b)
    return (z = complex(k(p, :kR, b) * real(zy.z), k(p, :kL, b) * imag(zy.z)),
            y = complex(real(zy.y), k(p, :kC, b) * imag(zy.y)))
end
factor = UncertainLines(factor_box,
    p -> Dict(b => PerLengthLine((f, s) -> scale(m.zy(f, s), p, b), m.length, m.z_base; f1 = m.f1)
              for (b, m) in nominal_models))

magnitudes(res) = res["solution"]["i_unit_magn"]

# (a) the series resistance and reactance of the exact π-section over the full
# route, physical relative to the rule
function series(b, h, seq)
    m  = nominal_models[b]
    zy = m.zy(50.0h, seq)
    gl = sqrt(zy.z * zy.y) * m.length
    return zy.z * m.length * sinh(gl) / gl
end
branch_rows = Any[]
for h in 1.0:0.05:25.0
    ratios = map((17, 1)) do b
        z1, zh = series(b, 1.0, PositiveSequence()), series(b, h, PositiveSequence())
        (real(zh) / (real(z1) * sqrt(h)), imag(zh) / (imag(z1) * h))
    end
    push!(branch_rows, (h, ratios[1]..., ratios[2]...))
end
r0(b, h) = real(series(b, h, ZeroSequence()))

# (b) the driving-point impedance at bus 3 of the positive-sequence network
SCAN    = 2.0:0.05:26.0
scan(m) = [abs(impedance_matrix(st.case, fp, h; line_models = m)[3, 3]) for h in SCAN]
z_phys, z_scaled = scan(nominal_models), scan(Dict{Int,AbstractLineModel}())

# (c) and (d) the hosting capacity
rs      = RobustSetup(st.data, fp, angles, lines; moments, bound)
pos     = rs.rhs .> 0
nom_l   = nominal_capacity(st.data, fp, angles, lines, conic; moments, bound)
nom_s   = nominal_capacity(st.data, fp, angles, scaled, conic; moments, bound)
g_s     = hosting_decision(rs, nom_s["master_solution"]["i_unit_magn"])
viol_s  = maximum(point_violations(rs, nominal_latent(lines.box), g_s)[pos])
rob_l   = solve_rhhc(rs, conic; posterior = 1024)
rob_s   = solve_rhhc(RobustSetup(st.data, fp, angles, scaled; moments, bound), conic)
rob_f   = solve_rhhc(RobustSetup(st.data, fp, angles, factor; moments, bound), conic)
check_s = posterior_check(rs, magnitudes(rob_s); n = 1024)
check_f = posterior_check(rs, magnitudes(rob_f); n = 1024)

# RESULTS ######################################################################
println("(a) exact π-section, physical relative to the rule R √h, X h, positive sequence")
@printf("%6s %8s %8s %8s %8s\n", "h", "R cable", "X cable", "R line", "X line")
for row in branch_rows
    isinteger(row[1]) && @printf("%6.2f %8.4f %8.4f %8.4f %8.4f\n", row...)
end
@printf("zero-sequence R(15) / R(1): cable %.2f, line %.2f, √15 = %.2f\n",
        r0(17, 15) / r0(17, 1), r0(1, 15) / r0(1, 1), sqrt(15))

println("\n(b) driving-point impedance at bus 3 [pu]")
@printf("%4s %12s %12s\n", "h", "physical", "scaled")
for (h, zp, zs) in zip(SCAN, z_phys, z_scaled)
    isinteger(h) && @printf("%4.0f %12.6e %12.6e\n", h, zp, zs)
end

println("\n(c) nominal hosting capacity")
@printf("physical %.6f, scaled %.6f (%+.1f %%), the scaled allocation on the physical model: violation %+.2e\n",
        nom_l["upper_bound"], nom_s["upper_bound"], 100(nom_s["upper_bound"] / nom_l["upper_bound"] - 1), viol_s)

println("\n(d) robust hosting capacity, checked on the physical model at 1024 random points")
@printf("%-22s %10s %8s %s\n", "model", "robust", "vs phys.", "physical check")
@printf("%-22s %10.6f %8s posterior worst %+.2e, violated at %.1f %%, %s\n", "physical", rob_l["lower_bound"], "",
        rob_l["posterior"].max_violation, 100rob_l["posterior"].violated_fraction, rob_l["signed_off"] ? "signed off" : "NOT signed off")
for (name, r, c) in (("factors, scaled", rob_s, check_s), ("factors, LCM response", rob_f, check_f))
    @printf("%-22s %10.6f %+7.1f%% worst %+.2e, violated at %.1f %%, %s\n", name, r["lower_bound"],
            100(r["lower_bound"] / rob_l["lower_bound"] - 1), c.max_violation, 100c.violated_fraction,
            r["signed_off"] ? "signed off" : "NOT signed off")
end

write_csv(@__DIR__, "fig_scaling_a.csv", ("h", "R_cable", "X_cable", "R_line", "X_line"),
          ((@sprintf("%.2f", row[1]), (@sprintf("%.6f", x) for x in row[2:end])...) for row in branch_rows))
write_csv(@__DIR__, "fig_scaling_b.csv", ("h", "physical_pu", "scaled_pu"),
          ((@sprintf("%.2f", h), @sprintf("%.6e", zp), @sprintf("%.6e", zs)) for (h, zp, zs) in zip(SCAN, z_phys, z_scaled)))
write_csv(@__DIR__, "scaling.csv", ("quantity", "value"),
          ((q, @sprintf("%.8e", v)) for (q, v) in
           (("nominal_physical", nom_l["upper_bound"]), ("nominal_scaled", nom_s["upper_bound"]),
            ("scaled_violation_on_physical", viol_s), ("robust_physical", rob_l["lower_bound"]),
            ("robust_factors_scaled", rob_s["lower_bound"]), ("robust_factors_lcm", rob_f["lower_bound"]),
            ("factors_scaled_violated_fraction", check_s.violated_fraction),
            ("factors_lcm_violated_fraction", check_f.violated_fraction),
            ("zero_sequence_R15_to_R1_cable", r0(17, 15) / r0(17, 1)),
            ("zero_sequence_R15_to_R1_line", r0(1, 15) / r0(1, 1)))))

style = (; PAPER..., xlabel = "harmonic order \$h\$", legend = :outertop, legend_columns = 2)
pa = plot([1, 25], [1, 1]; style..., color = :gray70, label = "", xlims = (1, 25), ylims = (0.2, 1.5),
          xticks = [1; 5:5:25], ylabel = "ratio [-]", title = "(a) physical relative to the rule")
for (k, label, look) in ((2, "R cable", :solid), (3, "X cable", :dash), (4, "R line", :dot), (5, "X line", :dashdot))
    plot!(pa, first.(branch_rows), getindex.(branch_rows, k); color = :black, linestyle = look, label)
end
pb = plot([23, 23], [0.05, 30]; style..., color = :gray70, label = "", yscale = :log10, xlims = (2, 26), ylims = (0.05, 30),
          yticks = decades(-1:1), xticks = 5:5:25, ylabel = "\$|Z_{h,33}|\$ [pu]", title = "(b) impedance at bus 3")
plot!(pb, SCAN, z_phys; color = :black, label = "physical")
plot!(pb, SCAN, z_scaled; color = :black, linestyle = :dash, label = "scaled")
write_figure(@__DIR__, "fig_scaling.pdf",
             plot(pa, pb; layout = (1, 2), size = (700, 310), bottom_margin = 5Plots.mm, left_margin = 4Plots.mm))
