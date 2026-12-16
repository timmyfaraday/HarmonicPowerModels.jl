################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Robust harmonic hosting capacity (rhhc paper), harmonics with uncertain      #
# current angles: the network models, Fig. fig:ieee30_physical, and the        #
# computational tractability. The IEEE 30-bus system with N = 21 diode         #
# bridges, the characteristic harmonics 5 to 25, exact moments and the         #
# Gaussian risk factor at ε = 0.05, its lines computed by LineCableModels from #
# the register in data/register, for the four network models of the paper:     #
#   (i)   a placeholder 630 mm² cable for every 33 kV link, 4 uncertain        #
#         inputs,                                                              #
#   (ii)  the four cable sizes, 4 uncertain inputs (resistance, insulation     #
#         thickness, permittivity and earth resistivity),                      #
#   (iii) as (ii) with the 132 kV lines modelled physically, and               #
#   (iv)  as (iii) with all 23 physical inputs.                                #
# In (i) and (ii) the 132 kV lines are those of the case, without charging.    #
# Per model, the nominal stochastic and the robust hosting capacity, their     #
# ratio in total and per harmonic, the iterations, time and a posteriori check #
# on 1024 random points of the box. For model (iv) also the robust hosting     #
# capacity without the sign-predicted corners, and the worst violation at the  #
# corners of both solutions.                                                   #
#                                                                              #
# Output: the tables, also in output/network_models.csv and                    #
# output/network_models_per_harmonic.csv. Paper results: the cases             #
# ieee30-tom-exact, ieee30-u33-exact, ieee30-physical-exact and                #
# ieee30-full-exact of archive/lcm (examples/rhhc-variants at tag              #
# archive/examples-v0.4).                                                      #
#                                                                              #
# Run time: 10 minutes with `julia -t 10` on an Apple M5, of which 6 for the   #
# solution without the corners.                                                #
#                                                                              #
# Changes to the input data: data/ieee30_cables_mv.m is the IEEE 30-bus system #
# of the shhc paper without line charging and with its 33 kV lines as cables,  #
# see its header, with the route length, product and formation of every line.  #
# The operating point is that of this case, an optimal power flow with the     #
# buses in [0.94, 1.05] pu and the reactive limits of every generator lifted,  #
# see `operating_point`, kept as the dispatch of every network model, see      #
# `dispatch!`. Every network model then                                        #
#   a) writes the vector groups and earthing of the transformers, `WINDINGS`:  #
#      YNyn0 for the 132/33 kV units, their 33 kV stars earthed through        #
#      19.05 Ω, i.e., a 33 kV earth fault limited to 1 kA, YNd11 for the       #
#      condenser step-up units, and the three-winding unit at bus 6 as the     #
#      branches 11 and 14 to its star point, bus 9, and                        #
#   b) replaces the fundamental π-section of every line of the register by the #
#      nominal positive-sequence π-section of LineCableModels.                 #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - one self-contained script per subsection, the lines read from the   #
#          register by the LineCableModels extension                           #
################################################################################

using HarmonicPowerModels, LineCableModels
using Clarabel, Ipopt, Printf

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

# a) the transformers, branch => (vector group, earthed from, earthed to, earthing resistance from [Ω], to [Ω])
WINDINGS = Dict(11 => ("Yy0",  1, 0, 0.0,   0.0),     # bus 6 to the star point 9, 132 kV winding
                12 => ("Yy0",  1, 1, 0.0,   19.05),
                13 => ("Yd11", 0, 0, 0.0,   0.0),     # star point 9 to the condenser at bus 11
                14 => ("Yy0",  0, 1, 0.0,   19.05),   # star point 9 to bus 10, 33 kV winding
                15 => ("Yy0",  1, 1, 0.0,   19.05),
                16 => ("Yd11", 1, 0, 19.05, 0.0),     # bus 12 to the condenser at bus 13
                36 => ("Yy0",  1, 1, 0.0,   19.05))

source = read_case(joinpath(@__DIR__, "data", "ieee30_cables_mv.m"))
fp0    = operating_point(source, ipopt; vmin = 0.94, lift_q = :all)

cables = filter(r -> r["formation"] == "trefoil", source["branch_line"])
FULL   = [:Rscreen_U33, :theta_ACSR, :eps_semicon_U33, :t_ins_U33, :rho_EARTH, :t_sc1_U33, :eps_U33,
          :ambient_O132, :R20_U33, :rho_aluminium_ACSR, :lay_outer_ACSR, :lay_inner_ACSR, :theta_U33,
          :d_steel_ACSR, :diameter_O132, :rho_steel_ACSR, :mu_steel_ACSR, :rho_steel_O132, :d_c_U33,
          :t_sc2_U33, :mu_steel_O132, :t_jkt_U33, :d_aluminium_ACSR]
MODELS = [
    ("(i)",   [merge(r, Dict("line" => "TOM-630", "formation" => "trefoil-tom")) for r in cables],
              [:eps_xlpe_TOM, :t_xlpe_TOM, :r_core_TOM, :rho_EARTH]),
    ("(ii)",  cables,                [:R20_U33, :eps_U33, :t_ins_U33, :rho_EARTH]),
    ("(iii)", source["branch_line"], [:R20_U33, :eps_U33, :t_ins_U33, :rho_EARTH]),
    ("(iv)",  source["branch_line"], FULL)]

"the network model of the lines `rows` over the box of `names`, with its operating point"
function study(rows, names)
    case  = windings!(deepcopy(source), WINDINGS)
    lines = register_lines(REGISTER, case, rows, names)
    nominal_fundamental!(case, lines)
    st = source_study(case, N; harmonics = [1; H], line_models = lines.lines(nominal_point(lines.box)))
    dispatch!(st.case, fp0, source)
    fp = fundamental_point(harmonic_data(st.case; harmonics = [1]), ipopt; problem = HarmonicPowerFlowProblem)
    return (; st..., fp, lines)
end

magnitudes(res) = res["solution"]["i_unit_magn"]

"the worst violation of the robust solution `res` of `rs` at the latent points `corners`"
function corner_violation(rs, res, corners)
    pos = rs.rhs .> 0
    g   = hosting_decision(rs, magnitudes(res))
    return maximum(maximum(point_violations(rs, ξ, g)[pos]) for ξ in corners)
end

rows, per_h = Any[], Any[]
for (name, lines_of, names) in MODELS
    st  = study(lines_of, names)
    nom = nominal_capacity(st.data, st.fp, angles, st.lines, conic; moments, bound)
    rs  = RobustSetup(st.data, st.fp, angles, st.lines; moments, bound)
    t   = @elapsed rob = solve_rhhc(rs, conic; posterior = 1024)
    push!(rows, (name, "with corners", nom["upper_bound"], rob, t))
    for h in H
        push!(per_h, (name, h, magnitudes(rob)[h] / nom["master_solution"]["i_unit_magn"][h]))
    end
    if name == "(iv)"
        t0 = @elapsed rob0 = solve_rhhc(rs, conic; posterior = 1024, corners = false)
        push!(rows, (name, "without corners", nom["upper_bound"], rob0, t0))
        corners = rob["dictionary"].points[rob["dictionary"].labels .== :corner]
        @printf("model (iv): %d sign-predicted corners; worst violation at the corners %+.2e with them, %+.2e without\n",
                length(corners), corner_violation(rs, rob, corners), corner_violation(rs, rob0, corners))
    end
end

# RESULTS ######################################################################
@printf("%-6s %-16s %10s %10s %7s %5s %8s %10s %9s %s\n", "model", "dictionary", "nominal", "robust",
        "ratio", "iter", "time [s]", "posterior", "violated", "signed off")
for (name, dict, nom, rob, t) in rows
    pr = rob["posterior"]
    @printf("%-6s %-16s %10.6f %10.6f %7.3f %5d %8.0f %+10.2e %8.1f%% %s\n", name, dict, nom, rob["lower_bound"],
            rob["lower_bound"] / nom, rob["iterations"], t, pr.max_violation, 100pr.violated_fraction, rob["signed_off"])
end
println("\nrobust / nominal per harmonic")
@printf("%-6s%s\n", "model", join((@sprintf("%7s", "h$h") for h in H)))
for (name, _, _) in MODELS
    @printf("%-6s%s\n", name, join((@sprintf("%7.3f", r) for (m, h, r) in per_h if m == name)))
end

output = mkpath(joinpath(@__DIR__, "output"))
open(joinpath(output, "network_models.csv"), "w") do io
    println(io, "model,dictionary,nominal,robust,iterations,time_s,posterior_worst,violated_fraction,signed_off")
    for (name, dict, nom, rob, t) in rows
        pr = rob["posterior"]
        println(io, join((name, dict, @sprintf("%.8e", nom), @sprintf("%.8e", rob["lower_bound"]), rob["iterations"],
                          @sprintf("%.1f", t), @sprintf("%.4e", pr.max_violation), pr.violated_fraction,
                          rob["signed_off"]), ","))
    end
end
open(joinpath(output, "network_models_per_harmonic.csv"), "w") do io
    println(io, "model,h,robust_to_nominal")
    for (name, h, r) in per_h
        println(io, join((name, h, @sprintf("%.6f", r)), ","))
    end
end
