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
# Output, all in output/:                                                      #
#   - Table II, the parameter box, in tab_parameter_box.csv,                   #
#   - Fig. 3, the hosting capacity of the network models, in                   #
#     fig_ieee30_physical.pdf, drawn from fig_ieee30_physical_a.csv and        #
#     fig_ieee30_physical_b.csv, with the parallel resonances of               #
#     fig_ieee30_physical_b_resonances.csv, see `parallel_resonances`, and     #
#   - the iterations, times and checks in network_models.csv.                  #
# Paper results: the cases ieee30-tom-exact, ieee30-u33-exact,                 #
# ieee30-physical-exact and ieee30-full-exact of archive/lcm in the fork       #
# amaurigmartins/HarmonicPowerModels.jl, branch feat/lcm-archive               #
# (examples/rhhc-variants at tag archive/examples-v0.4).                       #
#                                                                              #
# DIFFERENCES FROM THE PAPER:                                                  #
# - Table II: the last column names the sequence parameter that changes most.  #
#   For the conductor diameter and the insulation of the cables, y0 and y1     #
#   change by the same share, as every screen is earthed, so both are given.   #
#   The paper names only one of the two, e.g., y0 for the diameter.            #
# - Corners: model (iv) has 259 sign-predicted corners, where the paper says   #
#   191. Most of the change comes from the version of LineCableModels: the     #
#   code of v0.3.0 finds 270 with the current one.                             #
# - Solution without the corners: it takes some 20 iterations, where the paper #
#   says five, and violates a limit by about 1 % at a corner, where the paper  #
#   says 0.16 %. The corners save over two thirds of the time, where the paper #
#   says 30 %. The number of iterations is sensitive: a relative change of     #
#   2e-6 in the nominal hosting capacity moves it from 24 to 21. The message   #
#   of the paper, that random points miss the violation, holds.                #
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

"""
    parameter_box() -> Vector{NTuple{4,String}}

The rows of Table II, i.e., quantity, nominal value, interval and largest change.
The values are those of the register. The largest change is that of a zero- or
positive-sequence series impedance `z0`, `z1` or shunt admittance `y0`, `y1` per
unit length of any line of the case at 50, 650 or 1250 Hz when the input alone
moves to an end of its interval.
"""
function parameter_box()
    record(file) = TOML.parsefile(joinpath(REGISTER, file))
    fam      = Dict(f => record("families/$f.toml") for f in ("U33", "ACSR", "O132", "EARTH"))
    layouts  = Dict(r["line"] => r["formation"] for r in source["branch_line"])
    products = filter(startswith("U33"), sort(collect(keys(layouts))))
    codes    = sort(filter(!startswith("U33"), collect(keys(layouts))))
    specs    = Dict(p => record("specs/$p.toml") for p in keys(layouts))
    tower    = record("formations/O132-D.toml")
    at(f, input, e; scale = 1) = scale * fam[f][input][e]["value"]
    of(input, e; scale = 1)    = [scale * specs[p][input][e]["value"] for p in products]
    num(x)      = (s = @sprintf("%.6g", x); replace(s, r"^-" => "−"))
    span(xs, f) = string(Printf.format(Printf.Format(f), minimum(xs)), "–", Printf.format(Printf.Format(f), maximum(xs)))
    range(f, input; scale = 1, unit) = string(num(at(f, input, "lower"; scale)), " to ", num(at(f, input, "upper"; scale)), " ", unit)

    # the largest change per input
    lines = register_lines(REGISTER, windings!(deepcopy(source), WINDINGS), source["branch_line"], FULL)
    box, p0 = lines.box, nominal_point(lines.box)
    one_per_circuit = [first(Int(r["branch"]) for r in source["branch_line"] if r["line"] == l) for l in keys(layouts)]
    values_at(p) = (m = lines.lines(p);
                    Dict((b, f, q, s) => getproperty(m[b].zy(f, s == 0 ? ZeroSequence() : PositiveSequence()), q)
                         for b in one_per_circuit, f in (50.0, 650.0, 1250.0), q in (:z, :y), s in (0, 1)))
    ref    = values_at(p0)
    change = Dict{Symbol,Tuple{Float64,String}}()
    for (i, name) in enumerate(box.names)
        change[name] = (0.0, "")
        for e in (box.lower[i], box.upper[i])
            new  = values_at(merge(p0, NamedTuple{(name,)}((e,))))
            most = Dict{String,Float64}()
            for k in keys(ref)
                q = string(k[3], k[4])
                most[q] = max(get(most, q, 0.0), abs(new[k] / ref[k] - 1))
            end
            x = maximum(values(most))                           # every parameter that changes as much is named
            change[name] = max(change[name], (x, join(sort([q for (q, m) in most if isapprox(m, x; rtol = 1e-9)]), ", ")))
        end
    end
    shown = [:R20_U33, :d_c_U33, :t_ins_U33, :eps_U33, :Rscreen_U33, :t_jkt_U33, :theta_U33, :theta_ACSR,
             :ambient_O132, :mu_steel_O132, :rho_EARTH]
    pct(name) = ((x, q) = change[name]; string(x > 0.2 ? @sprintf("%.0f", 100x) : @sprintf("%.1f", 100x), " % ", q))
    rest      = maximum(first(change[n]) for n in box.names if !(n in shown))

    heights, xs = tower["phase_height"]["value"], tower["phase_x"]["value"]
    number(l)   = count(r -> startswith(r["line"], "U33") == l, source["branch_line"])
    rel(input, e) = 100 * maximum(abs, of(input, e) ./ of(input, "nominal") .- 1)
    return [
        ("cables, 33 kV, $(number(true)) links in touching trefoil, screens bonded at both ends", "", "", ""),
        ("center depth", num(at("U33", "depth", "nominal")) * " m", "–", "–"),
        ("aluminum conductor cross section", span([parse(Int, p[5:end]) for p in products], "%d") * " mm²", "by link", "–"),
        ("conductor DC resistance at 20 °C", span(of("R20", "nominal"; scale = 1e3), "%.4f") * " Ω/km",
         @sprintf("−%.0f %% to nominal", rel("R20", "lower")), pct(:R20_U33)),
        ("conductor diameter", span(of("d_c", "nominal"; scale = 1e3), "%.1f") * " mm",
         @sprintf("nominal to +%.1f mm", 1e3maximum(of("d_c", "upper") .- of("d_c", "nominal"))), pct(:d_c_U33)),
        ("XLPE insulation thickness", @sprintf("%.1f mm", at("U33", "t_ins", "nominal"; scale = 1e3)),
         range("U33", "t_ins"; scale = 1e3, unit = "mm"), pct(:t_ins_U33)),
        ("XLPE relative permittivity", num(at("U33", "eps", "nominal")), strip(range("U33", "eps"; unit = "")), pct(:eps_U33)),
        ("screen DC resistance at 20 °C, copper wires of $(num(at("U33", "d_wire", "nominal"; scale = 1e3))) mm",
         num(at("U33", "Rscreen", "nominal"; scale = 1e3)) * " Ω/km", range("U33", "Rscreen"; scale = 1e3, unit = "Ω/km"),
         pct(:Rscreen_U33)),
        ("jacket thickness", span(of("t_jkt", "nominal"; scale = 1e3), "%.2f") * " mm",
         @sprintf("nominal to +%.0f %%", rel("t_jkt", "upper")), pct(:t_jkt_U33)),
        ("conductor temperature", num(at("U33", "theta", "nominal")) * " °C", range("U33", "theta"; unit = "°C"), pct(:theta_U33)),
        ("overhead lines, 132 kV, $(number(false)) single-circuit lines in delta, span $(num(at("O132", "span", "nominal"))) m", "", "", ""),
        ("ACSR phase conductors", join(codes, ", "), "by line", "–"),
        ("phase positions (x, y) at the tower", "(±$(num(xs[3])), $(num(heights[1]))), ($(num(xs[2])), $(num(heights[2]))) m", "–", "–"),
        ("earth wire, steel wires of $(num(at("O132", "diameter", "nominal"; scale = 1e3))) mm, position",
         "($(num(tower["shield_x"]["value"])), $(num(tower["shield_height"]["value"]))) m", "–", "–"),
        ("reference sag at 20 °C, phases and earth wire",
         "$(num(at("O132", "phase_sag", "nominal"))) and $(num(at("O132", "shield_sag", "nominal"))) m", "–", "–"),
        ("phase temperature", num(at("ACSR", "theta", "nominal")) * " °C", range("ACSR", "theta"; unit = "°C"), pct(:theta_ACSR)),
        ("ambient and earth-wire temperature", num(at("O132", "ambient", "nominal")) * " °C", range("O132", "ambient"; unit = "°C"),
         pct(:ambient_O132)),
        ("earth-wire steel relative permeability", num(at("O132", "mu_steel", "nominal")), strip(range("O132", "mu_steel"; unit = "")),
         pct(:mu_steel_O132)),
        ("earth, homogeneous", "", "", ""),
        ("resistivity, logarithmic scale", num(at("EARTH", "rho", "nominal")) * " Ω·m", range("EARTH", "rho"; unit = "Ω·m"), pct(:rho_EARTH)),
        ("relative permittivity", num(at("EARTH", "eps", "nominal")), "–", "–"),
        ("$(length(FULL) - length(shown)) further inputs: semiconducting screens, wire diameters, lay ratios, metal resistivities, phase steel permeability",
         "", "", @sprintf("≤ %.2f %%", 100rest))]
end

"the parallel resonances of the study `st` at its nominal parameters, as harmonic orders up to 26"
function nominal_resonances(st)
    hs     = 1.0:0.02:26.0
    models = st.lines.lines(nominal_point(st.lines.box))
    return parallel_resonances([impedance_matrix(st.case, st.fp, h; line_models = models) for h in hs], hs)
end

rows, per_h = Any[], Any[]
resonances  = Dict{String,Vector{Float64}}()
for (name, lines_of, names) in MODELS
    st  = study(lines_of, names)
    nom = nominal_capacity(st.data, st.fp, angles, st.lines, conic; moments, bound)
    rs  = RobustSetup(st.data, st.fp, angles, st.lines; moments, bound)
    t   = @elapsed rob = solve_rhhc(rs, conic; posterior = 1024)
    push!(rows, (name, "with corners", nom["upper_bound"], rob, t))
    # (iv) has the nominal parameters, and so the resonances, of (iii)
    resonances[name] = name == "(iv)" ? resonances["(iii)"] : nominal_resonances(st)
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

write_csv(@__DIR__, "network_models.csv",
          ("model", "dictionary", "nominal_pu", "robust_pu", "iterations", "time_s", "posterior_worst",
           "violated_fraction", "signed_off"),
          ((name, dict, @sprintf("%.8e", nom), @sprintf("%.8e", rob["lower_bound"]), rob["iterations"],
            @sprintf("%.1f", t), @sprintf("%.4e", rob["posterior"].max_violation), rob["posterior"].violated_fraction,
            rob["signed_off"]) for (name, dict, nom, rob, t) in rows))

# TABLE II #####################################################################
box_rows = parameter_box()
println("\nTable II: cables, overhead lines and earth")
@printf("%-62s %-28s %-22s %s\n", "quantity", "nominal", "interval", "largest change")
foreach(r -> @printf("%-62s %-28s %-22s %s\n", r...), box_rows)
write_csv(@__DIR__, "tab_parameter_box.csv", ("quantity", "nominal", "interval", "largest change"), box_rows)

# FIG. 3 #######################################################################
names4 = first.(MODELS)
totals = [only((nom, rob["lower_bound"]) for (m, dict, nom, rob, _) in rows if m == name && dict == "with corners")
          for name in names4]
println("\nparallel resonances at the nominal parameters, harmonic orders")
foreach(name -> println(name, " ", join((@sprintf("%.2f", h) for h in resonances[name]), ", ")), names4)
write_csv(@__DIR__, "fig_ieee30_physical_a.csv", ("model", "nominal_pu", "robust_pu", "ratio"),
          ((name, @sprintf("%.6f", n), @sprintf("%.6f", r), @sprintf("%.4f", r / n)) for (name, (n, r)) in zip(names4, totals)))
write_csv(@__DIR__, "fig_ieee30_physical_b.csv", ("model", "h", "robust_to_nominal"),
          ((name, h, @sprintf("%.6f", r)) for (name, h, r) in per_h))
write_csv(@__DIR__, "fig_ieee30_physical_b_resonances.csv", ("model", "h"),
          ((name, @sprintf("%.3f", h)) for name in names4 for h in resonances[name]))

pa = plot(; PAPER..., xticks = (1:4, names4), xlims = (0.4, 4.6), ylims = (0, 0.165), xlabel = "network model",
          ylabel = "\$\\sum_{h} I_{h}\$ [pu]", title = "(a) total", legend = :topright, legend_columns = 2)
for (k, (label, fill, dx)) in enumerate((("nominal", :white, -0.18), ("robust", :gray70, 0.18)))
    bar!(pa, (1:4) .+ dx, getindex.(totals, k); bar_width = 0.32, color = fill, linecolor = :black, linewidth = 0.8, label)
end
for (x, (n, r)) in enumerate(totals)
    annotate!(pa, x + 0.18, r + 0.006, text(@sprintf("%.2f", r / n), 7, "Computer Modern"))
end
LOOKS = [(linestyle = :solid, marker = :circle, markercolor = :white), (linestyle = :dash, marker = :square, markercolor = :black),
         (linestyle = :dot, marker = :utriangle, markercolor = :black), (linestyle = :dashdot, marker = :diamond, markercolor = :black)]
pb = plot([4, 26], [1, 1]; PAPER..., color = :gray70, label = "", xlims = (4, 26), ylims = (0.3, 1.18), xticks = H,
          yticks = 0.4:0.2:1.0, xlabel = "harmonic order \$h\$", ylabel = "ratio [-]", title = "(b) ratio per harmonic",
          legend = :top, legend_columns = 4)
for (name, look) in zip(names4, LOOKS)
    plot!(pb, H, [r for (m, _, r) in per_h if m == name]; color = :black, label = name, look...)
end
# the resonances of (iii) and (iv) are the same, as their nominal parameters are
for (name, color, y) in (("(i)", :gray55, 0.36), ("(ii)", :gray55, 0.36), ("(iii)", :black, 0.43)), h in resonances[name]
    4 < h < 26 && plot!(pb, [h, h], [y - 0.025, y + 0.025]; color, linewidth = 1.5, label = "")
end
write_figure(@__DIR__, "fig_ieee30_physical.pdf",
             plot(pa, pb; layout = (1, 2), size = (700, 290), bottom_margin = 5Plots.mm, left_margin = 4Plots.mm))
