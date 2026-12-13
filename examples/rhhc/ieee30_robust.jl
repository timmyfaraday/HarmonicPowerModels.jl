################################################################################
# HarmonicPowerModels.jl — robust harmonic hosting capacity, IEEE 30-bus       #
#                                                                              #
# The IEEE 30-bus system with 33 kV cables (scenario `inductive_cable33` of    #
# examples/shhc/ieee30_scenarios.jl), 21 harmonic units, local angle          #
# reference, ε = 0.05:                                                         #
#   1. nominal stochastic (solve_shhc_reduced) against robust (solve_rhhc),    #
#      Cantelli and Gaussian bounds, each checked a posteriori on 1024 random  #
#      points of the box;                                                      #
#   2. the size of the oracle's background against the result, for a low      #
#      dimensional box (one factor per quantity and branch class, d = 5,       #
#      vertices included) and a high dimensional one (a length factor per      #
#      cable, d = 25, no vertices).                                            #
#                                                                              #
# The line model is analytic: ScaledLine factors on the lumped π-section of    #
# the case data. ieee30_lcm.jl uses LineCableModels.jl instead.                #
#                                                                              #
# Parts: `julia ieee30_robust.jl [nominal] [d5] [d25]` (default: all three).   #
# Output: output/ieee30_robust_<parts>.txt                                     #
#                                                                              #
# Changes to the input data: those of the scenario (line charging removed,    #
# 33 kV lines as cables), the loaded buses past the first 21 carry no         #
# harmonic source.                                                             #
# Paper results: examples/rhhc at tag v0.3.0. v0.4.0 has no modal seeds in    #
# the oracle (dropped) and runs the oracle on one thread.                     #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - UncertainLines of ScaledLine instead of ScaledBranchModel, the     #
#          nominal capacity of solve_shhc_reduced, Clarabel instead of Mosek, #
#          the seed ablation removed                                           #
################################################################################

using HarmonicPowerModels, Clarabel, Ipopt, Printf

const EX = joinpath(@__DIR__, "..", "shhc")
include(joinpath(EX, "pce_params.jl"))
include(joinpath(EX, "ieee30_scenarios.jl"))

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
conic = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
harm  = [5, 7, 11, 13]
rng   = Dict(h => (PCE_PARAMS["harmonics"][h].v_min, PCE_PARAMS["harmonics"][h].v_max) for h in harm)
au    = AngleUncertainty(; support = rng, shape = (PCE_PARAMS["alpha_hat"], PCE_PARAMS["beta_hat"]))
chance(bound) = bound == "cantelli" ? CantelliBound(0.05) : GaussianBound(0.05)

st     = ieee30_study(ieee30_scenario("inductive_cable33", ipopt), 21; harmonics = [1; harm])
rows   = st.case["branch"]
cables = [e for (e, br) in enumerate(rows) if is_line(br) && br["b"] > 0]
ohls   = [e for (e, br) in enumerate(rows) if is_line(br) && br["b"] == 0]

"a factor per quantity and branch class"
lines5 = UncertainLines(
    ParameterBox(:kC_cable => (1.0, 0.90, 1.10), :kL_cable => (1.0, 0.95, 1.05),
                 :kR_cable => (1.0, 0.80, 1.20), :kL_ohl   => (1.0, 0.95, 1.05),
                 :kR_ohl   => (1.0, 0.80, 1.20)),
    p -> merge(Dict(e => ScaledLine(LumpedLine(); r = p.kR_cable, x = p.kL_cable, b = p.kC_cable) for e in cables),
               Dict(e => ScaledLine(LumpedLine(); r = p.kR_ohl, x = p.kL_ohl) for e in ohls)))
"the cable factors and a length factor per cable, which scales its r, x and b"
lines25 = UncertainLines(
    ParameterBox(:kC_cable => (1.0, 0.90, 1.10), :kL_cable => (1.0, 0.95, 1.05),
                 :kR_cable => (1.0, 0.80, 1.20), [Symbol("len_", e) => (1.0, 0.95, 1.05) for e in cables]...),
    p -> Dict(e => (ℓ = getfield(p, Symbol("len_", e));
                    ScaledLine(LumpedLine(); r = ℓ * p.kR_cable, x = ℓ * p.kL_cable, b = ℓ * p.kC_cable))
              for e in cables))

robust(lines, bound; kwargs...) =
    solve_rhhc(st.data, conic, st.fp, au, lines; bound = chance(bound), posterior = 1024, kwargs...)

parts  = isempty(ARGS) ? ["nominal", "d5", "d25"] : ARGS
outdir = joinpath(@__DIR__, "output"); mkpath(outdir)
io = open(joinpath(outdir, "ieee30_robust_" * join(parts, "_") * ".txt"), "w")
out(args...) = (println(io, args...); println(args...); flush(io))
out("IEEE 30-bus, inductive_cable33, 21 units, ε = 0.05; ", length(cables), " cables, ",
    length(ohls), " overhead lines (one class each)")

# ── 1. nominal against robust ─────────────────────────────────────────────────
"nominal" in parts && out("\n== 1. nominal stochastic against robust, box d = 5 ==")
for bound in ("cantelli", "gaussian")
    "nominal" in parts || break
    nom = solve_shhc_reduced(st.data, conic, st.fp, au; bound = chance(bound))
    t   = @elapsed res = robust(lines5, bound)
    In, Ir = nom["solution"]["i_unit_magn"], res["solution"]["i_unit_magn"]
    pn  = posterior_check(res["setup"], In; n = 1024)
    pr  = res["posterior"]
    out(@sprintf("%-8s nominal %.6f (violated at %.1f %% of the box, worst %+.3f)", bound,
                 nom["objective"], 100pn.violated_fraction, pn.max_violation))
    out(@sprintf("%-8s robust  %.6f  [LB %.6f, UB %.6f, gap %.1e]  %d iterations, %.0f s, %s",
                 bound, res["lower_bound"], res["lower_bound"], res["upper_bound"], res["gap"],
                 res["iterations"], t, res["signed_off"] ? "signed off" : "NOT signed off"))
    out(@sprintf("%-8s robust  a posteriori: worst %+.2e (%s), violated at %.1f %%", bound,
                 pr.max_violation, string(pr.limit), 100pr.violated_fraction))
    out("         per harmonic, robust / nominal: ", join([@sprintf("h%d %.3f", h, Ir[h] / In[h]) for h in harm], ", "))
    out("         history (v, UB, cuts): ",
        join([@sprintf("(%.3g, %.5f, %d)", r.max_violation, r.upper_bound, r.cuts) for r in res["history"]], " "))
end

# ── 2. the background of the oracle ───────────────────────────────────────────
studies = [(n, l, bg) for (n, l, bg) in (("d5", lines5, (0, 64, 1024)), ("d25", lines25, (64, 512))) if n in parts]
isempty(studies) || out("\n== 2. the background of the oracle (Cantelli) ==")
isempty(studies) || out("box     background  iterations  robust(LB)   gap      time[s]  posterior worst  violated")
for (name, lines, bgs) in studies, nb in bgs
    t  = @elapsed res = robust(lines, "cantelli"; nbackground = nb)
    pr = res["posterior"]
    out(@sprintf("%-6s  %10d  %10d  %.6f  %.1e  %7.0f  %+15.2e  %7.1f %%", name, nb, res["iterations"],
                 res["lower_bound"], res["gap"], t, pr.max_violation, 100pr.violated_fraction))
end
close(io)
