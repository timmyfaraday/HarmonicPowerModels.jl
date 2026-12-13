################################################################################
# HarmonicPowerModels.jl — LineCableModels.jl cables in the IEEE 30-bus robust #
# test case (starter)                                                          #
#                                                                              #
# The 22 lines of the 33 kV level are underground cables (scenario             #
# `inductive_cable33` of examples/shhc). Their per-unit-length data come from  #
# LineCableModels through the package extension: one cable design shared by    #
# all 22, built from a named parameter tuple p, and the exact π-section of     #
# each cable at its own length (PerLengthLine). The 132 kV overhead lines and  #
# the transformers keep the case data.                                         #
#                                                                              #
# To plug in your own work, edit the two marked blocks:                        #
#   (1) `cable_problem` — the cable design and system, an LCM problem at the   #
#                         point p and the frequency f;                         #
#   (2) `box`           — the uncertain inputs and their bounds; every name in #
#                         the box must be a field that `cable_problem` reads.  #
#                                                                              #
# Run:  julia --project=examples/rhhc examples/rhhc/ieee30_lcm.jl             #
# Env:  examples/rhhc/Project.toml (this HarmonicPowerModels, LineCableModels  #
#       0.1, Ipopt and Clarabel).                                              #
# Output: examples/rhhc/output/ieee30_lcm.txt                                  #
#                                                                              #
# Changes to the input data: those of the scenario, the 50 Hz π-data of the   #
# nominal LineCableModels cable written into the 33 kV branches for the       #
# fundamental, the loaded buses past the first 21 carry no harmonic source.   #
# Paper results: examples/rhhc at tag v0.3.0. v0.4.0 has no modal scan, so    #
# the resonances are not printed, and the oracle runs on one thread.          #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - UncertainLines of the LineCableModels extension, the nominal       #
#          capacity as a zero-width box, Clarabel only                         #
################################################################################

using HarmonicPowerModels, LineCableModels, Clarabel, Ipopt, Printf

const EX = joinpath(@__DIR__, "..", "shhc")
include(joinpath(EX, "pce_params.jl"))
include(joinpath(EX, "ieee30_scenarios.jl"))

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
conic = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

# ── (1) the cable: the LineCableModels problem at the point p and frequency f ──
# One 18/30 kV XLPE cable type, 1x630 Al, trefoil at 1 m depth, sheaths grounded at both
# ends (Kron-eliminated). The extension takes the sequence impedances of the result, so
# replace the design, the formation, the bonding and the earth with yours; keep the
# signature. `p` holds the box's inputs, the others keep CABLE_NOMINAL.
const CABLE_NOMINAL = (rho_core = 2.8264e-8, r_core = 14.16e-3, t_xlpe = 8.0e-3,
                       eps_xlpe = 2.3, rho_earth = 100.0)

function cable_problem(p, f)
    p = merge(CABLE_NOMINAL, p)
    core_metal = Material(:conductor, p.rho_core, 1.0, 1.0, 20.0, 0.00403)
    semicon    = Material(:semicon, 1_000.0, 1_000.0)
    xlpe       = Material(:insulator, 1.0e14, p.eps_xlpe)
    copper     = Material(:conductor, 1.7241e-8, 1.0, 1.0, 20.0, 0.00393)
    pe         = Material(:insulator, 1.0e14, 2.3)
    design = @design "xlpe_18_30kv_1x630al" begin
        @terminal :core begin
            core(core_metal; r = p.r_core, tag = :core)
        end
        screen(semicon; t = 0.8e-3, tag = :semicon_inner)
        insulation(xlpe; t = p.t_xlpe, tag = :insulation)
        screen(semicon; t = 0.8e-3, tag = :semicon_outer)
        @terminal :sheath begin
            sheath(copper; t = 0.3e-3, tag = :screen)
        end
        jacket(pe; t = 2.5e-3, tag = :jacket)
    end
    d = 2 * r_ex(design.outer)
    placements = [Placement(-d / 2, -1.0), Placement(d / 2, -1.0),
                  Placement(0.0, -1.0 + d * sqrt(3) / 2)]
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => i, :sheath => 0] for i in 1:3], id = "cable", line_length = 1.0)
    return LineParametersProblem(system, homogeneous(rho = p.rho_earth, eps_r = 10.0);
        temperature = 20.0, frequencies = [f])
end
const FORMULATION = CoaxialFormulation(transposition = true)

# ── (2) the parameter box: uncertain inputs and bounds ──────────────────────────
# name => (nominal, lower, upper[, :log]); a name not in the box keeps CABLE_NOMINAL.
box = ParameterBox(:eps_xlpe  => (2.3, 2.25, 2.5),
                   :t_xlpe    => (8.0e-3, 0.95 * 8.0e-3, 1.10 * 8.0e-3),
                   :r_core    => (14.16e-3, 0.99 * 14.16e-3, 1.01 * 14.16e-3),
                   :rho_earth => (100.0, 10.0, 1000.0, :log))

# ── nothing below needs editing ────────────────────────────────────────────────

harm = [5, 7, 11, 13]
rng  = Dict(h => (PCE_PARAMS["harmonics"][h].v_min, PCE_PARAMS["harmonics"][h].v_max) for h in harm)
au   = AngleUncertainty(; support = rng, shape = (PCE_PARAMS["alpha_hat"], PCE_PARAMS["beta_hat"]))

case   = SCENARIOS["inductive_cable33"](read_case(joinpath(EX, "data", "30bus_network_shhc_pv.m")))
cables = [e for (e, br) in enumerate(case["branch"]) if is_line(br) && br["b"] > 0]
zbase  = 33.0^2 / case["baseMVA"]                               # Ω, 33 kV on 100 MVA

"the cables of the box `box`, each at its own route length; all share one design, so one
LineCableModels solve per point and frequency serves all of them"
uncertain(box) = UncertainLines(Dict(e => (problem = cable_problem, len = 1e3 * case["branch"][e]["cable_km"],
                                           zbase = zbase) for e in cables), FORMULATION, box)
lines = uncertain(box)

# the fundamental uses the nominal LineCableModels cables as well
for (e, m) in lines.lines(nominal_point(box))
    r, x, _, b = line_parameters(m, case["branch"][e], 1, PositiveSequence())
    case["branch"][e]["r"], case["branch"][e]["x"], case["branch"][e]["b"] = r, x, b
end
st = ieee30_study((; case, fp = operating_point(case, ipopt; vmin = 0.94, lift_q = :all)), 21;
                  harmonics = [1; harm])

outdir = joinpath(@__DIR__, "output"); mkpath(outdir)
io = open(joinpath(outdir, "ieee30_lcm.txt"), "w")
out(args...) = (println(io, args...); println(args...); flush(io))
out("IEEE 30-bus, inductive_cable33, ", length(cables), " cables from LineCableModels, ",
    length(st.units), " units, ε = 0.05, Cantelli")

# the nominal stochastic capacity with the LineCableModels cables: a zero-width box, so
# LineCableModels gives the cables at every harmonic frequency (solve_shhc_reduced on the
# study's data would scale their 50 Hz data by r·√h, x·h, b·h instead)
point = nominal_point(box)
box0  = ParameterBox((n => (v, v, v) for (n, v) in pairs(point))...)
nom   = solve_rhhc(st.data, conic, st.fp, au, uncertain(box0); nbackground = 0)
out(@sprintf("nominal stochastic: %.6f (%s)", nom["upper_bound"], nom["termination_status"]))

# the robust capacity over the box
t  = @elapsed res = solve_rhhc(st.data, conic, st.fp, au, lines; posterior = 1024)
pr = res["posterior"]
In, Ir = nom["master_solution"]["i_unit_magn"], res["solution"]["i_unit_magn"]
out(@sprintf("robust: %.6f  [LB %.6f, UB %.6f, gap %.1e], %d iterations, %.0f s, %s",
             res["lower_bound"], res["lower_bound"], res["upper_bound"], res["gap"],
             res["iterations"], t, res["signed_off"] ? "signed off" : "NOT signed off"))
out("per harmonic, robust / nominal: ", join([@sprintf("h%d %.3f", h, Ir[h] / In[h]) for h in harm], ", "))
out(@sprintf("a posteriori (1024 random points): worst %+.2e (%s), violated at %.1f %%",
             pr.max_violation, string(pr.limit), 100pr.violated_fraction))
close(io)
