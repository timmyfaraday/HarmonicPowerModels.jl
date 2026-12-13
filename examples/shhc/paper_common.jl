################################################################################
# HarmonicPowerModels.jl — shared setup for the SHHC paper scripts             #
#                                                                              #
# The paper scripts (paper_equivalence.jl, paper_capacitive.jl,                #
# paper_types.jl, paper_bounds.jl, paper_converters.jl, paper_mix_ab.jl,      #
# paper_tractability.jl) each produce the data of one subsection of the        #
# numerical illustration, as CSV files in output/paper/. All use the IEEE      #
# 30-bus system with a purely inductive base network (no line charging), the   #
# local angle reference and N = 21 harmonic units unless stated otherwise.     #
#                                                                              #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - studies of ieee30_scenarios.jl, the hosting capacity from          #
#          solve_shhc_reduced and solve_shhc_calibrated                        #
################################################################################

include(joinpath(@__DIR__, "recomb_ieee30.jl"))
include(joinpath(@__DIR__, "converter_types.jl"))

const NS         = 21
# ENV["SHHC_MOMENTS"] = "exact": exact squared-magnitude moments instead of the expansion
const SHHC_EXACT = get(ENV, "SHHC_MOMENTS", "pce") == "exact"
const PAPER_OUT  = joinpath(@__DIR__, "output", (get(ENV, "SHHC_UNIT", "diode") == "thyristor" ? "paper_thyristor" : "paper") *
                                                (SHHC_H25 ? "_h25" : "") * (SHHC_EXACT ? "_exact" : "")); mkpath(PAPER_OUT)
const PAPER_SCENARIOS = ["inductive", "inductive_bank", "inductive_cable33", "inductive_cable132c"]

"the study of scenario `s` (or of the scenario `(; case, fp)` itself) with the first `N` loads as units"
paper_study(s::String, N = NS) = ieee30_study(ieee30_scenario(s, ipopt), N; harmonics = H)
paper_study(sc::NamedTuple, N = NS) = ieee30_study(sc, N; harmonics = H)

"""
`T` converter types with mean firing delays spread evenly over [0°, 60°), assigned
cyclically over the units: delay 0 is type A (no firing-delay random variable),
every other type has its own random variable shared by its units (30° wide).
WORKING ASSUMPTION for the controlled types, see converter_types.jl.
"""
types_spread(units, T; span = 60.0, w = 30.0) =
    T == 1 ? nothing : types_cyclic(units, [span * (t - 1) / T for t in 1:T]; w = w)

"""
Converter population over the sorted `units`: "diode" (§II, Table III), "thyristor"
(§II-D, Table IV, firing delay independent per unit) or "mix" (alternating diode,
thyristor, …). Returns the per-harmonic, per-unit angle ranges [rad] and the
per-unit Beta shapes.
"""
function population(units, pop)
    diode = (PCE_PARAMS["alpha_hat"], PCE_PARAMS["beta_hat"], PCE_PARAMS["harmonics"])
    thyr  = (PCE_PARAMS_THYRISTOR["alpha_hat"], PCE_PARAMS_THYRISTOR["beta_hat"], PCE_PARAMS_THYRISTOR["harmonics"])
    kind  = Dict(d => pop == "diode" ? diode : pop == "thyristor" ? thyr : (iseven(i) ? thyr : diode)
                 for (i, d) in enumerate(units))
    ranges = Dict(h => Dict(d => (kind[d][3][h].v_min, kind[d][3][h].v_max) for d in units) for h in harm)
    shapes = Dict(d => (kind[d][1], kind[d][2]) for d in units)
    return ranges, shapes
end
const POPULATIONS = ["diode", "thyristor", "mix"]

"the angles of the units of `st`, with optional shared type germs or a converter population"
function paper_angles(st, types; pop = nothing)
    pop === nothing && return angle_uncertainty(st; types)
    ranges, shapes = population(st.units, pop)
    return angle_uncertainty(st; ranges, shapes, types)
end

"the chance bound named `bound` at risk `eps`"
chance_bound(bound, eps) = bound == "cantelli" ? CantelliBound(eps) : GaussianBound(eps)

"the moment model of the paper scripts, see SHHC_MOMENTS"
paper_moments() = SHHC_EXACT ? ExactMoments() : ExpansionMoments()

"the hosting current per harmonic of the reduced program for `bound` ∈ cantelli, gaussian, empirical"
function soc_hosting(st, types, bound; eps = PCE_PARAMS["epsilon"], pop = nothing)
    au  = paper_angles(st, types; pop)
    res = bound == "empirical" ?
        solve_shhc_calibrated(st.data, conic, st.fp, au; ε = eps, moments = paper_moments(), samples = 20_000) :
        solve_shhc_reduced(st.data, conic, st.fp, au; moments = paper_moments(), bound = chance_bound(bound, eps))
    return res["solution"]["i_unit_magn"]
end

tot(r, k) = sum(r[h][k] for h in harm)
alphas(r) = [r[h][:q95_alpha] for h in harm]
csvline(io, xs...) = (println(io, join(xs, ",")); flush(io))
