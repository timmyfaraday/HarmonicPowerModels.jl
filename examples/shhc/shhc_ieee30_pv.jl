################################################################################
# HarmonicPowerModels.jl — SHHC recombination study: IEEE 30-bus, one slack    #
#                                                                              #
# Baseline of the recombination levers on data/30bus_network_shhc_pv.m: bus 1 #
# is the only fundamental reference, the other generator buses are PV, no bus  #
# is a clean bus, and the generator short-circuit data follow the underground  #
# cables paper.                                                                #
#                                                                              #
# Environment variables:                                                       #
#   SHHC_N         number of harmonic units (first N loads), default 8         #
#   SHHC_ANGLE_REF "local" (default): angles relative to each unit's own       #
#                  fundamental bus voltage, "global": in the network frame     #
#   SHHC_DET       "1" to also run the deterministic equivalence (needs QCQP)  #
#   SHHC_NMC       Monte Carlo samples, default 1000                           #
#   SHHC_CONIC     cone solver: "clarabel" (default), "mosek" or "gurobi",     #
#                  the latter two must be in the active environment            #
#   SHHC_SCENARIO  scenario of ieee30_scenarios.jl, default "base"             #
#                                                                              #
# Solvers: Ipopt (fundamental, QCQP), the cone solver of SHHC_CONIC (SOC).     #
# In v0.3.0 Gurobi returned points that overstate the SOC by 1.5-6.7 % against #
# Mosek at N = 21, so check a Gurobi result against Clarabel or Mosek.         #
# Output: output/ieee30pv_N<N>_<ref>_*.{txt,csv} for "base",                   #
#         ieee30pv_<scenario>_N<N>_<ref>_* otherwise.                          #
#                                                                              #
# Changes to the input data: those of the scenario (see ieee30_scenarios.jl),  #
# and the loaded buses past the first N carry no harmonic source.              #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the study of ieee30_study, Clarabel as the default cone solver,     #
#          Mosek and Gurobi optional                                           #
################################################################################

include(joinpath(@__DIR__, "pce_params.jl"))
include(joinpath(@__DIR__, "shhc_equivalence.jl"))
include(joinpath(@__DIR__, "ieee30_scenarios.jl"))

const NUNIT = parse(Int, get(ENV, "SHHC_N", "8"))
const AREF  = get(ENV, "SHHC_ANGLE_REF", "local")
const DET   = get(ENV, "SHHC_DET", "0") == "1"
const NMC   = parse(Int, get(ENV, "SHHC_NMC", "1000"))
const CONIC = get(ENV, "SHHC_CONIC", "clarabel")
const SCEN  = get(ENV, "SHHC_SCENARIO", "base")

CONIC == "mosek"  && @eval using MosekTools
CONIC == "gurobi" && @eval using Gurobi

"the cone solver named `name`"
function cone_solver(name)
    name == "clarabel" && return CLARABEL
    name == "mosek"    && return JuMP.optimizer_with_attributes(Mosek.Optimizer, "QUIET" => true)
    # Gurobi's default barrier hits numerical trouble on this case and its default
    # cone tolerance leaves the SOC ~0.5 % off Mosek, these settings agreed to ~1e-4 in v0.3.0
    name == "gurobi"   && return JuMP.optimizer_with_attributes(Gurobi.Optimizer, "OutputFlag" => 0,
                                      "Presolve" => 0, "BarHomogeneous" => 1, "NumericFocus" => 3, "BarQCPConvTol" => 1e-10)
    throw(ArgumentError("SHHC_CONIC must be clarabel, mosek or gurobi, got $name"))
end

st  = ieee30_study(ieee30_scenario(SCEN, IPOPT), NUNIT; harmonics = [1, 5, 7, 11, 13])
cfg = equivalence_config(st; conic = cone_solver(CONIC), nmc = NMC, qcqp_ok = NUNIT <= 6,
                         angle_reference = AREF == "local" ? LocalAngle() : GlobalAngle(),
                         name = "ieee30pv_" * (SCEN == "base" ? "" : "$(SCEN)_") * "N$(NUNIT)_$(AREF)" *
                                (CONIC == "clarabel" ? "" : "_$(CONIC)"))

println("IEEE 30-bus one slack, scenario $SCEN, N = $NUNIT units $(cfg.units), angle reference: $AREF")
DET && deterministic_equivalence(cfg)
stochastic_equivalence(cfg)

println("\n✓ done, see $(cfg.outdir)/$(cfg.name)_*")
