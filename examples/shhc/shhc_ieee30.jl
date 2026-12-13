################################################################################
# HarmonicPowerModels.jl — SHHC paper test case: IEEE 30-bus system            #
#                                                                              #
# The two equivalences of shhc_equivalence.jl (see shhc_industrial.jl) with    #
# the first N loaded buses as harmonic units, N small enough for the full      #
# model (QCQP) to solve.                                                       #
#                                                                              #
# Environment: SHHC_N, the number of harmonic units, default 4 (the QCQP runs  #
#              up to N = 6).                                                   #
# Solvers: Ipopt (fundamental, QCQP), Clarabel (SOC).                          #
# Output: output/ieee30_*.{txt,csv}.                                           #
#                                                                              #
# Changes to the input data: the loaded buses past the first N carry no        #
# harmonic source (bus_harmonics column source = 0), their load is kept.       #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the study of source_study, Clarabel instead of Mosek and Ipopt      #
#          with MUMPS instead of MA27                                          #
################################################################################

include(joinpath(@__DIR__, "pce_params.jl"))
include(joinpath(@__DIR__, "shhc_equivalence.jl"))

const NUNIT = parse(Int, get(ENV, "SHHC_N", "4"))

st  = source_study(read_case(joinpath(@__DIR__, "data", "30bus_network_shhc.m")), NUNIT; harmonics = [1, 5, 7, 11, 13])
cfg = equivalence_config((; st..., fp = fundamental_point(st.data, IPOPT)); name = "ieee30", qcqp_ok = NUNIT <= 6)

println("IEEE 30-bus equivalence at N = $NUNIT units: $(cfg.units)")
deterministic_equivalence(cfg)
stochastic_equivalence(cfg)

println("\n✓ ieee30 equivalence done, see $(cfg.outdir)/ieee30_*.{txt,csv}")
