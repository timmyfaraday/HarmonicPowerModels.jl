################################################################################
# HarmonicPowerModels.jl — SHHC recombination test: IEEE 33-bus radial feeder  #
#                                                                              #
# Does a radial distribution feeder (one substation bottleneck, many loads     #
# aggregating upstream) show more harmonic recombination than the meshed IEEE  #
# 30-bus system? With all 32 loads as units with their own germ, the degree-2  #
# expansion has 561 terms, so this script uses the expansion-free path: the    #
# Monte Carlo distribution of the deterministic capacity and the               #
# deterministic capacity at E[φ]. The spread q95/q05 and the recombination     #
# gain (q05 against the capacity at E[φ]) quantify the recombination.          #
#                                                                              #
# Solvers: Ipopt (fundamental), Clarabel (deterministic capacity).             #
# Output: output/ieee33_stoch_*.{txt,csv}.                                     #
#                                                                              #
# Changes to the input data: none, every loaded bus is a harmonic unit.        #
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

case = read_case(joinpath(@__DIR__, "data", "33bus_network_shhc.m"))
st   = source_study(case, length(loaded_buses(case)); harmonics = [1, 5, 7, 11, 13])
cfg  = equivalence_config((; st..., fp = fundamental_point(st.data, IPOPT)); name = "ieee33", qcqp_ok = false)

println("IEEE 33-bus radial recombination test: $(length(cfg.units)) units (Monte Carlo, no expansion)")
r = stochastic_equivalence(cfg; bounds = String[])

o = r.objmc; q(p) = quantile(o, p); HE = r.H_Eφ
@printf("\n%s\nIEEE 33-bus SUMMARY (N = %d, radial)\n%s\n", repeat("=", 72), length(cfg.units), repeat("=", 72))
@printf("deterministic @E[φ] = %.5e   (MC pct %.1f%%)\n", HE, 100 * count(<(HE), o) / length(o))
@printf("MC  q05 = %.5e  median = %.5e  q95 = %.5e\n", q(.05), q(.5), q(.95))
@printf("MC spread q95/q05 = %.4f\n", q(.95) / q(.05))
@printf("recombination gain (q05 against @E[φ]) = %+.2f%%\n", 100 * (q(.05) - HE) / HE)
@printf("%s\n", repeat("=", 72))
