################################################################################
# HarmonicPowerModels.jl — SHHC paper test case: industrial network (9-bus)    #
#                                                                              #
# The two equivalences of shhc_equivalence.jl for the 4 LCC converter units:   #
#   1. DETERMINISTIC — at E[φ], the reduced program (SOC) and the full model   #
#      (QCQP) agree in objective, current phasors and bus voltage phasors.     #
#   2. STOCHASTIC — SOC and QCQP agree for the Gaussian and Cantelli bounds,   #
#      cross-checked against a Monte Carlo distribution of the deterministic   #
#      capacity, with the empirical bound from the calibrated SOC.             #
#                                                                              #
# Solvers: Ipopt (fundamental, QCQP), Clarabel (SOC).                          #
# Output: output/industrial_*.{txt,csv}. Plots: plot_phasors.jl,               #
#         plot_mc_overlay.jl.                                                  #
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

case = read_case(joinpath(@__DIR__, "data", "industrial_network_shhc.m"))
st   = source_study(case, length(loaded_buses(case)); harmonics = [1, 5, 7, 11, 13])
cfg  = equivalence_config((; st..., fp = fundamental_point(st.data, IPOPT)); name = "industrial")

deterministic_equivalence(cfg)
stochastic_equivalence(cfg)

println("\n✓ industrial equivalence done, see $(cfg.outdir)/industrial_*.{txt,csv}")
