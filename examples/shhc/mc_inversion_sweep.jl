################################################################################
# HarmonicPowerModels.jl — Monte Carlo against the reduced program, IEEE 30    #
#                                                                              #
# Where does the stochastic hosting capacity fall in the distribution of the   #
# deterministic capacity H(ω) per realisation? For each number of harmonic     #
# units N: the Monte Carlo distribution of H(ω), the reduced program (SOC)     #
# under the empirical, Gaussian and Cantelli bounds and the deterministic      #
# capacity at E[φ], written as ieee30_N<N>_stoch_* (plot with                  #
# plot_mc_overlay.jl, SHHC_NET = ieee30_N<N>).                                 #
#                                                                              #
# Environment: SHHC_NLIST, the comma-separated N, default 2,4,8,13,21.         #
# Solvers: Ipopt (fundamental), Clarabel (SOC).                                #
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

const N_LIST = [parse(Int, x) for x in split(get(ENV, "SHHC_NLIST", "2,4,8,13,21"), ",")]

case = read_case(joinpath(@__DIR__, "data", "30bus_network_shhc.m"))
fp   = fundamental_point(harmonic_data(case; harmonics = [1, 5, 7, 11, 13]), IPOPT)

summary = map(N_LIST) do N
    st  = source_study(case, N; harmonics = [1, 5, 7, 11, 13])
    cfg = equivalence_config((; st..., fp); name = "ieee30_N$N", qcqp_ok = false)
    r   = stochastic_equivalence(cfg)
    o   = r.objmc; q(p) = quantile(o, p); vp(h) = 100 * count(<(h), o) / length(o)
    (; N, q05 = q(.05), median = q(.5), q95 = q(.95), emp = r.res["empirical"].soc,
       can = r.res["cantelli"].soc, det = r.H_Eφ, viol_emp = vp(r.res["empirical"].soc), viol_det = vp(r.H_Eφ))
end

println("\n", repeat("=", 100))
println("reduced program against the Monte Carlo deterministic capacity, IEEE 30, varying N   (viol = P[H(ω) < hosting])")
println(repeat("=", 100))
@printf("%-4s %-12s %-12s %-12s | %-12s %-9s | %-12s %-9s | %-12s\n",
        "N", "MC q05", "MC median", "MC q95", "SOC emp", "viol%", "det @E[φ]", "viol%", "SOC cant")
for s in summary
    @printf("%-4d %-12.5e %-12.5e %-12.5e | %-12.5e %-9.1f | %-12.5e %-9.1f | %-12.5e\n",
            s.N, s.q05, s.median, s.q95, s.emp, s.viol_emp, s.det, s.viol_det, s.can)
end
println(repeat("=", 100))
println("Reading: viol% = fraction of the realisations whose capacity H(ω) is BELOW the committed")
println("hosting (the EN 50160 violation probability). The chance constraint targets ε = 5%.")
