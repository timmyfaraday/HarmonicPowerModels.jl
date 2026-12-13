################################################################################
# HarmonicPowerModels.jl — Monte Carlo against the reduced program, IEEE 30,   #
# one harmonic ground                                                          #
#                                                                              #
# mc_inversion_sweep.jl on the single-ground case of single_ground.jl: bus 1   #
# the only fundamental slack and ideal harmonic ground, the generators         #
# reaching ground at the harmonics through their subtransient impedance only.  #
# Compare its spread q95/q05 with the sweep on the six-ground case. Writes     #
# ieee30_1g_N<N>_stoch_* (plot with plot_mc_overlay.jl, SHHC_NET =            #
# ieee30_1g_N<N>).                                                             #
#                                                                              #
# Environment: SHHC_NLIST, the comma-separated N, default 4,8,13,21.           #
# Solvers: Ipopt (fundamental), Clarabel (SOC).                                #
#                                                                              #
# Changes to the input data: those of single_ground!, and the rating of       #
# branch 1–2 raised from 138 to 200 MVA: with bus 1 the only slack it carries #
# 1.778 pu at the fundamental, above its current limit of 1.468 pu            #
# (138 MVA / 0.94 pu), which leaves no room for harmonic current. The loaded   #
# buses past the first N carry no harmonic source.                             #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the single ground as an edit of the case, the machinery of          #
#          shhc_equivalence.jl                                                 #
################################################################################

include(joinpath(@__DIR__, "pce_params.jl"))
include(joinpath(@__DIR__, "shhc_equivalence.jl"))
include(joinpath(@__DIR__, "single_ground.jl"))

const N_LIST = [parse(Int, x) for x in split(get(ENV, "SHHC_NLIST", "4,8,13,21"), ",")]

case = single_ground!(read_case(joinpath(@__DIR__, "data", "30bus_network_shhc.m")))
case["branch"][1]["rateA"] = 200.0
fp   = fundamental_point(harmonic_data(case; harmonics = [1, 5, 7, 11, 13]), IPOPT)

summary = map(N_LIST) do N
    st  = source_study(case, N; harmonics = [1, 5, 7, 11, 13])
    cfg = equivalence_config((; st..., fp); name = "ieee30_1g_N$N", qcqp_ok = false)
    r   = stochastic_equivalence(cfg)
    o   = r.objmc; q(p) = quantile(o, p); vp(h) = 100 * count(<(h), o) / length(o)
    (; N, q05 = q(.05), median = q(.5), q95 = q(.95), spread = q(.95) / q(.05),
       emp = r.res["empirical"].soc, det = r.H_Eφ, viol_emp = vp(r.res["empirical"].soc))
end

println("\n", repeat("=", 96))
println("single ground (generator X'') — reduced program against the Monte Carlo, varying N   [compare to the six-ground sweep]")
println(repeat("=", 96))
@printf("%-4s %-12s %-12s %-12s %-9s | %-12s %-9s | %-12s\n",
        "N", "MC q05", "MC median", "MC q95", "q95/q05", "SOC emp", "viol%", "det @E[φ]")
for s in summary
    @printf("%-4d %-12.5e %-12.5e %-12.5e %-9.3f | %-12.5e %-9.1f | %-12.5e\n",
            s.N, s.q05, s.median, s.q95, s.spread, s.emp, s.viol_emp, s.det)
end
println(repeat("=", 96))
println("A wider q95/q05 spread than the six-ground case means the generators as impedances unlock recombination.")
