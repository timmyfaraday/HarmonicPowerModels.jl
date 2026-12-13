################################################################################
# HarmonicPowerModels.jl — SHHC paper §IV-B: computational tractability          #
#                                                                               #
# Wall time of sHHC_SOC with the empirical risk factor (fundamental power      #
# flow, polynomial chaos data, the sampling calibration of λ* and every cone    #
# program of the calibration loop) and the solver time of Mosek alone, summed   #
# over the loop, on the IEEE 30-bus networks of the paper, against             #
#   1. the number of harmonic units N = 4, 8, 13, 21 (diode bridges);           #
#   2. the converter population (N = 21);                                       #
#   3. the number of harmonics |H| = 1, 2, 3, 4 (N = 21, diode bridges);        #
#   4. the two networks of §IV-B1 (N = 21, diode bridges).                      #
# Each case is solved twice with an empty basis cache and the second run is    #
# reported, so that Julia's compilation is excluded; a third run reuses the    #
# cached basis (wall_cached_s). The cardinality |K| of the basis is reported.   #
#                                                                               #
# Output: output/paper/tractability.csv                                         #
# v0.4.0: the cone solver is Clarabel, not Mosek.                              #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - studies of ieee30_scenarios.jl, see paper_common.jl                 #
################################################################################

include(joinpath(@__DIR__, "paper_common.jl"))

function timed_soc(sc, N, pop, hs)
    study() = ieee30_study(sc, N; harmonics = [1; hs])
    angles(st) = (a = paper_angles(st, nothing; pop);
                  AngleUncertainty(; support = Dict(h => a.support[h] for h in hs),
                                     unit_support = Dict(k => v for (k, v) in a.unit_support if k[2] in hs),
                                     shape = a.shape, unit_shape = a.unit_shape))
    solve(st) = solve_shhc_calibrated(st.data, conic, st.fp, angles(st); moments = paper_moments(), samples = 20_000)
    local res, t
    for _ in 1:2                       # compile, then a cold run (basis built)
        empty!(HPM._PCEBASIS_CACHE)
        t = @elapsed res = solve(study())
    end
    tc = @elapsed solve(study())       # warm run: basis taken from the cache
    st = study()
    K  = pce_setup(harmonics_only(st.data), angles(st), st.fp, LocalAngle(), GaussianBound(0.05)).basis.dim
    # solver time of one cone program, times the number of solves in the loop
    one = solve_shhc_reduced(st.data, conic, st.fp, angles(st); moments = paper_moments(), bound = GaussianBound(0.05))
    nsolve = res["iterations"] + 1
    return t, nsolve * one["solve_time"], K, string(res["termination_status"]), tc, nsolve
end

io = open(joinpath(PAPER_OUT, "tractability.csv"), "w")
csvline(io, "study", "network", "buses", "N", "population", "H", "K", "wall_s", "solver_s", "status", "wall_cached_s", "solves")
row(study, net, sc, N, pop, hs, r) = csvline(io, study, net, length(sc.case["bus"]), N, pop, length(hs), r[3],
                                            @sprintf("%.3f", r[1]), @sprintf("%.4f", r[2]), r[4], @sprintf("%.3f", r[5]), r[6])
base = ieee30_scenario("inductive", ipopt)
for N in (4, 8, 13, 21)
    row("units", "base", base, N, "diode", harm, timed_soc(base, N, "diode", harm))
end
for pop in POPULATIONS
    row("populations", "base", base, NS, pop, harm, timed_soc(base, NS, pop, harm))
end
for n in 1:4
    hs = harm[1:n]; row("harmonics", "base", base, NS, "diode", hs, timed_soc(base, NS, "diode", hs))
end
for s in ("inductive", "inductive_cable33")
    sc = ieee30_scenario(s, ipopt); row("networks", s, sc, NS, "diode", harm, timed_soc(sc, NS, "diode", harm))
end
close(io)
println("✓ ", joinpath(PAPER_OUT, "tractability.csv"))
