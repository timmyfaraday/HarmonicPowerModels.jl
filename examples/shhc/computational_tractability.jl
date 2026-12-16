################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Stochastic harmonic hosting capacity (shhc paper), § IV-C: computational     #
# tractability. Wall time of the reduced second-order cone program with the    #
# empirical risk factor, i.e., the polynomial chaos data, the sampling         #
# calibration of the risk factor (20 000 samples per iteration) and every      #
# cone program of the calibration loop, and the solver time alone, on the      #
# IEEE 30-bus networks of § IV-B, against                                      #
#   1. the number of harmonic units N = 4, 8, 13, 21 (diode bridges);          #
#   2. the converter population (N = 21);                                      #
#   3. the number of harmonics, 1 to 8 (N = 21, diode bridges);                #
#   4. the two networks of § IV-B (N = 21, diode bridges).                     #
# Each case is solved twice with an empty basis cache and the second run is    #
# reported, so that Julia's compilation is excluded; a third run reuses the    #
# cached basis. The cardinality |K| of the basis is reported.                  #
#                                                                              #
# Output: the table, also in output/tractability.csv.                          #
# Paper results: examples/shhc at tag v0.3.0. v0.4.0 solves the cone programs  #
# with Clarabel, the paper with Mosek.                                         #
#                                                                              #
# Changes to the input data: as levers_for_harmonic_recombination.jl.          #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - one self-contained script per subsection                            #
################################################################################

using HarmonicPowerModels
using Clarabel, Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

const JuMP = HarmonicPowerModels.JuMP

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
conic = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

HARM  = [5, 7, 11, 13, 17, 19, 23, 25]
FILE  = joinpath(@__DIR__, "data", "converter_angles.toml")

"the IEEE 30-bus case `file` of data/ and its operating point"
function ieee30(file)
    case = read_case(joinpath(@__DIR__, "data", file))
    return (; case, fp = operating_point(case, ipopt; vmin = 0.94, lift_q = :all))
end

"the converter type of every unit at the orders `hs`: all diode, all thyristor, or alternating"
function population(units, pop, hs)
    types = converter_angles(FILE; harmonics = hs)
    return Dict(u => types[pop == "mix" ? (iseven(i) ? "thyristor" : "diode") : pop] for (i, u) in enumerate(units))
end

"the timing of the reduced program with the empirical risk factor on `net`, `N` units of `pop` at `hs`"
function timed(net, N, pop, hs)
    study()  = (; source_study(net.case, N; harmonics = [1; hs])..., fp = net.fp)
    angles(st) = population_angles(population(st.units, pop, hs))
    solve(st)  = solve_shhc_calibrated(st.data, conic, st.fp, angles(st); moments = ExpansionMoments(),
                                       samples = 20_000)
    local res, wall
    for _ in 1:2                        # compile, then a cold run (basis built)
        empty!(HarmonicPowerModels._PCEBASIS_CACHE)
        wall = @elapsed res = solve(study())
    end
    cached = @elapsed solve(study())    # warm run: basis taken from the cache
    st     = study()
    K      = pce_setup(harmonics_only(st.data), angles(st), st.fp, LocalAngle(), GaussianBound(0.05)).basis.dim
    # the solver time of one cone program, times the number of solves of the loop
    one    = solve_shhc_reduced(st.data, conic, st.fp, angles(st); moments = ExpansionMoments(),
                                bound = GaussianBound(0.05))
    solves = res["iterations"] + 1
    return (; K, wall, solver = solves * one["solve_time"], status = string(res["termination_status"]),
              cached, solves)
end

rows = Any[]
base = ieee30("ieee30_inductive.m")
for N in (4, 8, 13, 21)
    push!(rows, ("units", "base", N, "diode", length(HARM), timed(base, N, "diode", HARM)))
end
for pop in ("diode", "thyristor", "mix")
    push!(rows, ("population", "base", 21, pop, length(HARM), timed(base, 21, pop, HARM)))
end
for n in eachindex(HARM)
    push!(rows, ("harmonics", "base", 21, "diode", n, timed(base, 21, "diode", HARM[1:n])))
end
cables = ieee30("ieee30_inductive_cables_mv.m")
for (name, net) in (("base", base), ("cables at mv", cables))
    push!(rows, ("network", name, 21, "diode", length(HARM), timed(net, 21, "diode", HARM)))
end

# RESULTS ######################################################################
@printf("%-10s %-12s %3s %-9s %3s %4s %9s %9s %9s %6s  %s\n", "study", "network", "N", "population",
        "|H|", "|K|", "wall [s]", "solver [s]", "cached [s]", "solves", "status")
for (study, net, N, pop, nh, t) in rows
    @printf("%-10s %-12s %3d %-9s %3d %4d %9.3f %9.4f %9.3f %6d  %s\n", study, net, N, pop, nh, t.K,
            t.wall, t.solver, t.cached, t.solves, t.status)
end

output = mkpath(joinpath(@__DIR__, "output"))
open(joinpath(output, "tractability.csv"), "w") do io
    println(io, "study,network,N,population,H,K,wall_s,solver_s,cached_s,solves,status")
    for (study, net, N, pop, nh, t) in rows
        println(io, join((study, net, N, pop, nh, t.K, @sprintf("%.3f", t.wall), @sprintf("%.4f", t.solver),
                          @sprintf("%.3f", t.cached), t.solves, t.status), ","))
    end
end
