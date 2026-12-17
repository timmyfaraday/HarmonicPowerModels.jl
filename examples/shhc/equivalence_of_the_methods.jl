################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Stochastic harmonic hosting capacity (shhc paper), § IV-A: equivalence of    #
# the methods, Table tab:equivalence, on the purely inductive IEEE 30-bus      #
# system, the harmonics 5 to 25 and diode bridges:                             #
#   1. point mass (every angle at its mean, N = 4): the deterministic model    #
#      against the reduced second-order cone program and the full              #
#      quadratically constrained program;                                      #
#   2. with uncertainty (N = 4): the cone program with the empirical risk      #
#      factor against the quadratic program by the same factors, see           #
#      `LimitFactors`;                                                         #
#   3. reduction (N = 21): the deterministic model against the reduced hosting #
#      capacity at the mean angles, and the cone program with the empirical    #
#      risk factor against that at the exact 95 % quantile.                    #
# The deterministic model and the cone program are solved with Clarabel, the   #
# quadratic program with Ipopt, which limits it to N = 4. The paper solves the #
# first two with Mosek.                                                        #
#                                                                              #
# Output: Table IV of the paper, also in output/tab_equivalence.csv.           #
# Paper results: every objective value is that of the paper, but 65.561 for    #
# 65.588 with uncertainty, where the risk factor comes from samples. The       #
# relative differences are at most 3e-4, the largest again from the samples.   #
# The two quadratic programs take Ipopt almost all of the 50 minutes of the    #
# script.                                                                      #
#                                                                              #
# Changes to the input data: data/ieee30_inductive.m is the IEEE 30-bus        #
# system of the paper (30bus_network_shhc_pv.m at tag v0.3.0) without line     #
# charging, see its header. The operating point is an optimal power flow with  #
# the buses in [0.94, 1.05] pu and the reactive limits of every generator      #
# lifted, see `operating_point`.                                               #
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

H     = [1, 5, 7, 11, 13, 17, 19, 23, 25]
TYPES = converter_angles(joinpath(@__DIR__, "data", "converter_angles.toml"); harmonics = H[2:end])
case  = read_case(joinpath(@__DIR__, "data", "ieee30_inductive.m"))
fp    = operating_point(case, ipopt; vmin = 0.94, lift_q = :all)

"the first `N` loads as harmonic units, all diode bridges"
function study(N)
    st = source_study(case, N; harmonics = H)
    return (; st..., fp, kinds = Dict(u => TYPES["diode"] for u in st.units))
end

"the study `st` with every harmonic source at its mean angle, for the deterministic model"
function at_mean_angles(st)
    us = units(network(st.data))
    for (u, k) in st.kinds
        hs = us[u]
        θ  = [(h = harmonic_order(st.data, n); h == 1 ? 0.0 :
               ((lo, hi) = k.support[h]; lo + (hi - lo) * k.shape[1] / sum(k.shape))) for n in sort!(collect(nw_ids(st.data)))]
        us[u] = HarmonicSource(; id = hs.id, name = hs.name, node = hs.node, host = hs.host, i_magn_prop = hs.i_magn_prop,
                                 i_angl_set = NetworkVector(θ), status = hs.status, ext = hs.ext)
    end
    return st
end

"the total hosting current Σ_h I_h of the cone program"
cone_total(res) = sum(values(res["solution"]["i_unit_magn"]))

"the total hosting current Σ_h I_h of unit `u` in a result of `solve_hhc`, or at the mean of one of `solve_shhc`"
unit_total(res, u) = sum(s["i_unit_magn"] for sol in values(res["solution"]["nw"]) if get(sol, "k", 1) == 1
                         for (k, s) in sol["unit"] if k == "$u")

"the total of the deterministic model of `N` units at their mean angles"
function deterministic_total(N)
    st = at_mean_angles(study(N))
    return unit_total(solve_hhc(st.data, conic, st.fp; principle = AbsoluteEquality()), st.units[1])
end

"the total of the quadratic program"
quadratic_total(st, angles, bound) =
    unit_total(solve_shhc(st.data, ipopt, st.fp, angles; principle = AbsoluteEquality(), bound), st.units[1])

"the cone program with the empirical risk factor at ε = 0.05, from 20 000 samples"
empirical(st) = solve_shhc_calibrated(st.data, conic, st.fp, population_angles(st.kinds); ε = 0.05,
                                      moments = ExpansionMoments(), samples = 20_000, rng = Random.Xoshiro(1))

rows = Any[]

# 1. point mass
st    = study(4)
point = population_angles(st.kinds; point = true)
det   = deterministic_total(4)
push!(rows, ("point mass", 4, "deterministic", "cone", det, cone_total(solve_shhc_reduced(st.data, conic, st.fp, point))))
push!(rows, ("point mass", 4, "deterministic", "quadratic", det, quadratic_total(st, point, CantelliBound(0.05))))

# 2. with uncertainty
cone = empirical(st)
push!(rows, ("empirical", 4, "cone", "quadratic", cone_total(cone),
             quadratic_total(st, population_angles(st.kinds), LimitFactors(cone["factors"]))))

# 3. reduction
st = study(21)
r  = reduced_hosting(st, st.kinds)
push!(rows, ("reduction", 21, "deterministic", "reduced, mean", deterministic_total(21), sum(x[:det] for x in values(r))))
push!(rows, ("reduction", 21, "cone", "reduced, 95 %", cone_total(empirical(st)), sum(x[:q95] for x in values(r))))

# RESULTS ######################################################################
println("Table IV: equivalence of the methods on the base network, obj. of method A [1e-3 pu]")
@printf("%-11s %3s  %-14s %-14s %8s %11s\n", "case", "N", "method A", "method B", "obj.", "rel. diff.")
for (check, N, a, b, va, vb) in rows
    @printf("%-11s %3d  %-14s %-14s %8.3f %11.1e\n", check, N, a, b, 1e3va, vb / va - 1)
end
write_csv(@__DIR__, "tab_equivalence.csv", ("case", "N", "method A", "method B", "obj. [1e-3 pu]", "rel. diff."),
          ((check, N, a, b, @sprintf("%.3f", 1e3va), @sprintf("%.1e", vb / va - 1)) for (check, N, a, b, va, vb) in rows))
