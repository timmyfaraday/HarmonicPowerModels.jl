################################################################################
# HarmonicPowerModels.jl — SHHC paper §IV-B: equivalence of the methods          #
#                                                                               #
# On the purely inductive IEEE 30-bus base network:                              #
#   1. point mass (all angle ranges collapsed to their mean, N = 4): dHHC_SOC,   #
#      sHHC_SOC and sHHC_QCQP give the same hosting capacity;                    #
#   2. stochastic (N = 4): sHHC_SOC and sHHC_QCQP agree for the Cantelli,        #
#      Gaussian and empirical risk factor;                                       #
#   3. reduction (N = 21): the hosting capacity reduced to the binding           #
#      individual harmonic voltage limits equals dHHC_SOC at the mean angles,   #
#      and its exact 95 % value equals sHHC_SOC with the empirical risk factor.  #
#                                                                               #
# Output: output/paper/equivalence.csv (check, method A, method B, A, B, Δ%)    #
# v0.4.0: the deterministic capacity at the mean angles is the reduced program #
# at a point mass (test/shhc.jl checks it against solve_hhc), the full model   #
# is solve_shhc. The empirical row of check 2 is left out: the quadratic       #
# program takes no per-limit factors in v0.4.0.                                #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - studies of ieee30_scenarios.jl, see paper_common.jl                 #
################################################################################

include(joinpath(@__DIR__, "paper_common.jl"))

io = open(joinpath(PAPER_OUT, "equivalence.csv"), "w")
csvline(io, "check", "N", "method_a", "method_b", "value_a", "value_b", "rel_diff_pct")
row(check, N, a, b, va, vb) = csvline(io, check, N, a, b, @sprintf("%.8e", va), @sprintf("%.8e", vb),
                                      @sprintf("%.2e", 100 * (vb / va - 1)))

"Σ_h of the magnitude of the first unit at the mean of a full stochastic result"
qcqp_total(res, u) = sum(s["i_unit_magn"] for sol in values(res["solution"]["nw"]) if sol["k"] == 1
                         for (k, s) in sol["unit"] if k == "$u")
reduced_total(res) = sum(values(res["solution"]["i_unit_magn"]))

sc = ieee30_scenario("inductive", ipopt)

# ── 1. point mass, N = 4 ─────────────────────────────────────────────────────────
st4   = paper_study(sc, 4)
point = angle_uncertainty(st4; point = true)
red   = reduced_total(solve_shhc_reduced(st4.data, conic, st4.fp, point))
qc    = qcqp_total(solve_shhc(st4.data, ipopt, st4.fp, point; principle = AbsoluteEquality()), st4.units[1])
row("point mass", 4, "reduced (SOC)", "full (QCQP)", red, qc)
row("point mass", 4, "reduced (SOC)", "recombination det", red, tot(recombination(st4), :det))

# ── 2. stochastic, N = 4 ─────────────────────────────────────────────────────────
for b in ("cantelli", "gaussian")
    au = paper_angles(st4, nothing)
    s  = reduced_total(solve_shhc_reduced(st4.data, conic, st4.fp, au; bound = chance_bound(b, 0.05)))
    q  = qcqp_total(solve_shhc(st4.data, ipopt, st4.fp, au; principle = AbsoluteEquality(),
                               bound = chance_bound(b, 0.05)), st4.units[1])
    row("stochastic $b", 4, "reduced (SOC)", "full (QCQP)", s, q)
end

# ── 3. reduction, N = 21 ─────────────────────────────────────────────────────────
st = paper_study(sc)
r  = recombination(st)
row("reduction", NS, "reduced point mass", "recombination det",
    reduced_total(solve_shhc_reduced(st.data, conic, st.fp, angle_uncertainty(st; point = true))), tot(r, :det))
row("reduction", NS, "reduced empirical", "exact 95 % quantile", sum(values(soc_hosting(st, nothing, "empirical"))), tot(r, :q95))
close(io)
println("✓ ", joinpath(PAPER_OUT, "equivalence.csv"))
