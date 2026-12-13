################################################################################
# HarmonicPowerModels.jl — reference metric for the stochastic uplift, IEEE30    #
#                                                                               #
# Per harmonic, with the IHD constraints binding (see ieee30_binding.txt), the  #
# hosting current under absolute equality is the tightest bus:                   #
#   I_det,h = min_i  L_ih / |Σ_j c_ij(E[φ])|        deterministic, E[φ]          #
#   I_rob,h = min_i  L_ih / max_φ∈support |Σ_j c_ij| robust over the support     #
#   I_95,h  = min_i  L_ih / q95(|Σ_j c_ij|)          exact per-constraint 95%    #
# with L_ih = ihdmax·|V_i,1| and c_ij = Z_h[i, bus_j] e^{jφ_j}. The unit rating   #
# caps every value. Reported totals Σ_h and the uplift U = I_95 / I_rob.        #
#                                                                               #
# Output: output/ieee30_metric.txt                                              #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - studies of ieee30_scenarios.jl, recombination on limit_responses    #
################################################################################

include(joinpath(@__DIR__, "recomb_ieee30.jl"))

"the deterministic, robust and 95 % hosting Σ_h I_h of scenario `sc` with `N` units"
function metric(sc, N, aref)
    r = recombination(ieee30_study(sc, N; harmonics = H); angle_reference = angle_ref(aref))
    return Dict(k => sum(r[h][k] for h in harm) for k in (:det, :rob, :q95))
end

mkpath(joinpath(@__DIR__, "output"))
open(joinpath(@__DIR__, "output", "ieee30_metric.txt"), "w") do io
    println(io, "IEEE30 — IHD-based hosting Σ_h I_h [pu]: deterministic at E[φ], robust over the angle")
    println(io, "support, exact per-limit 95% quantile; U = I_95/I_rob, D = I_95/I_det.\n")
    @printf(io, "%-10s %3s %-6s | %10s %10s %10s | %7s %7s\n", "scenario", "N", "ref", "I_det", "I_rob", "I_95", "U", "D")
    for scen in ["base", "banks", "cable132c"]
        sc = ieee30_scenario(scen, ipopt)
        for N in (8, 21), aref in ("global", "local")
            t = metric(sc, N, aref)
            @printf(io, "%-10s %3d %-6s | %10.4e %10.4e %10.4e | %+6.1f%% %+6.1f%%\n", scen, N, aref,
                    t[:det], t[:rob], t[:q95], 100(t[:q95]/t[:rob]-1), 100(t[:q95]/t[:det]-1))
            flush(io)
        end
    end
end
println("✓ ieee30_metric.txt")
