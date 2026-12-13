################################################################################
# HarmonicPowerModels.jl — final IEEE30 results for the SHHC paper               #
#                                                                               #
# Scenarios base, banks, cable33, cable132c; N = 8 and 21 harmonic units;        #
# local angle reference; two populations:                                        #
#   A   all units type A (the §II converter)                                     #
#   AB  50/50 type A and type B, type B with a firing delay of 30° mean and 30°  #
#       width shared by all type-B units (one type germ — working assumption)    #
# Per case: the reduced hosting (binding IHD constraints) under arithmetic      #
# summation, robust, deterministic, exact 95% and the IEC law, the equivalent   #
# summation exponents, and the full sHHC_SOC hosting for the Gaussian, Cantelli #
# and empirical bounds (Mosek), plus dHHC at E[φ] as a check on the reduction.  #
#                                                                               #
# Output: output/ieee30_final.csv, output/ieee30_final.txt                      #
# v0.4.0: the deterministic capacity at E[φ] is the reduced program at a      #
# point mass, see paper_equivalence.jl.                                        #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - studies of ieee30_scenarios.jl, recombination on limit_responses    #
################################################################################

include(joinpath(@__DIR__, "recomb_ieee30.jl"))
include(joinpath(@__DIR__, "converter_types.jl"))

mkpath(joinpath(@__DIR__, "output"))
csv = open(joinpath(@__DIR__, "output", "ieee30_final.csv"), "w")
txt = open(joinpath(@__DIR__, "output", "ieee30_final.txt"), "w")
println(csv, "scenario,N,population,arith,rob,det,q95,iec,soc_gauss,soc_cant,soc_emp,point,", join(["alpha$h" for h in harm], ","))
println(txt, "IEEE30 final results — local angle reference, Clarabel; Σ_h I_h [pu]; AB = 50/50 A and B(30° ± 15°, shared germ).\n")
@printf(txt, "%-10s %2s %-2s | %9s %9s %9s %9s %9s | %9s %9s %9s | %-23s\n", "scenario", "N", "", "arith", "robust",
        "det", "q95", "IEC", "SOC gau", "SOC cant", "SOC emp", "α_eq 95% h=5/7/11/13")
for scen in ["base", "banks", "cable33", "cable132c"]
    sc = ieee30_scenario(scen, ipopt)
    for N in (8, 21), pop in ("A", "AB")
        st    = ieee30_study(sc, N; harmonics = H)
        types = pop == "AB" ? typeB_germ(st.units) : nothing
        r     = recombination(st; types)
        tot(k) = sum(r[h][k] for h in harm)
        # the reduced stochastic program
        au  = angle_uncertainty(st; types)
        soc = Dict(b => sum(values(solve_shhc_reduced(st.data, conic, st.fp, au; bound = B(0.05))["solution"]["i_unit_magn"]))
                   for (b, B) in (("gaussian", GaussianBound), ("cantelli", CantelliBound)))
        soc["empirical"] = sum(values(solve_shhc_calibrated(st.data, conic, st.fp, au; samples = 20_000)["solution"]["i_unit_magn"]))
        # the point mass at E[φ], type germ at its mean: must equal the deterministic rule
        point = angle_uncertainty(st; types = types, point = true)
        if types !== nothing          # the point mass carries the mean type shift in its support
            shift(u, h) = u in types["B"]["units"] ? (s = types["B"]["shift"][h]; s[1] + (s[2] - s[1]) * Eω) : 0.0
            point = AngleUncertainty(; support = point.support, shape = point.shape, unit_shape = point.unit_shape,
                                       unit_support = Dict(k => v .+ shift(k...) for (k, v) in point.unit_support))
        end
        dh = sum(values(solve_shhc_reduced(st.data, conic, st.fp, point)["solution"]["i_unit_magn"]))
        a  = [r[h][:q95_alpha] for h in harm]
        @printf(csv, "%s,%d,%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%s\n", scen, N, pop,
                tot(:arith), tot(:rob), tot(:det), tot(:q95), tot(:iec), soc["gaussian"], soc["cantelli"],
                soc["empirical"], dh, join(string.(a), ","))
        @printf(txt, "%-10s %2d %-2s | %.3e %.3e %.3e %.3e %.3e | %.3e %.3e %.3e | %s   (point mass %+.1e%%)\n", scen, N, pop,
                tot(:arith), tot(:rob), tot(:det), tot(:q95), tot(:iec), soc["gaussian"], soc["cantelli"], soc["empirical"],
                join([fmt(x) for x in a], " "), 100(dh / tot(:det) - 1))
        flush(csv); flush(txt)
    end
end
close(csv); close(txt)
println("✓ ieee30_final.{csv,txt}")
