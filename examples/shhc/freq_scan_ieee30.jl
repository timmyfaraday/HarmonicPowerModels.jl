################################################################################
# HarmonicPowerModels.jl — frequency scan of the IEEE30 capacitive scenarios   #
#                                                                              #
# For every scenario of ieee30_scenarios.jl:                                   #
#   1. the fundamental operating point: voltage range and branch loading;      #
#   2. the driving-point impedance |Z_ii(h)| at a few buses on a fine grid of  #
#      h, from `ybus`, and its parallel-resonance peaks, after a check of      #
#      `ybus` against `transfer_impedances` of the model at h = 5, 7, 11, 13;  #
#   3. the angle spread of the transfer impedances from the units' buses at    #
#      the characteristic harmonics.                                           #
#                                                                              #
# Output: output/ieee30_freqscan.{csv,txt}                                     #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the scenarios of v0.4.0, ybus checked against transfer_impedances   #
################################################################################

using HarmonicPowerModels, Ipopt, LinearAlgebra, Printf
include(joinpath(@__DIR__, "ieee30_scenarios.jl"))

ipopt  = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
outdir = joinpath(@__DIR__, "output"); mkpath(outdir)
hgrid  = 1.0:0.05:25.0
harm   = [5, 7, 11, 13]
scan_buses = [4, 10, 17, 24, 30]

"smallest arc containing all angles [deg]"
function angle_spread(angs)
    a = sort(mod.(angs, 360.0))
    return 360.0 - maximum(vcat(diff(a), a[1] + 360.0 - a[end]))
end

"the largest loading of a branch at the fundamental, its rating `rateA / Vmin`, and its name"
function branch_loading(case, fp)
    vmin = Dict(Int(b["bus_i"]) => b["Vmin"] for b in case["bus"])
    best = (0.0, "")
    for (e, br) in enumerate(case["branch"])
        br["rateA"] > 0 || continue
        rating = br["rateA"] / case["baseMVA"] / min(vmin[Int(br["fbus"])], vmin[Int(br["tbus"])])
        load   = maximum(abs(fp.i_term[(e, t)]) for t in 1:2 if haskey(fp.i_term, (e, t))) / rating
        load > best[1] && (best = (load, "$(Int(br["fbus"]))-$(Int(br["tbus"]))"))
    end
    return best
end

csv = open(joinpath(outdir, "ieee30_freqscan.csv"), "w")
txt = open(joinpath(outdir, "ieee30_freqscan.txt"), "w")
println(csv, "scenario,bus,h,absZ,angZ")
sep() = println(txt, repeat('═', 92))

for name in ["base", "banks", "cable33", "cable132", "cableall", "cable132c", "cableallc"]
    sc = try
        ieee30_scenario(name, ipopt)
    catch err
        sep(); println(txt, "SCENARIO $(uppercase(name))"); sep()
        println(txt, "Not operable: the optimal power flow does not solve ($(sprint(showerror, err)))\n")
        continue
    end
    case = sc.case
    unit_buses = Dict(n => loaded_buses(case)[1:n] for n in (8, 21))

    # 1. the fundamental operating point
    vmin, vmax = extrema(abs.(values(sc.fp.v)))
    load_max, worst = branch_loading(case, sc.fp)

    # 2. ybus against the model at the characteristic harmonics
    st  = ieee30_study(sc, 21; harmonics = [1; harm])
    tz  = transfer_impedances(harmonics_only(st.data), st.fp)
    dev = maximum(begin
                      Y, idx = ybus(case, h); Z = inv(Y)
                      maximum(abs(tz.Z[h][r, s] - Z[idx[i], idx[st.bus[u]]])
                              for (r, i) in enumerate(tz.nodes) for (s, u) in enumerate(tz.sources))
                  end for h in harm)

    peaks = Dict{Int,Vector{Float64}}()
    for b in scan_buses
        zs = Float64[]
        for h in hgrid
            Y, idx = ybus(case, h)
            z = inv(Y)[idx[b], idx[b]]
            push!(zs, abs(z))
            @printf(csv, "%s,%d,%.2f,%.6e,%.3f\n", name, b, h, abs(z), rad2deg(angle(z)))
        end
        peaks[b] = [hgrid[i] for i in 2:length(zs)-1 if zs[i] > zs[i-1] && zs[i] > zs[i+1]]
    end

    # 3. the transfer-impedance angle spread at the characteristic harmonics
    sep(); println(txt, "SCENARIO $(uppercase(name))"); sep()
    @printf(txt, "Fundamental: |V| in [%.4f, %.4f] pu, max branch loading %.1f%% (branch %s)%s\n",
            vmin, vmax, 100load_max, worst, load_max >= 1 ? "  ← OVERLOADED: no harmonic headroom" : "")
    @printf(txt, "Admittance check vs transfer_impedances at h=5,7,11,13: max |ΔZ| = %.2e\n", dev)
    startswith(name, "cable") &&
        @printf(txt, "Cable length: %.0f km in total\n", sum(get(b, "cable_km", 0.0) for b in case["branch"]))
    println(txt, "\nParallel-resonance peaks of |Z_ii| (harmonic order):")
    for b in scan_buses
        @printf(txt, "  bus %-3d %s\n", b, join([@sprintf("%.2f", p) for p in peaks[b]], ", "))
    end
    for n in (8, 21)
        println(txt, "\nTransfer-impedance angle spread over the $n units' buses [deg]  (bus with the largest Σ_j|Z_ij| / max over buses):")
        for h in harm
            Y, idx = ybus(case, h); Z = inv(Y)
            cols = [idx[b] for b in unit_buses[n]]
            exposure = [sum(abs.(Z[i, cols])) for i in 1:size(Z, 1)]
            iexp = argmax(exposure)
            spreads = [angle_spread(rad2deg.(angle.(Z[i, cols]))) for i in 1:size(Z, 1)]
            inv_idx = Dict(v => k for (k, v) in idx)
            @printf(txt, "  h=%-3d exposed bus %-3d spread %6.1f   |  max spread %6.1f at bus %d\n",
                    h, inv_idx[iexp], spreads[iexp], maximum(spreads), inv_idx[argmax(spreads)])
        end
    end
    println(txt)
end
close(csv); close(txt)
println("✓ ieee30_freqscan.{csv,txt}")
