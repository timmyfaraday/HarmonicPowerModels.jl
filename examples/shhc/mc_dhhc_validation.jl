################################################################################
# HarmonicPowerModels.jl — Monte Carlo validation of the stochastic capacity   #
#                                                                              #
# For each Monte Carlo sample, every harmonic unit draws its own realisation   #
# of its harmonic current angles (§II, Table III Beta, one germ per unit       #
# shared over its harmonics), and the deterministic capacity is solved at      #
# those angles. Over many samples this gives the distribution of the capacity  #
# H(ω) under angle uncertainty.                                                #
#                                                                              #
# A single committed hosting level h is feasible for ω iff h ≤ H(ω), so the    #
# hosting feasible with probability ≥ 1 − ε is the ε-quantile (q05 for         #
# ε = 0.05) of H(ω): the comparand of the chance-constrained capacity. q95 is  #
# reported too.                                                                #
#                                                                              #
# Environment: SHHC_NET "ieee30" (default) or "industrial", SHHC_NMC samples   #
#              (default 2000), SHHC_N units of the IEEE 30-bus system          #
#              (default 21).                                                   #
# Solvers: Ipopt (fundamental, QCQP), Clarabel (deterministic capacity, SOC).  #
# Output: output/mc_dhhc_<net>.csv (samples), mc_dhhc_<net>_refs.csv and       #
#         mc_dhhc_<net>.txt with an ASCII histogram. Plot: plot_mc_dhhc.jl.    #
#                                                                              #
# Changes to the input data: on the IEEE 30-bus system the loaded buses past   #
# the first N carry no harmonic source, their load is kept.                    #
# Paper results: examples/shhc at tag v0.3.0.                                  #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the Monte Carlo and bounds of shhc_equivalence.jl, the empirical    #
#          bound has no QCQP value (the full model takes no per-limit factors) #
################################################################################

include(joinpath(@__DIR__, "pce_params.jl"))
include(joinpath(@__DIR__, "shhc_equivalence.jl"))

const NET   = get(ENV, "SHHC_NET", "ieee30")
const N_MC  = parse(Int, get(ENV, "SHHC_NMC", "2000"))
const NUNIT = parse(Int, get(ENV, "SHHC_N", "21"))

case = read_case(joinpath(@__DIR__, "data", NET == "ieee30" ? "30bus_network_shhc.m" : "industrial_network_shhc.m"))
st   = source_study(case, NET == "ieee30" ? NUNIT : length(loaded_buses(case)); harmonics = [1, 5, 7, 11, 13])
cfg  = equivalence_config((; st..., fp = fundamental_point(st.data, IPOPT)); name = "mc_dhhc_$NET", nmc = N_MC,
                          qcqp_ok = false)
harm, units, ε = cfg.harm, cfg.units, cfg.ε

println("MC validation, network = $NET, units = $(length(units)), samples = $N_MC")
mc  = monte_carlo(cfg)
obj = sum.(values.(mc))
Ih  = Dict(h => [m[h] for m in mc] for h in harm)

println("  reference solves…")
H_Eφ    = sum(values(dhhc_at(cfg, Dict(h => Dict(u => Eφ_rad(cfg, h) for u in units) for h in harm))))
H_soc_c = solve_bound(cfg, "cantelli")[1]
H_soc_g = solve_bound(cfg, "gaussian")[1]
H_soc_e = solve_bound(cfg, "empirical")[1]

q(p) = quantile(obj, p)
q05, q50, q95, μ = q(0.05), q(0.50), q(0.95), mean(obj)
mn, mx = minimum(obj), maximum(obj)

outdir  = cfg.outdir
csvfile = joinpath(outdir, "mc_dhhc_$(NET).csv")
open(csvfile, "w") do io
    println(io, "sample,objective,", join(["I_$h" for h in harm], ","))
    for m in 1:N_MC
        println(io, m, ",", obj[m], ",", join((Ih[h][m] for h in harm), ","))
    end
end
open(joinpath(outdir, "mc_dhhc_$(NET)_refs.csv"), "w") do io
    println(io, "name,value")
    for (n, v) in (("q05", q05), ("median", q50), ("q95", q95), ("mean", μ), ("dHHC_Ephi", H_Eφ),
                   ("sHHC_Cantelli", H_soc_c), ("sHHC_Gaussian", H_soc_g), ("sHHC_empirical_SOC", H_soc_e))
        println(io, n, ",", v)
    end
end

# ASCII histogram of the hosting-capacity distribution
function ascii_hist(io, x; nbins=30, width=56, marks=Dict())
    lo, hi = minimum(x), maximum(x); hi <= lo && (hi = lo + 1e-12)
    edges = range(lo, hi; length=nbins+1)
    cnt = zeros(Int, nbins)
    for v in x
        b = clamp(floor(Int, (v-lo)/(hi-lo)*nbins)+1, 1, nbins); cnt[b]+=1
    end
    cmax = maximum(cnt)
    # map a value to its bin row
    binof(v) = clamp(floor(Int,(v-lo)/(hi-lo)*nbins)+1, 1, nbins)
    markrows = Dict{Int,Vector{String}}()
    for (name,v) in marks
        r = binof(v); push!(get!(markrows, r, String[]), name)
    end
    for b in 1:nbins
        c = round(Int, cnt[b]/cmax*width)
        lbl = @sprintf("%.4e", (edges[b]+edges[b+1])/2)
        bar = repeat('█', c)
        mk  = haskey(markrows,b) ? "  ◄ " * join(markrows[b], ", ") : ""
        @printf(io, "  %s |%-*s %4d%s\n", lbl, width, bar, cnt[b], mk)
    end
end

sep(io,c='─',w=78)=println(io,repeat(c,w))
function report(io)
    sep(io,'═'); println(io, "MC-dHHC HOSTING-CAPACITY DISTRIBUTION — $(uppercase(NET))"); sep(io,'═')
    println(io, "Network=$NET  units=$(length(units))  samples=$N_MC  ε=$ε")
    println(io, "Angle model: §II Beta (Table III), one germ per unit,")
    println(io, "shared over its harmonics; the deterministic capacity at each realisation.")
    println(io)
    @printf(io, "Hosting capacity H(ω) [pu]:  min=%.6e  max=%.6e\n", mn, mx)
    @printf(io, "  mean   = %.6e\n", μ)
    @printf(io, "  q05    = %.6e   ◄ 95%%-reliable hosting (correct comparand for ε=%.2f)\n", q05, ε)
    @printf(io, "  median = %.6e\n", q50)
    @printf(io, "  q95    = %.6e\n", q95)
    println(io)
    println(io, "Reference hosting [pu]  (q05 = 95%-reliable target; viol = P[H(ω)<h]):")
    vpct(h) = isnan(h) ? NaN : 100*count(<(h), obj)/length(obj)
    @printf(io, "  dHHC @E[φ] (baseline)        = %.6e   (viol %.1f%%)\n", H_Eφ, vpct(H_Eφ))
    @printf(io, "  sHHC_SOC  Cantelli           = %.6e   (vs q05 %+.2f%%, viol %.1f%%)\n", H_soc_c, (H_soc_c/q05-1)*100, vpct(H_soc_c))
    @printf(io, "  sHHC_SOC  Gaussian           = %.6e   (vs q05 %+.2f%%, viol %.1f%%)\n", H_soc_g, (H_soc_g/q05-1)*100, vpct(H_soc_g))
    @printf(io, "  sHHC_SOC  empirical λ*       = %.6e   (vs q05 %+.2f%%, viol %.1f%%)\n", H_soc_e, (H_soc_e/q05-1)*100, vpct(H_soc_e))
    println(io)
    println(io, "Distribution of H(ω) (◄ markers show reference levels):")
    marks = Dict("q05"=>q05, "q95"=>q95, "median"=>q50, "dHHC@Eφ"=>H_Eφ,
                 "SOC-cant"=>H_soc_c, "SOC-gauss"=>H_soc_g, "SOC-emp"=>H_soc_e)
    ascii_hist(io, obj; marks=marks)
    println(io)
    println(io, "Reading: empirical-λ* sHHC ≈ q05 (≈5% viol) ⇒ correctly calibrated;")
    println(io, "Cantelli/Gaussian sit below q05 (0% viol) ⇒ over-conservative on bounded")
    @printf(io, "angle support. dHHC@E[φ] is a single coherent point (%.0f%% viol). CSV: %s\n",
            vpct(H_Eφ), basename(csvfile))
    sep(io,'═')
end
report(stdout)
open(joinpath(outdir, "mc_dhhc_$(NET).txt"), "w") do io; report(io); end
println("\n✓ wrote ", csvfile, " and mc_dhhc_$(NET).txt")
