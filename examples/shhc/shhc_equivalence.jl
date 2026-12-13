################################################################################
# HarmonicPowerModels.jl — shared SHHC equivalence machinery                   #
#                                                                              #
# Provides the two equivalence demonstrations used by shhc_industrial.jl,     #
# shhc_ieee30.jl, shhc_ieee30_pv.jl, shhc_ieee33.jl and the Monte Carlo sweeps:#
#   deterministic_equivalence(cfg) — at E[φ], the reduced program (SOC) and   #
#       the full stochastic model (QCQP) at a point mass agree in objective,   #
#       injected current phasors and bus voltage phasors (text + phasor CSV    #
#       for plotting);                                                         #
#   stochastic_equivalence(cfg)    — the reduced program and the full model    #
#       agree for the Gaussian and Cantelli bounds, the empirical bound is     #
#       the calibrated reduced program, all cross-checked against a Monte      #
#       Carlo distribution of the deterministic capacity (CSV + overlay refs). #
#                                                                              #
# `cfg` is a NamedTuple built by `equivalence_config`.                         #
#                                                                              #
# Paper results: examples/shhc at tag v0.3.0. In v0.4.0 the deterministic     #
# capacity at given angles is the reduced program at a point mass (test/       #
# shhc.jl checks it against solve_hhc), and the full model takes no per-limit  #
# empirical factors, so the empirical bound has no QCQP column.                #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - solve_shhc_reduced, solve_shhc_calibrated and solve_shhc on a      #
#          study, the phasors of the reduced program from transfer_impedances  #
################################################################################

using HarmonicPowerModels, Clarabel, Ipopt
using Printf, Distributions, Random, Statistics

include(joinpath(@__DIR__, "..", "common.jl"))

const HPM  = HarmonicPowerModels
const JuMP = HPM.JuMP

"Ipopt for the fundamental operating point and the full model, at tight tolerances"
const IPOPT = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0, "tol" => 1e-10,
                                             "constr_viol_tol" => 1e-10, "acceptable_tol" => 1e-10)
"Clarabel for the reduced program"
const CLARABEL = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

"""
    equivalence_config(st; name, ipopt = IPOPT, conic = CLARABEL, qcqp_ok = true, nmc = 2000,
                       nsamp_lambda = 20_000, angle_reference = LocalAngle(), outdir)

The configuration of the equivalence runs on the study `st`, i.e., a
`source_study` with its fundamental operating point `fp`, over the harmonics of
its data. The angles are those of §II of the paper, `PCE_PARAMS`. The number
of Monte Carlo samples `nmc` defaults to the environment variable SHHC_NMC, or
2000.
"""
function equivalence_config(st; name, ipopt = IPOPT, conic = CLARABEL, qcqp_ok = true, nmc = parse(Int, get(ENV, "SHHC_NMC", "2000")),
                            nsamp_lambda = 20_000, angle_reference = LocalAngle(), outdir = joinpath(@__DIR__, "output"))
    harm = sort([h for h in values(orders(st.data)) if h != 1])
    mkpath(outdir)
    return (; st.data, st.fp, st.units, st.bus, harm,
              base_ranges = Dict(h => (PCE_PARAMS["harmonics"][h].v_min, PCE_PARAMS["harmonics"][h].v_max) for h in harm),
              α̂ = PCE_PARAMS["alpha_hat"], β̂ = PCE_PARAMS["beta_hat"], ε = PCE_PARAMS["epsilon"],
              ipopt, conic, name, outdir, qcqp_ok, nmc, nsamp_lambda, angle_reference)
end

# ── small helpers ─────────────────────────────────────────────────────────────
_polar(z) = (abs(z), rad2deg(angle(z)))
Eω(cfg) = cfg.α̂ / (cfg.α̂ + cfg.β̂)
Eφ_rad(cfg, h) = (lo = cfg.base_ranges[h][1]; hi = cfg.base_ranges[h][2]; lo + (hi - lo) * Eω(cfg))
status(res) = string(get(res, "termination_status", "N/A"))
"the angles of every unit at the angles `φ[h][u]` [rad], a point mass"
point_angles(cfg, φ) = AngleUncertainty(; support = Dict(h => (Eφ_rad(cfg, h), Eφ_rad(cfg, h)) for h in cfg.harm),
                                          unit_support = Dict((u, h) => (φ[h][u], φ[h][u]) for h in cfg.harm for u in cfg.units),
                                          shape = (cfg.α̂, cfg.β̂))
"the angles of every unit at its expected value"
mean_angles(cfg) = point_angles(cfg, Dict(h => Dict(u => Eφ_rad(cfg, h) for u in cfg.units) for h in cfg.harm))
"the §II angles of every unit"
spread_angles(cfg) = AngleUncertainty(; support = cfg.base_ranges, shape = (cfg.α̂, cfg.β̂))

"Σ_h I_h of a reduced result, and I_h"
reduced_I(res) = res["solution"]["i_unit_magn"]
"I_h of the first unit at the mean of a full stochastic result"
qcqp_I(cfg, res) = Dict(sol["h"] => s["i_unit_magn"] for sol in values(res["solution"]["nw"]) if sol["k"] == 1
                        for (k, s) in sol["unit"] if k == "$(cfg.units[1])")

solve_reduced(cfg, au; bound = CantelliBound(cfg.ε)) =
    solve_shhc_reduced(cfg.data, cfg.conic, cfg.fp, au; bound, angle_reference = cfg.angle_reference)
solve_qcqp(cfg, au; bound = CantelliBound(cfg.ε)) =
    solve_shhc(cfg.data, cfg.ipopt, cfg.fp, au; principle = AbsoluteEquality(), bound,
               angle_reference = cfg.angle_reference)
"the deterministic capacity I_h at the angles `φ[h][u]` [rad], `h => I_h`"
dhhc_at(cfg, φ) = reduced_I(solve_reduced(cfg, point_angles(cfg, φ)))

# ── phasors, (unit, h) => current and (bus, h) => voltage ─────────────────────
function phasors_qcqp(cfg, res)
    cur = Dict{Tuple{Int,Int},ComplexF64}(); vol = Dict{Tuple{Int,Int},ComplexF64}()
    for sol in values(res["solution"]["nw"])
        sol["k"] == 1 || continue
        for u in cfg.units
            cur[(u, sol["h"])] = phasor(sol["unit"]["$u"], "i_unit")
        end
        for (i, nd) in sol["node"]
            vol[(parse(Int, i), sol["h"])] = phasor(nd, "v")
        end
    end
    return cur, vol
end
"the phasors of the reduced program at a point mass: the currents at their angles, the voltages by the transfer impedances"
function phasors_reduced(cfg, res, au)
    hd    = harmonics_only(cfg.data)
    setup = pce_setup(hd, au, cfg.fp, cfg.angle_reference, CantelliBound(cfg.ε))
    tz    = transfer_impedances(hd, cfg.fp)
    cs    = Dict(dim_prop(dimension(hd), :harmonic, c, :h) => c for c in 1:dim_length(dimension(hd), :harmonic))
    I     = reduced_I(res)
    cur   = Dict((u, h) => -I[h] * cis(first(setup.support[(u, cs[h])])) for u in tz.sources for h in cfg.harm)
    vol   = Dict((i, h) => sum(tz.Z[h][r, s] * cur[(u, h)] for (s, u) in enumerate(tz.sources))
                 for (r, i) in enumerate(tz.nodes) for h in cfg.harm)
    return cur, vol
end

# ══════════════════════════════════════════════════════════════════════════════
# 1. Deterministic equivalence
# ══════════════════════════════════════════════════════════════════════════════
function deterministic_equivalence(cfg)
    println("[$(cfg.name)] deterministic equivalence at E[φ]…")
    au    = mean_angles(cfg)
    sol_s = solve_reduced(cfg, au)
    sol_q = solve_qcqp(cfg, au)
    cur_s, vol_s = phasors_reduced(cfg, sol_s, au)
    cur_q, vol_q = phasors_qcqp(cfg, sol_q)
    os = sum(values(reduced_I(sol_s)))
    oq = sum(values(qcqp_I(cfg, sol_q)))
    bus_ids = sort(unique(first.(keys(vol_q))))

    csv = joinpath(cfg.outdir, "$(cfg.name)_det_phasors.csv")
    open(csv, "w") do io
        println(io, "method,quantity,id,h,re,im,mag,ang_deg")
        for (meth, cur, vol) in (("SOC", cur_s, vol_s), ("QCQP", cur_q, vol_q))
            for h in cfg.harm, u in cfg.units
                z = cur[(u, h)]; m, a = _polar(z)
                println(io, "$meth,I,$u,$h,$(real(z)),$(imag(z)),$m,$a")
            end
            for h in cfg.harm, n in bus_ids
                haskey(vol, (n, h)) || continue
                z = vol[(n, h)]; m, a = _polar(z)
                println(io, "$meth,V,$n,$h,$(real(z)),$(imag(z)),$m,$a")
            end
        end
    end

    txt = joinpath(cfg.outdir, "$(cfg.name)_det_equivalence.txt")
    open(txt, "w") do io
        sep(c = '═') = println(io, repeat(c, 92))
        sep(); println(io, "DETERMINISTIC EQUIVALENCE @E[φ] — $(uppercase(cfg.name))"); sep()
        println(io, "Units=$(length(cfg.units))  Harmonics=$(cfg.harm)")
        println(io, "Statuses: SOC=$(status(sol_s))  QCQP=$(status(sol_q))")
        @printf(io, "\nObjective Σ_h I_h [pu]:\n  SOC =%.10e\n  QCQP=%.10e  (Δ=%+.3e%%)\n", os, oq, (oq / os - 1) * 100)
        println(io, "\nInjected current phasors  I_{unit,h}  [mag∠deg]:")
        @printf(io, "  %-4s %-4s | %-22s | %-22s\n", "unit", "h", "SOC", "QCQP")
        for u in cfg.units, h in cfg.harm
            ms, as = _polar(cur_s[(u, h)]); mq, aq = _polar(cur_q[(u, h)])
            @printf(io, "  %-4d %-4d | %10.4e∠%7.2f | %10.4e∠%7.2f\n", u, h, ms, as, mq, aq)
        end
        println(io, "\nBus voltage phasors  V_{bus,h}  [mag∠deg]  (non-zero buses):")
        @printf(io, "  %-4s %-4s | %-22s | %-22s\n", "bus", "h", "SOC", "QCQP")
        maxdev = 0.0
        for n in bus_ids, h in cfg.harm
            haskey(vol_s, (n, h)) && haskey(vol_q, (n, h)) || continue
            abs(vol_q[(n, h)]) < 1e-12 && continue
            ms, as = _polar(vol_s[(n, h)]); mq, aq = _polar(vol_q[(n, h)])
            @printf(io, "  %-4d %-4d | %10.4e∠%7.2f | %10.4e∠%7.2f\n", n, h, ms, as, mq, aq)
            maxdev = max(maxdev, abs(vol_q[(n, h)] - vol_s[(n, h)]) / abs(vol_q[(n, h)]))
        end
        @printf(io, "\nMax |V| relative deviation QCQP vs SOC: %.3e %%\n", maxdev * 100)
        println(io, "Phasor CSV: $(basename(csv))")
        sep()
    end
    println("  ✓ $(basename(txt)) + $(basename(csv))  | obj SOC=$(round(os, sigdigits = 7)) QCQP Δ=$(round((oq / os - 1) * 100, sigdigits = 3))%")
    return (; os, oq, txt, csv)
end

# ══════════════════════════════════════════════════════════════════════════════
# 2. Stochastic equivalence (SOC ≡ QCQP per bound) + Monte Carlo
# ══════════════════════════════════════════════════════════════════════════════
"""
    solve_bound(cfg, bound) -> (soc, soc_status, qcqp, qcqp_status)

Σ_h I_h of the reduced program (SOC) and of the full model (QCQP, when
`cfg.qcqp_ok`) under the §II angles for `bound` ∈ empirical, gaussian,
cantelli. The empirical bound is the calibrated reduced program only.
"""
function solve_bound(cfg, bound)
    au = spread_angles(cfg)
    if bound == "empirical"
        ss = solve_shhc_calibrated(cfg.data, cfg.conic, cfg.fp, au; ε = cfg.ε, samples = cfg.nsamp_lambda,
                                   angle_reference = cfg.angle_reference)
        return sum(values(reduced_I(ss))), status(ss), NaN, "n/a"
    end
    B  = bound == "gaussian" ? GaussianBound(cfg.ε) : CantelliBound(cfg.ε)
    ss = solve_reduced(cfg, au; bound = B)
    sq = cfg.qcqp_ok ? solve_qcqp(cfg, au; bound = B) : nothing
    return sum(values(reduced_I(ss))), status(ss),
           sq === nothing ? NaN : sum(values(qcqp_I(cfg, sq))), sq === nothing ? "skipped" : status(sq)
end

"""
    monte_carlo(cfg) -> Vector{Dict{Int,Float64}}

The deterministic capacity `h => I_h` at `cfg.nmc` draws of the angles: every
unit draws its own germ, shared over its harmonics (seed 1).
"""
function monte_carlo(cfg)
    Random.seed!(1); Bd = Beta(cfg.α̂, cfg.β̂)
    return map(1:cfg.nmc) do _
        ω = Dict(u => rand(Bd) for u in cfg.units)
        dhhc_at(cfg, Dict(h => Dict(u => (lo = cfg.base_ranges[h][1]; lo + (cfg.base_ranges[h][2] - lo) * ω[u])
                                    for u in cfg.units) for h in cfg.harm))
    end
end

function stochastic_equivalence(cfg; bounds = ["empirical", "gaussian", "cantelli"])
    println("[$(cfg.name)] stochastic equivalence (SOC≡QCQP per bound) + MC…")
    res = Dict{String,Any}()
    for b in bounds
        os, st_s, oq, st_q = solve_bound(cfg, b)
        res[b] = (soc = os, qcqp = oq, st_s, st_q)
        println("    $b: SOC=$(round(os, sigdigits = 6))  QCQP=$(isnan(oq) ? "—" : round(oq, sigdigits = 6))")
    end

    # the deterministic capacity at E[φ] — the no-uncertainty reference
    H_Eφ = sum(values(reduced_I(solve_reduced(cfg, mean_angles(cfg)))))

    println("    MC ($(cfg.nmc) samples)…")
    objmc = sum.(values.(monte_carlo(cfg)))
    q(p) = quantile(objmc, p)

    mccsv = joinpath(cfg.outdir, "$(cfg.name)_stoch_mc.csv")
    open(mccsv, "w") do io; println(io, "sample,objective"); for m in 1:cfg.nmc; println(io, m, ",", objmc[m]); end; end
    refcsv = joinpath(cfg.outdir, "$(cfg.name)_stoch_refs.csv")
    open(refcsv, "w") do io
        println(io, "name,value")
        for (n, v) in (("q05", q(.05)), ("median", q(.5)), ("q95", q(.95)), ("mean", mean(objmc)), ("dHHC_Ephi", H_Eφ))
            println(io, n, ",", v)
        end
        for b in bounds
            println(io, "SOC_$b,", res[b].soc)
            isnan(res[b].qcqp) || println(io, "QCQP_$b,", res[b].qcqp)
        end
    end

    txt = joinpath(cfg.outdir, "$(cfg.name)_stoch_equivalence.txt")
    open(txt, "w") do io
        sep(c = '═') = println(io, repeat(c, 84))
        sep(); println(io, "STOCHASTIC EQUIVALENCE — $(uppercase(cfg.name))"); sep()
        println(io, "Units=$(length(cfg.units))  ε=$(cfg.ε)  MC samples=$(cfg.nmc)")
        @printf(io, "\nreduced (SOC) vs full (QCQP) per chance bound  [Σ_h I_h, pu]:\n")
        @printf(io, "  %-10s %-16s %-16s %-12s %-s\n", "bound", "SOC", "QCQP", "SOC-QCQP%", "status")
        for b in bounds
            r = res[b]; d = isnan(r.qcqp) ? NaN : (r.soc / r.qcqp - 1) * 100
            @printf(io, "  %-10s %-16.8e %-16s %-12s %s/%s\n", b, r.soc,
                    isnan(r.qcqp) ? "—" : @sprintf("%.8e", r.qcqp), isnan(d) ? "—" : @sprintf("%+.4f", d), r.st_s, r.st_q)
        end
        @printf(io, "\nMonte-Carlo deterministic capacity [pu]:\n")
        @printf(io, "  min=%.6e q05=%.6e median=%.6e q95=%.6e max=%.6e mean=%.6e\n",
                minimum(objmc), q(.05), q(.5), q(.95), maximum(objmc), mean(objmc))
        vp(h) = 100 * count(<(h), objmc) / cfg.nmc
        @printf(io, "\ndeterministic @E[φ] = %.6e  (MC pct %.1f%%)\n", H_Eφ, vp(H_Eφ))
        @printf(io, "\nstochastic capacity vs MC (q05 = 95%%-reliable target; viol = P[H<obj]):\n")
        for b in bounds
            @printf(io, "  SOC  %-10s = %.6e  (vs q05 %+.2f%%, viol %.1f%%)\n", b, res[b].soc, (res[b].soc / q(.05) - 1) * 100, vp(res[b].soc))
            isnan(res[b].qcqp) ||
                @printf(io, "  QCQP %-10s = %.6e  (vs q05 %+.2f%%, viol %.1f%%)\n", b, res[b].qcqp, (res[b].qcqp / q(.05) - 1) * 100, vp(res[b].qcqp))
        end
        println(io, "\nMC CSV: $(basename(mccsv))   refs: $(basename(refcsv))")
        sep()
    end
    println("  ✓ $(basename(txt)) + $(basename(mccsv))")
    return (; res, objmc, H_Eφ, txt, mccsv, refcsv)
end
