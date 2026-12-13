################################################################################
# HarmonicPowerModels.jl — feasible recombination vs the summation law, IEEE30 #
#                                                                              #
# The individual harmonic voltage limits bind in every scenario (see           #
# ieee30_binding.txt), so per harmonic the absolute-equality hosting current   #
# is the tightest bus, I_h = min_i L_ih / A_ih, with L_ih the limit and A_ih   #
# the aggregate voltage per unit of current from the units' contributions      #
# c_ij = R_h[i, j] e^{jφ_j}, R the responses of `limit_responses`. Six rules:  #
#   arith  Σ_j |c_ij|                         no recombination (α = 1)         #
#   rob    max over the angle support of |Σ_j c_ij|                            #
#   det    |Σ_j c_ij| at E[φ]                 the deterministic angle          #
#   q95    95th percentile of |Σ_j c_ij|      exact per-limit chance bound     #
#   iec    (Σ_j |c_ij|^α)^(1/α), α = 1.4 for h < 10 and 2.0 for h > 10         #
#          (IEC 61000-3-6 indicative summation exponents)                      #
#   rss    (Σ_j |c_ij|^2)^(1/2)               random, uniformly distributed    #
#          angles (α = 2)                                                      #
# For det and q95 the equivalent summation exponent α_eq is also reported:     #
# the α for which the summation law gives the same network hosting current.    #
#                                                                              #
# Paper results: examples/shhc at tag v0.3.0. In v0.4.0 a unit has no current  #
# rating unless the case gives one, so no rule is capped by a unit rating.     #
#                                                                              #
# Output: output/ieee30_recombination.txt                                      #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the contributions from limit_responses on a study of               #
#          ieee30_scenarios.jl                                                 #
################################################################################

include(joinpath(@__DIR__, "binding_ieee30.jl"))

iec_alpha(h) = h < 10 ? 1.4 : 2.0
lawsum(m, α) = sum(m .^ α)^(1 / α)

"""
    recombination(st; angle_reference = LocalAngle(), ranges = nothing, types = nothing,
                  shapes = nothing, eval_I = nothing, prob = 0.95)

The hosting current per harmonic of the study `st` (see `ieee30_study`) under
the six aggregation rules of the header, `r[h][rule]`. `ranges`, `shapes` and
`types` set the angles, see `angle_uncertainty`: a type adds the shift
`s_lo + (s_hi − s_lo) ω_t` with one ω_t per type, over which the robust rule
maximises on a grid as well. `eval_I[h]` evaluates the violation probability of
the binding individual harmonic voltage limit at the hosting current `eval_I[h]`
(returned as `:viol`). `prob` is the quantile of `:q95`.
"""
function recombination(st; angle_reference = LocalAngle(), ranges = nothing, types = nothing,
                       shapes = nothing, eval_I = nothing, prob = 0.95)
    hd    = harmonics_only(st.data)
    cs    = coordinates_by_order(hd)
    srcs  = harmonic_sources(hd)
    N     = length(srcs)
    # the supports in the frame of the network, from the expansion's set-up
    setup = pce_setup(hd, angle_uncertainty(st; ranges, shapes), st.fp, angle_reference, CantelliBound(0.05))
    ihd   = [r for r in limit_responses(hd, st.fp) if r.name == :cstr_node_ihd]

    beta  = Beta(α̂, β̂); Random.seed!(1)
    betas = [Beta((shapes === nothing ? (α̂, β̂) : shapes[u])...) for u in srcs]
    Eu    = mean.(betas)
    draw() = rand.(betas)
    res = Dict{Int,Dict{Symbol,Float64}}()
    for h in harm
        c    = cs[h]
        lo_j = [setup.support[(u, c)][1] for u in srcs]
        hi_j = [setup.support[(u, c)][2] for u in srcs]
        wd   = hi_j .- lo_j
        # the type germs: per type, the units' indicator and the shift range
        tg = types === nothing ? [] : [([u in t["units"] for u in srcs], t["shift"][h]) for t in values(types)]
        tshift(ζ) = isempty(tg) ? zeros(N) :
                    sum(mask .* (sh[1] + (sh[2] - sh[1]) * ζ[i]) for (i, (mask, sh)) in enumerate(tg))
        φE = lo_j .+ wd .* Eu .+ tshift(fill(Eω, length(tg)))
        W  = [lo_j .+ wd .* draw() .+ tshift(rand(beta, length(tg))) for _ in 1:20_000]
        # robust rule: exact over a grid of the type germ for at most one type; with
        # several types the type shifts are bounded per unit (a conservative bound)
        function robust_types(z)
            length(tg) <= 1 && return maximum(robust_abs(z, lo_j .+ tshift(ζ), hi_j .+ tshift(ζ))
                                              for ζ in (isempty(tg) ? [Float64[]] : [[x] for x in range(0, 1, length = 41)]))
            slo = sum(mask .* min(sh...) for (mask, sh) in tg); shi = sum(mask .* max(sh...) for (mask, sh) in tg)
            return robust_abs(z, lo_j .+ slo, hi_j .+ shi)
        end
        buses = [(L = sqrt(r.rhs), z = r.response[c]) for r in ihd if r.key[2] == h && r.rhs > 0]
        host(A) = minimum(bb.L / A(bb.z) for bb in buses)
        r = Dict(
            :arith => host(z -> sum(abs.(z))),
            :rob   => host(z -> robust_types(z)),
            :det   => host(z -> abs(sum(z .* cis.(φE)))),
            :q95   => host(z -> quantile([abs(sum(z .* cis.(w))) for w in W], prob)),
            :iec   => host(z -> lawsum(abs.(z), iec_alpha(h))),
            :rss   => host(z -> lawsum(abs.(z), 2.0)))
        # violation probability of the individual harmonic voltage limits at a given
        # hosting current, e.g., a second-order cone solution: worst bus
        if eval_I !== nothing
            Ih = eval_I[h]
            r[:viol] = maximum(count(w -> Ih * abs(sum(bb.z .* cis.(w))) > bb.L, W) / length(W) for bb in buses)
        end
        # equivalent summation exponent: α with host(law α) = target (bisection)
        for key in (:det, :q95)
            target = r[key]
            if target <= r[:arith]
                r[Symbol(key, :_alpha)] = 1.0
            else
                a, b = 1.0, 8.0
                host(z -> lawsum(abs.(z), b)) < target && (r[Symbol(key, :_alpha)] = Inf; continue)
                for _ in 1:50
                    m = (a + b) / 2
                    host(z -> lawsum(abs.(z), m)) < target ? (a = m) : (b = m)
                end
                r[Symbol(key, :_alpha)] = (a + b) / 2
            end
        end
        res[h] = r
    end
    return res
end

fmt(x) = isnan(x) ? "  nan" : isinf(x) ? "  >8 " : @sprintf("%5.2f", x)
pct(a, b) = @sprintf("%+6.1f%%", 100(a / b - 1))

if abspath(PROGRAM_FILE) == @__FILE__
    mkpath(joinpath(@__DIR__, "output"))
    open(joinpath(@__DIR__, "output", "ieee30_recombination.txt"), "w") do io
        println(io, "IEEE30 — feasible recombination vs the IEC 61000-3-6 summation law (binding: IHD).")
        println(io, "α_eq: summation exponent reproducing the network hosting current (IEC: 1.4 for h=5,7; 2.0 for h=11,13).")
        println(io, "Hosting Σ_h I_h relative to the deterministic angle E[φ].\n")
        @printf(io, "%-10s %2s %-6s | %-23s | %-23s | %8s %8s %8s %8s %8s\n", "scenario", "N", "ref",
                "α_eq det  h=5/7/11/13", "α_eq q95  h=5/7/11/13", "arith", "robust", "q95", "IEC", "rss")
        for scen in ["base", "banks", "cable33", "cable132c", "cableallc"]
            sc = ieee30_scenario(scen, ipopt)
            for N in (8, 21), aref in ("global", "local")
                r = recombination(ieee30_study(sc, N; harmonics = H); angle_reference = angle_ref(aref))
                tot(k) = sum(r[h][k] for h in harm)
                @printf(io, "%-10s %2d %-6s | %s | %s | %8s %8s %8s %8s %8s\n", scen, N, aref,
                        join([fmt(r[h][:det_alpha]) for h in harm], " "),
                        join([fmt(r[h][:q95_alpha]) for h in harm], " "),
                        pct(tot(:arith), tot(:det)), pct(tot(:rob), tot(:det)), pct(tot(:q95), tot(:det)),
                        pct(tot(:iec), tot(:det)), pct(tot(:rss), tot(:det)))
                flush(io)
            end
        end
    end
    println("✓ ieee30_recombination.txt")
end
