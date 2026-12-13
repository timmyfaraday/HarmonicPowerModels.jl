################################################################################
# HarmonicPowerModels.jl — binding-constraint diagnostic, IEEE30 scenarios     #
#                                                                              #
# For each (scenario, N, angle reference):                                     #
#   1. take the deterministic hosting capacity at the expected angles E[φ],    #
#      i.e., absolute equality at a point mass, and list the limits with the   #
#      highest utilisation (individual and total harmonic distortion, root     #
#      mean square voltage and current);                                       #
#   2. at the binding voltage limits (bus i*, harmonic h), take the units'     #
#      contributions c_j = R_h[i*, j] e^{jφ_j} per unit of current, R the      #
#      response of the voltage to unit j, see `limit_responses`, and report:   #
#        spread   smallest arc containing the contribution angles at E[φ]      #
#        α(E)     summation exponent at E[φ]: |Σc_j| = (Σ|c_j|^α)^(1/α)        #
#        α(95)    the same with |Σc_j| replaced by its 95th percentile over    #
#                 the angle distribution (Monte Carlo), the IEC 61000-3-6      #
#                 reading                                                      #
#        rob/q95  worst case of |Σc_j| over the angle support divided by its   #
#                 95th percentile: the gain a 95 % chance bound buys over a    #
#                 robust bound for this limit                                  #
#        E/q95    |Σc_j| at E[φ] divided by its 95th percentile                #
#                                                                              #
# Also the shared helpers of the recombination scripts: the angle supports,   #
# `angle_uncertainty` and the geometry of the contributions.                   #
#                                                                              #
# Paper results: examples/shhc at tag v0.3.0. In v0.4.0 a unit has no current  #
# rating unless the case gives one, so no unit rating limit is listed.         #
#                                                                              #
# Output: output/ieee30_binding.txt                                            #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the limits and contributions from limit_responses, the point-mass   #
#          hosting capacity from solve_shhc_reduced                            #
################################################################################

using HarmonicPowerModels, Clarabel, Ipopt
using Printf, Random, Distributions, LinearAlgebra, Statistics
include(joinpath(@__DIR__, "pce_params.jl"))
include(joinpath(@__DIR__, "ieee30_scenarios.jl"))

ipopt = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
conic = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
harm  = SHHC_H25 ? [5, 7, 11, 13, 17, 19, 23, 25] : [5, 7, 11, 13]
H     = [1; harm]
α̂, β̂  = PCE_PARAMS["alpha_hat"], PCE_PARAMS["beta_hat"]
Eω    = α̂ / (α̂ + β̂)
rng   = Dict(h => (PCE_PARAMS["harmonics"][h].v_min, PCE_PARAMS["harmonics"][h].v_max) for h in harm)
NMC   = 50_000

"the angle reference named `aref`, \"local\" or \"global\""
angle_ref(aref) = aref == "global" ? GlobalAngle() : LocalAngle()

"""
    angle_uncertainty(st; ranges = nothing, shapes = nothing, types = nothing, point = false)

The [`AngleUncertainty`](@ref) of the units of the study `st`: the §II supports
`rng`, or per unit `ranges[h][u]`, the §II shape, or per unit `shapes[u]`, and
the converter types `types` (`name => Dict("units" => …, "shift" => Dict(h => (lo, hi)))`).
`point = true` puts every angle at its expected value E[φ].
"""
function angle_uncertainty(st; ranges = nothing, shapes = nothing, types = nothing, point = false)
    support(u, h) = ranges === nothing ? rng[h] : ranges[h][u]
    shape(u)      = shapes === nothing ? (α̂, β̂) : shapes[u]
    mean_angle(u, h) = (s = support(u, h); a = shape(u); s[1] + (s[2] - s[1]) * a[1] / sum(a))
    unit_support = Dict((u, h) => point ? (mean_angle(u, h), mean_angle(u, h)) : support(u, h)
                        for u in st.units for h in harm)
    germs = types === nothing ? TypeGerm[] :
            [TypeGerm(name, t["units"], Dict{Int,Tuple{Float64,Float64}}(h => t["shift"][h] for h in harm))
             for (name, t) in sort!(collect(types); by = first)]
    return AngleUncertainty(; support = Dict(h => rng[h] for h in harm), unit_support,
                              shape = (α̂, β̂), unit_shape = Dict(u => shape(u) for u in st.units),
                              types = point ? TypeGerm[] : germs)
end

"the harmonic coordinate of every order of the window `hd`"
coordinates_by_order(hd) = Dict(dim_prop(dimension(hd), :harmonic, c, :h) => c
                                for c in 1:dim_length(dimension(hd), :harmonic))

"smallest arc [deg] containing all angles [rad]"
function arc(angs)
    a = sort(mod.(rad2deg.(angs), 360.0))
    360.0 - maximum(vcat(diff(a), a[1] + 360.0 - a[end]))
end

"summation exponent α ≥ 1 with (Σ m_j^α)^(1/α) = target (bisection on [1, 20])"
function sum_exponent(m, target)
    f(α) = sum(m .^ α)^(1 / α) - target
    target >= sum(m) && return 1.0
    target <= maximum(m) && return Inf
    lo, hi = 1.0, 20.0
    for _ in 1:60
        mid = (lo + hi) / 2
        f(mid) > 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"worst case of |Σ z_j e^{jφ_j}| over φ_j ∈ [lo_j, hi_j] (support function, θ scan)"
function robust_abs(z, lo, hi)
    best = 0.0
    for θ in range(0, 2π, length = 1441)
        s = 0.0
        for j in eachindex(z)
            # max over φ ∈ [lo, hi] of |z| cos(arg z + φ − θ)
            a0 = angle(z[j]) - θ
            φstar = mod(-a0 - lo[j], 2π) + lo[j]          # φ with cos(a0 + φ) = 1, mapped ≥ lo
            s += φstar <= hi[j] ? abs(z[j]) : abs(z[j]) * max(cos(a0 + lo[j]), cos(a0 + hi[j]))
        end
        best = max(best, s)
    end
    return best
end

"""
    utilisation(responses, I, φ, cs)

The utilisation of every limit of `responses` at the hosting current `I[h]` of
every unit with the angles `φ[h]` [rad, network frame], `cs[h]` the
coordinate of order `h`: √(Σ_h |Σ_j R_hj I_h e^{jφ_j}|² / rhs).
"""
utilisation(responses, I, φ, cs) =
    [(sqrt(sum((abs2(sum(r.response[cs[h]] .* (I[h] .* cis.(φ[h])))) for h in keys(I)
                if haskey(r.response, cs[h])); init = 0.0) / r.rhs), "$(r.name) $(r.key)")
     for r in responses if r.rhs > 0]

function diagnose(io, scen, N, aref)
    st  = ieee30_study(ieee30_scenario(scen, ipopt), N; harmonics = H)
    hd  = harmonics_only(st.data)
    ref = angle_ref(aref)
    res = solve_shhc_reduced(st.data, conic, st.fp, angle_uncertainty(st; point = true); angle_reference = ref)
    I   = res["solution"]["i_unit_magn"]

    # the network-frame angles at E[φ] and the response of every limit
    cs    = coordinates_by_order(hd)
    setup = pce_setup(hd, angle_uncertainty(st; point = true), st.fp, ref, CantelliBound(0.05))
    srcs  = harmonic_sources(hd)
    φE    = Dict(h => [first(setup.support[(u, cs[h])]) for u in srcs] for h in harm)
    resp  = limit_responses(hd, st.fp)
    util  = sort!(utilisation(resp, I, φE, cs); rev = true)

    println(io, repeat('─', 92))
    @printf(io, "%s  N=%d  %s   point mass Σ_h I_h = %.4e   I_h = %s   %s\n", scen, N, aref, sum(values(I)),
            join([@sprintf("%d:%.3e", h, I[h]) for h in harm], " "), res["termination_status"])
    println(io, "  top limits (utilisation):")
    for (u, nm) in util[1:min(8, end)]
        @printf(io, "    %6.4f  %s\n", u, nm)
    end

    # the recombination geometry at the binding individual harmonic voltage limits
    beta = Beta(α̂, β̂); Random.seed!(1)
    full = pce_setup(hd, angle_uncertainty(st), st.fp, ref, CantelliBound(0.05))
    for r in resp
        r.name == :cstr_node_ihd || continue
        i, h = r.key
        (u, _) = only(utilisation([r], I, φE, cs))
        u > 0.99 || continue
        z    = r.response[cs[h]]
        lo_j = [full.support[(s, cs[h])][1] for s in srcs]
        hi_j = [full.support[(s, cs[h])][2] for s in srcs]
        cE   = z .* cis.(φE[h])
        mags = abs.(z)
        q95  = quantile([abs(sum(z .* cis.(lo_j .+ (hi_j .- lo_j) .* rand(beta, length(z))))) for _ in 1:NMC], 0.95)
        @printf(io, "  bus %-3d h=%-3d spread %6.1f°  α(E)=%5.3f  α(95)=%5.3f  rob/q95=%6.4f  E/q95=%6.4f  (Σ|c|/|ΣcE|=%.3f)\n",
                i, h, arc(angle.(cE)), sum_exponent(mags, abs(sum(cE))), sum_exponent(mags, q95),
                robust_abs(z, lo_j, hi_j) / q95, abs(sum(cE)) / q95, sum(mags) / abs(sum(cE)))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    mkpath(joinpath(@__DIR__, "output"))
    open(joinpath(@__DIR__, "output", "ieee30_binding.txt"), "w") do io
        println(io, "IEEE30 binding-limit diagnostic (point mass at E[φ], Clarabel; geometry from the limit responses, $NMC MC samples)")
        for scen in ["base", "banks", "cable132c"], N in (8, 21), aref in ("global", "local")
            diagnose(io, scen, N, aref); flush(io)
        end
    end
    println("✓ ieee30_binding.txt")
end
