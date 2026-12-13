################################################################################
# examples/rhhc-variants/worst_case_empirical.jl                               #
# A-posteriori check of the Gaussian factor at the worst cases of the robust   #
# solution on `ieee30-full-exact` (23 coordinates, harmonics 5–25, exact       #
# moments, ε = 0.05). For every constraint with a scenario set beyond the      #
# nominal point, and every point of that set, at the robust hosting capacity:  #
#   - the empirical factor λ* = (q₁₋ε − E)/σ of the sampled output,            #
#   - the sampled (1−ε) quantile relative to the limit, q/a, and               #
#   - the violation probability P(X > a), the share of the samples above the   #
#     limit (fixed seed).                                                      #
#                                                                               #
# SHHC_HMAX=25 julia -t 10 --project=examples/rhhc-variants \                   #
#     examples/rhhc-variants/worst_case_empirical.jl                            #
# Output: output/ieee30-full-exact-worst-case-empirical.txt                     #
################################################################################

isdefined(@__MODULE__, :STUDIES) || include(joinpath(@__DIR__, "builders.jl"))
using Printf, Statistics, Distributions, Random

const OUT = joinpath(STUDIES, "output", "ieee30-full-exact-worst-case-empirical.txt")
io = open(OUT, "w")
say(args...) = (println(io, args...); println(args...); flush(io))

s   = study("cases/ieee30-full-exact.toml")
header(io, s)
rs  = robust_setup(s)
res = solve_rhhc(rs, s.conic; posterior = 1024)
g    = hosting_decision(rs, res["solution"]["i_unit_magn"])
ε    = s.config.epsilon
λg   = quantile(Normal(), 1 - ε)
dict = res["dictionary"]
say(@sprintf("robust %.6f, %d iterations, %s; Gaussian factor %.4f at ε = %.2f",
    res["lower_bound"], res["iterations"], res["signed_off"] ? "signed off" : "NOT signed off", λg, ε))

const NSAMP = 20_000
gc = Dict(zip(rs.coords, g))

rows = Tuple{Any,Int,Float64,Float64,Float64,Float64}[]   # key, point, F/a, λ*, q/a, P(X>a)
for (key, idx) in sort(collect(res["scenarios"]); by = string)
    j = findfirst(==(key), rs.keys)
    for k in idx
        k == 1 && continue                                     # the nominal point
        ξ  = dict.points[k]
        a  = rs.rhs[j]
        m  = only(point_moments(rs, ξ; only = j))
        X  = sample_limits(rs, ξ, g; samples = NSAMP, rng = MersenneTwister(1))[j]
        E  = sum(get(gc, c, 0.0) * μ for (c, μ) in m.mean; init = 0.0)
        σ  = isempty(m.spread) ? 0.0 : norm(sum(get(gc, c, 0.0) .* v for (c, v) in m.spread))
        Fa = (E + rs.factor * σ) / a
        q  = quantile(X, 1 - ε)
        λstar = σ > 0 ? (q - E) / σ : 0.0
        p  = mean(X .> a)
        push!(rows, (key, k, Fa, λstar, q / a, p))
        say(@sprintf("   %-22s point %5d (%-10s)  F/a %.4f  λ* %.4f  q/a %.4f  P(X > a) %.4f",
            string(key), k, dict.labels[k], Fa, λstar, q / a, p))
    end
end
binding = filter(r -> r[3] > 0.99, rows)
say(@sprintf("%d worst-case points over %d constraints; %d with the Gaussian bound within 1 %% of the limit",
    length(rows), length(res["scenarios"]), length(binding)))
if !isempty(rows)
    say(@sprintf("all points:     λ* %.3f to %.3f, q/a %.4f to %.4f, P(X > a) %.4f to %.4f (ε = %.2f)",
        extrema(r[4] for r in rows)..., extrema(r[5] for r in rows)..., extrema(r[6] for r in rows)..., ε))
end
if !isempty(binding)
    say(@sprintf("binding points: λ* %.3f to %.3f, q/a %.4f to %.4f, P(X > a) %.4f to %.4f",
        extrema(r[4] for r in binding)..., extrema(r[5] for r in binding)..., extrema(r[6] for r in binding)...))
end
close(io)
