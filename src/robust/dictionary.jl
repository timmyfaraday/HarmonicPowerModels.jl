################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 src/robust/sampling.jl, oracle.jl and fast_eval.jl: the #
#          limits at a parameter point on the response system, the dictionary #
#          of points and the pessimizing oracle                                #
# v0.4.0 - the points and the search on the limit evaluator, in parallel       #
################################################################################
#                                                                              #
# A parameter point changes some rows of the network equations, so the limits  #
# at a point are the responses of the [`ResponseSystem`](@ref) updated in      #
# place, see [`update_system!`](@ref), taken to their moments. The oracle      #
# looks for the points that violate the limits most for a hosting decision    #
# `g`: it scans a dictionary of points, built once, whose limits are stored    #
# compactly, then climbs from the worst of them by projected gradient ascent   #
# on one limit, the gradient by central differences, each limit evaluated      #
# alone by the [`LimitEvaluator`](@ref). It is an approximate                  #
# pessimizing oracle (Mutapcic & Boyd, 2009, §4.2): its points are in the box, #
# but it does not guarantee the maximum.                                       #
################################################################################

export RobustSetup, point_moments, point_violations, hosting_decision, sample_limits
export ParameterDictionary, build_dictionary, dictionary_violations, pessimize!

################################################################################
# The limits at a parameter point                                              #
################################################################################

"""
    RobustSetup(data, fundamental, angles, uncertain; moments = ExpansionMoments(),
                angle_reference = LocalAngle(), bound = CantelliBound(0.05))

What the limits at a point of the [`UncertainLines`](@ref) `uncertain` need,
for the harmonics of `data`, see [`harmonics_only`](@ref), around the
[`FundamentalPoint`](@ref) `fundamental` of the nominal network, i.e., with
the uncertain lines at [`nominal_point`](@ref), which every point keeps, with the
random angles `angles`, an [`AngleUncertainty`](@ref), under the
[`AbstractMomentModel`](@ref) `moments`. Every limit holds by the factor of
`bound`, an [`AbstractChanceBound`](@ref) that does not depend on the network.

# Fields
- `data`, `uncertain`: the harmonics and the uncertain lines.
- `system`: the [`ResponseSystem`](@ref), updated in place at every point.
- `evaluator`: the [`LimitEvaluator`](@ref), one limit at a point.
- `moments`, `setup`, `angles`, `rules`: how the responses become moments, see
  [`limit_moments`](@ref).
- `factor`: the chance factor of every limit.
- `keys`: `(name, key)` of every limit, in the order of [`limit_responses`](@ref).
- `rhs`: the bound of every limit, the same at every point.
- `coords`: the harmonic coordinates, the order of a hosting decision `g`.
- `order`, `U`: the order and the number of sources of every coordinate.
"""
struct RobustSetup
    data     ::NetworkData
    uncertain::UncertainLines
    system   ::ResponseSystem
    evaluator::LimitEvaluator
    moments  ::AbstractMomentModel
    setup    ::PCESetup
    angles   ::AngleUncertainty
    rules    ::Any
    factor   ::Float64
    keys     ::Vector{Tuple{Symbol,Any}}
    rhs      ::Vector{Float64}
    coords   ::Vector{Int}
    order    ::Dict{Int,Int}
    U        ::Dict{Int,Int}
end

function RobustSetup(data::NetworkData, fundamental::FundamentalPoint, angles::AngleUncertainty,
                     uncertain::UncertainLines; moments::AbstractMomentModel = ExpansionMoments(),
                     angle_reference::AbstractAngleReference = LocalAngle(),
                     bound::AbstractChanceBound = CantelliBound(0.05))
    hd     = harmonics_only(data)
    at0    = data_at(hd, uncertain, nominal_latent(uncertain.box))
    system = ResponseSystem(at0, fundamental)
    setup  = pce_setup(hd, angles, fundamental, angle_reference, bound)
    resp   = limit_responses(system)
    U      = _sources_per_harmonic(hd)

    return RobustSetup(hd, uncertain, system, LimitEvaluator(system, at0, uncertain), moments, setup,
                       angles, moment_rules(moments, setup, angles), risk_factor(bound),
                       [(r.name, r.key) for r in resp], [r.rhs for r in resp],
                       sort!(collect(keys(U))), _orders(hd), U)
end

"the dimension of the box of a robust setup"
_dims(rs::RobustSetup) = length(rs.uncertain.box)

"""
    point_moments(rs, ξ; only = nothing) -> Vector{LimitMoments}

The [`LimitMoments`](@ref) of every limit of the [`RobustSetup`](@ref) `rs` at
the latent point `ξ`, or of the limit at position `only`, alone.
"""
function point_moments(rs::RobustSetup, ξ; only::Union{Nothing,Int} = nothing)
    update_system!(rs.system, data_at(rs.data, rs.uncertain, ξ))
    resp = limit_responses(rs.system; only)
    ks   = only === nothing ? rs.keys : rs.keys[only:only]
    [(r.name, r.key) for r in resp] == ks ||
        error("the limits changed at ξ = $ξ, a parameter point must not change the shape of the network")

    return limit_moments(resp, rs.moments, rs.setup, rs.angles; rs.rules)
end

"""
    evaluated_moments(rs, ξ) -> Vector{LimitMoments}

[`point_moments`](@ref) by the [`LimitEvaluator`](@ref) of the
[`RobustSetup`](@ref) `rs`, without touching its response system, so calls may
run in parallel, see [`_each_point`](@ref).
"""
evaluated_moments(rs::RobustSetup, ξ) =
    limit_moments(limit_responses(rs.evaluator, ξ), rs.moments, rs.setup, rs.angles; rs.rules)

"""
    _each_point(f, points) -> Vector

`f` at every one of `points`, as one task each on the threads Julia was started
with, the results in the order of `points`, so they do not depend on the threads.
"""
_each_point(f, points) = fetch.([Threads.@spawn f(ξ) for ξ in points])

"""
    limit_violation(rs, ξ, j, g) -> Float64

The normalized violation, see `_violation`, of the limit at position `j` of the
[`RobustSetup`](@ref) `rs` at the latent point `ξ` for the hosting decision `g`,
by the [`LimitEvaluator`](@ref): that limit at its own orders, without touching
the response system, so calls may run in parallel.
"""
limit_violation(rs::RobustSetup, ξ, j::Int, g::Vector{Float64}) =
    _violation(only(limit_moments([limit_response(rs.evaluator, ξ, j)], rs.moments, rs.setup, rs.angles; rs.rules)),
               rs, j, g)

################################################################################
# Compact limits                                                               #
################################################################################

"""
    _CompactLimit

One limit at one point as a hosting decision `g` over the coordinates of a
[`RobustSetup`](@ref) needs it: `E[X] = μ ⋅ g[at]` and `Var[X] = g[at]ᵀ M g[at]`,
`at` the positions of its coordinates.
"""
struct _CompactLimit
    at::Vector{Int}
    μ ::Vector{Float64}
    M ::Matrix{Float64}
end

"the compact form of the [`LimitMoments`](@ref) `l` over the coordinates `coords`"
function _CompactLimit(l::LimitMoments, coords::Vector{Int})
    cs = sort!(collect(keys(l.mean)))
    S  = isempty(l.spread) ? zeros(0, length(cs)) : reduce(hcat, [l.spread[c] for c in cs])

    return _CompactLimit([searchsortedfirst(coords, c) for c in cs], [l.mean[c] for c in cs], S' * S)
end

"""
    _violation(l, g, λ, rhs)

The normalized violation of a limit at a hosting decision `g`: `F / rhs − 1`,
`F = E[X] + λ √Var[X]`, or `F − rhs` where the bound is not positive.
"""
function _violation(l::_CompactLimit, g::Vector{Float64}, λ::Float64, rhs::Float64)
    gl = g[l.at]
    F  = LinearAlgebra.dot(l.μ, gl) + λ * sqrt(max(LinearAlgebra.dot(gl, l.M, gl), 0.0))

    return rhs > 0 ? F / rhs - 1 : F - rhs
end

_violation(l::LimitMoments, rs::RobustSetup, j::Int, g::Vector{Float64}) =
    _violation(_CompactLimit(l, rs.coords), g, rs.factor, rs.rhs[j])

"""
    hosting_decision(rs, magnitudes) -> Vector{Float64}

The hosting decision `g` of the [`RobustSetup`](@ref) `rs`, the squared magnitude
per harmonic coordinate, from `magnitudes`, the magnitude per order, e.g., the
`"i_unit_magn"` of a solution. An order `magnitudes` lacks draws nothing.
"""
hosting_decision(rs::RobustSetup, magnitudes::AbstractDict) =
    [get(magnitudes, rs.order[c], 0.0)^2 for c in rs.coords]

"""
    point_violations(rs, ξ, g) -> Vector{Float64}

The normalized violation of every limit of the [`RobustSetup`](@ref) `rs` at
the latent point `ξ` for the hosting decision `g`, see [`hosting_decision`](@ref):
`F / rhs − 1` with `F` the chance bound of the limit, or `F − rhs` where its
bound is not positive. In the order of `rs.keys`.
"""
point_violations(rs::RobustSetup, ξ, g::Vector{Float64}) =
    [_violation(m, rs, j, g) for (j, m) in enumerate(evaluated_moments(rs, ξ))]

"""
    sample_limits(rs, ξ, g; samples = 20_000, rng = Random.default_rng()) -> Vector{Vector{Float64}}

`samples` draws of the random part of every limit of the [`RobustSetup`](@ref)
`rs` at the latent point `ξ` for the hosting decision `g`, see
[`hosting_decision`](@ref), i.e., `Σ_c g_c |y_c|²` with the angles drawn as in
[`solve_shhc_calibrated`](@ref). Their mean is the mean of [`point_moments`](@ref)
for `g`. In the order of `rs.keys`.
"""
function sample_limits(rs::RobustSetup, ξ, g::Vector{Float64};
                       samples::Int = 20_000, rng = Random.default_rng())
    update_system!(rs.system, data_at(rs.data, rs.uncertain, ξ))
    draws = _sample_squares(limit_responses(rs.system), rs.setup, rs.angles, rs.order, samples, rng)
    gc    = Dict(zip(rs.coords, g))

    return [sum((get(gc, c, 0.0) .* d for (c, d) in dr); init = zeros(samples)) for dr in draws]
end

################################################################################
# The dictionary                                                               #
################################################################################

"""
    ParameterDictionary

The points of the oracle, latent, with every limit at each in compact form.
`labels[s]` says where point `s` came from: `:nominal`, `:vertex`, `:corner`,
`:background` or `:refined`, the last added by [`pessimize!`](@ref).
"""
struct ParameterDictionary
    points::Vector{Vector{Float64}}
    labels::Vector{Symbol}
    limits::Vector{Vector{_CompactLimit}}
end

"append the latent `points` to `dict` with `label`, and return their indices"
function _add_points!(dict::ParameterDictionary, rs::RobustSetup, points, label::Symbol)
    limits = _each_point(ξ -> [_CompactLimit(l, rs.coords) for l in evaluated_moments(rs, ξ)], points)
    for (ξ, l) in zip(points, limits)
        push!(dict.points, collect(Float64, ξ))
        push!(dict.labels, label)
        push!(dict.limits, l)
    end

    return (length(dict.points) - length(points) + 1):length(dict.points)
end

"""
    _corners(dict, rs)

The corners the means predict: per limit with a positive bound and per
coordinate, the vertex that pushes its mean up, by the sign of its sensitivity
to every latent coordinate, central differences of step `1e-4` at the nominal
point; a sensitivity within `1e-6` of the largest of its limit and coordinate
keeps that coordinate at the middle of its interval. Independent of the hosting decision.
"""
function _corners(dict::ParameterDictionary, rs::RobustSetup)
    d, δ, ξ0 = _dims(rs), 1e-4, nominal_latent(rs.uncertain.box)
    means(ξ) = [l.μ for l in (_CompactLimit(m, rs.coords) for m in evaluated_moments(rs, ξ))]
    slopes   = _each_point(1:d) do i
        e = zeros(d); e[i] = δ
        (means(clamp.(ξ0 .+ e, -1, 1)) .- means(clamp.(ξ0 .- e, -1, 1))) ./ (2δ)
    end
    corners = Vector{Float64}[]
    for j in eachindex(rs.keys), a in eachindex(first(dict.limits)[j].μ)
        rs.rhs[j] > 0 || continue
        s = [slopes[i][j][a] for i in 1:d]
        τ = 1e-6 * maximum(abs, s; init = 0.0)
        push!(corners, [abs(x) <= τ ? 0.0 : sign(x) for x in s])
    end

    return unique(corners)
end

"""
    build_dictionary(rs; nbackground = 1024, vertices = d <= 10, corners = !vertices,
                     seed = 1) -> ParameterDictionary

The points of the oracle for the [`RobustSetup`](@ref) `rs`: the nominal point,
every vertex of the box (`vertices`), the corners the means predict (`corners`,
see `_corners`) and `nbackground` [`background_points`](@ref) from `seed`. The
worst case of a limit often sits at a corner, which random points in many
dimensions rarely reach.
"""
function build_dictionary(rs::RobustSetup; nbackground::Int = 1024,
                          vertices::Bool = _dims(rs) <= 10, corners::Bool = !vertices,
                          seed::Integer = 1)
    d    = _dims(rs)
    dict = ParameterDictionary(Vector{Float64}[], Symbol[], Vector{_CompactLimit}[])
    _add_points!(dict, rs, [nominal_latent(rs.uncertain.box)], :nominal)
    vertices && _add_points!(dict, rs, vec([collect(v) for v in Iterators.product(ntuple(_ -> (-1.0, 1.0), d)...)]), :vertex)
    corners  && _add_points!(dict, rs, _corners(dict, rs), :corner)
    _add_points!(dict, rs, background_points(rs.uncertain.box, nbackground; seed), :background)

    return dict
end

"""
    dictionary_violations(dict, rs, g) -> Matrix{Float64}

The normalized violation, see `_violation`, of every limit (rows) at every
point of `dict` (columns) for the hosting decision `g`, a vector over the
coordinates of the [`RobustSetup`](@ref) `rs`.
"""
dictionary_violations(dict::ParameterDictionary, rs::RobustSetup, g::Vector{Float64}) =
    [_violation(dict.limits[s][j], g, rs.factor, rs.rhs[j])
     for j in eachindex(rs.keys), s in eachindex(dict.points)]

################################################################################
# The oracle                                                                   #
################################################################################

"""
    _ascend(f, ξ0; iters, fd)

Projected gradient ascent of `f` over `[-1, 1]^d` from `ξ0`: the gradient by
central differences of step `fd`, a normalized step halved until `f` improves,
at most `iters` steps, and none once no step improves. An improvement counts
above `1e-9`, far below the tolerance of the method and above the rounding of
`f`, which would otherwise decide how long the ascent goes on at a maximum.
"""
function _ascend(f, ξ0::Vector{Float64}; iters::Int, fd::Real)
    ξ, fξ, d = copy(ξ0), f(ξ0), length(ξ0)
    for _ in 1:iters
        ∇ = map(1:d) do i
            e = zeros(d); e[i] = fd
            (f(clamp.(ξ .+ e, -1, 1)) - f(clamp.(ξ .- e, -1, 1))) / 2fd
        end
        n = LinearAlgebra.norm(∇)
        n > 0 || break
        α, improved = 0.5, false
        while α > 1e-3
            x  = clamp.(ξ .+ α .* ∇ ./ n, -1, 1)
            fx = f(x)
            if fx > fξ + 1e-9
                ξ, fξ, improved = x, fx, true
                break
            end
            α /= 2
        end
        improved || break
    end

    return ξ, fξ
end

"""
    pessimize!(dict, rs, g; ncons = 5, starts = 3, iters = 10, fd = 1e-3, margin = Inf)
        -> (violation, point)

The approximate pessimizing oracle for the hosting decision `g`, a vector over
the coordinates of the [`RobustSetup`](@ref) `rs`:

1. every limit at every point of `dict`;
2. for the `ncons` most violated limits, among those within `margin` of their
   bound somewhere in `dict`, a projected gradient ascent on that limit from
   its `starts` worst points, `iters` steps, central differences of step `fd`
   in latent coordinates, the ascents in parallel on the threads Julia was
   started with;
3. in the order of the limits and starts, so the result does not depend on the
   threads, every point an ascent improves joins `dict` as `:refined`, so the
   dictionary keeps what the oracle learnt, and raises every limit it violates
   more.

Returns the worst violation found for every limit, in the order of `rs.keys`,
and the index in `dict` of the point attaining it. The effort is `ncons`,
`margin`, `starts` and `iters`; the sign-off of the cutting set runs it at its
largest (Mutapcic & Boyd, 2009, §5.1).
"""
function pessimize!(dict::ParameterDictionary, rs::RobustSetup, g::Vector{Float64};
                    ncons::Int = 5, starts::Int = 3, iters::Int = 10, fd::Real = 1e-3, margin::Real = Inf)
    V     = dictionary_violations(dict, rs, g)
    worst = vec(maximum(V; dims = 2))
    point = [argmax(view(V, j, :)) for j in axes(V, 1)]

    near  = [j for j in sortperm(worst; rev = true) if worst[j] >= -margin]
    pairs = [(j, dict.points[s]) for j in near[1:min(ncons, length(near))]
                                 for s in sortperm(V[j, :]; rev = true)[1:min(starts, size(V, 2))]]
    found = _each_point(((j, ξ0),) -> _ascend(ξ -> limit_violation(rs, ξ, j, g), ξ0; iters, fd), pairs)
    for ((j, _), (ξ, fξ)) in zip(pairs, found)
        fξ > worst[j] || continue
        k = only(_add_points!(dict, rs, [ξ], :refined))
        for i in eachindex(worst)                  # a new point may raise every limit
            v = _violation(dict.limits[k][i], g, rs.factor, rs.rhs[i])
            v > worst[i] && (worst[i] = v; point[i] = k)
        end
    end

    return worst, point
end
