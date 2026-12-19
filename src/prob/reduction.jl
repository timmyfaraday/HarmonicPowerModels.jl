################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 sHHC_SOC: the reduced stochastic hosting capacity on    #
#          the responses of the limits (D10), typed moment models, the         #
#          empirical calibration of the chance bound                           #
################################################################################
#                                                                              #
# Under absolute equality every source draws one magnitude `I_c` per harmonic  #
# coordinate `c`, so a limited quantity is `x_c = I_c ∑_u R_{c,u} e^{jφ_{u,c}}`#
# and its square over the harmonics `X = ∑_c g_c |y_c|²`, `g_c = I_c²`, with   #
# `y_c` random and the responses `R` data, see [`limit_responses`](@ref). A    #
# moment model gives the mean and a factor of the covariance of `|y_c|²`, so   #
#   E[X] = ∑_c μ_c g_c,   Var[X] = ‖∑_c σ_c g_c‖²,                             #
# and the chance constraint `E[X] + λ √Var[X] ≤ rhs` is a second order cone in #
# `g`. With `I_c² ≤ g_c` the program maximizing `∑_c U_c I_c` is convex.       #
################################################################################

export AbstractMomentModel, ExpansionMoments, ExactMoments, WorstCaseMoments
export LimitMoments, limit_moments, solve_shhc_reduced, solve_shhc_calibrated

################################################################################
# Moment models                                                                #
################################################################################

"""
    AbstractMomentModel

How the reduced stochastic hosting capacity takes the mean and the covariance
of the squared quantities over the harmonics, see [`limit_moments`](@ref) (D5).
"""
abstract type AbstractMomentModel end

"""
    ExpansionMoments()

The moments of the polynomial chaos expansion of the angles, see
[`PCESetup`](@ref), the same as the full stochastic model has. The default.
"""
struct ExpansionMoments <: AbstractMomentModel end

"""
    ExactMoments(; nquad = 60)

The exact moments of the squared quantities, see
[`exact_quadratic_moments`](@ref), whatever the degree of the expansion, by
`nquad` Gauss nodes per germ. The sources are independent: no
[`TypeGerm`](@ref).
"""
Base.@kwdef struct ExactMoments <: AbstractMomentModel
    nquad::Int = 60
end

"""
    WorstCaseMoments()

No recombination: the contributions of the sources align at every quantity,
so `|y_c|² = (∑_u |R_{c,u}|)²`, without variance. The angles play no part.
"""
struct WorstCaseMoments <: AbstractMomentModel end

"""
    LimitMoments

One limit of the reduced problem: `E[X] + λ √Var[X] ≤ rhs` with
`E[X] = ∑_c mean[c] g_c` and `Var[X] = ‖∑_c spread[c] g_c‖²`, see the header of
this file. `name` and `key` are those of its [`LimitResponse`](@ref).
"""
struct LimitMoments
    name  ::Symbol
    key   ::Any
    mean  ::Dict{Int,Float64}
    spread::Dict{Int,Vector{Float64}}
    rhs   ::Float64
end

"""
    limit_moments(responses, model, setup, angles; rules = moment_rules(model, setup, angles))
        -> Vector{LimitMoments}

The [`LimitMoments`](@ref) of every [`LimitResponse`](@ref) under the
[`AbstractMomentModel`](@ref) `model`, the angles given by `setup`, a
[`PCESetup`](@ref), and `angles`, an [`AngleUncertainty`](@ref). `rules` is what
the model computes once for all responses, see [`moment_rules`](@ref).
"""
function limit_moments end

"""
    moment_rules(model, setup, angles)

What the [`AbstractMomentModel`](@ref) `model` computes once for every limit at
every point: for [`ExactMoments`](@ref) the harmonic coordinates of the angles
and their [`_PhasorGrams`](@ref), `nothing` for the others.
"""
moment_rules(::AbstractMomentModel, ::PCESetup, ::AngleUncertainty) = nothing
function moment_rules(model::ExactMoments, setup::PCESetup, angles::AngleUncertainty)
    sources = sort!(collect(keys(setup.germ)))
    cs      = sort!(unique(last.(collect(keys(setup.support)))))
    ranges  = [[get(setup.support, (u, c), (0.0, 0.0)) for u in sources] for c in cs]
    return (coords = cs, grams = _PhasorGrams(ranges, [_shape(angles, u) for u in sources]; model.nquad))
end

function limit_moments(responses::Vector{LimitResponse}, ::WorstCaseMoments, ::PCESetup, ::AngleUncertainty;
                       rules = nothing)
    return [LimitMoments(r.name, r.key, Dict(c => sum(abs, R)^2 for (c, R) in r.response),
                         Dict{Int,Vector{Float64}}(), r.rhs) for r in responses]
end

function limit_moments(responses::Vector{LimitResponse}, ::ExpansionMoments, setup::PCESetup, ::AngleUncertainty;
                       rules = nothing)
    sources = sort!(collect(keys(setup.germ)))
    lifted  = sort!([l for l in keys(setup.products) if l != 1])
    zero_a  = zeros(ComplexF64, length(setup.rows))

    # the coefficients of the square of `y_c = ∑_u R_u a_{u,c}` on every lifted row
    function square(R, c)
        y = sum(R[s] .* get(setup.coef, (u, c), zero_a) for (s, u) in enumerate(sources))
        return Dict(l => sum(t * real(y[a] * conj(y[b])) for (a, b, t) in terms; init = 0.0)
                    for (l, terms) in setup.products)
    end

    return map(responses) do r
        w = Dict(c => square(R, c) for (c, R) in r.response)
        LimitMoments(r.name, r.key, Dict(c => w[c][1] for c in keys(w)),
                     Dict(c => [sqrt(setup.basis.sp2[l]) * w[c][l] for l in lifted] for c in keys(w)),
                     r.rhs)
    end
end

function limit_moments(responses::Vector{LimitResponse}, model::ExactMoments, setup::PCESetup, angles::AngleUncertainty;
                       rules = moment_rules(model, setup, angles))
    isempty(angles.types) ||
        throw(ArgumentError("exact moments need independent sources, a converter type shares a germ"))
    limits  = Vector{LimitMoments}(undef, length(responses))

    # the limits on the same harmonics together, no limit computes a harmonic it
    # does not hold
    groups = Dict{Vector{Int},Vector{Int}}()
    for (q, r) in enumerate(responses)
        push!(get!(() -> Int[], groups, sort!(collect(keys(r.response)))), q)
    end
    for (cs, qs) in groups
        at      = [only(searchsorted(rules.coords, c)) for c in cs]
        moments = _exact_quadratic_moments([[responses[q].response[c] for c in cs] for q in qs], rules.grams, at)
        for (q, (mean, cov)) in zip(qs, moments)
            coef = _moment_coefficients(mean, cov)
            limits[q] = LimitMoments(responses[q].name, responses[q].key,
                                     Dict(c => coef[k][1] for (k, c) in enumerate(cs)),
                                     Dict(c => coef[k][2:end] for (k, c) in enumerate(cs)), responses[q].rhs)
        end
    end

    return limits
end

################################################################################
# The reduced program                                                          #
################################################################################

"""
    _reduced_program(limits, factors, U, optimizer) -> (model, I, S)

The program of the header of this file over the [`LimitMoments`](@ref)
`limits`, each held by the chance factor in `factors`, with `U[c]` the number
of sources at coordinate `c`; `I[c]` the magnitude at coordinate `c` and `S`
the scale of the objective. The variables are scaled, `I_c = s_c I'_c` with
`s_c` the largest `I_c` the means alone allow, and every row is divided by its
bound: unscaled, `g_c` is of the order of `1e-7` pu, the tolerance of a conic
solver. More limits join it by [`_chance_row!`](@ref).
"""
function _reduced_program(limits::Vector{LimitMoments}, factors::Vector{Float64},
                          U::Dict{Int,Int}, optimizer)
    cs = sort!(collect(keys(U)))
    s  = Dict(c => minimum((sqrt(l.rhs / l.mean[c]) for l in limits
                            if get(l.mean, c, 0.0) > 0 && l.rhs > 0); init = Inf) for c in cs)
    s  = Dict(c => isfinite(v) ? v : 1.0 for (c, v) in s)

    model = JuMP.Model(optimizer)
    JuMP.@variable(model, Ip[c in cs] >= 0)
    JuMP.@variable(model, gp[c in cs] >= 0)
    for c in cs
        JuMP.@constraint(model, [gp[c], 0.5, Ip[c]] in JuMP.RotatedSecondOrderCone())
    end
    model[:g] = Dict(c => s[c]^2 * gp[c] for c in cs)
    for (l, λ) in zip(limits, factors)
        _chance_row!(model, l, λ)
    end

    S = sum(U[c] * s[c] for c in cs; init = 0.0)
    S > 0 || (S = 1.0)
    JuMP.@objective(model, Max, sum(U[c] * s[c] / S * Ip[c] for c in cs; init = 0.0))

    return model, Dict(c => s[c] * Ip[c] for c in cs), S
end

"""
    _chance_row!(model, limit, λ)

Add the chance constraint `E[X] + λ √Var[X] ≤ rhs` of the [`LimitMoments`](@ref)
`limit` to a reduced program, see [`_reduced_program`](@ref), divided by its
bound: a second order cone, or a linear row where it has no variance. A bound
the fundamental already takes holds the harmonics at zero there.
"""
function _chance_row!(model::JuMP.Model, l::LimitMoments, λ::Real)
    g = model[:g]
    E = JuMP.@expression(model, sum(μ * g[c] for (c, μ) in l.mean; init = 0.0))
    if l.rhs <= 0
        @warn "the fundamental point takes $(l.name) $(l.key) to its limit, the harmonics have no room left there" maxlog = 10
        return JuMP.@constraint(model, E <= l.rhs)
    end
    σ = 1 / l.rhs
    (λ <= 0 || isempty(l.spread)) && return JuMP.@constraint(model, σ * E <= 1)
    k = length(first(values(l.spread)))
    V = [JuMP.@expression(model, sum(v[j] * g[c] for (c, v) in l.spread)) for j in 1:k]

    return JuMP.@constraint(model, [σ * (l.rhs - E) / λ; σ .* V] in JuMP.SecondOrderCone())
end

"the number of sources in service at every harmonic coordinate of `data`"
function _sources_per_harmonic(data::NetworkData)
    dim = dimension(data)
    return Dict(coordinates(dim, n).harmonic => length(ids(network(data), HarmonicSource; nw = n))
                for n in nw_ids(data))
end

"the order of every harmonic coordinate of `data`"
_orders(data::NetworkData) =
    Dict(coordinates(dimension(data), n).harmonic => harmonic_order(data, n) for n in nw_ids(data))

"""
    _solve_reduced(order, U, limits, factors, optimizer) -> (result, I)

Solve the reduced program and return a result: `"termination_status"`,
`"objective"`, the total magnitude `∑_c U_c I_c`, and under `"solution"` the
magnitude every source draws per order `order[c]`, `"i_unit_magn"`; and the
magnitudes `I` per coordinate, empty where nothing solved.
"""
function _solve_reduced(order::Dict{Int,Int}, U, limits, factors, optimizer)
    model, Iv, S = _reduced_program(limits, factors, U, optimizer)
    JuMP.set_silent(model)
    JuMP.optimize!(model)
    status = JuMP.termination_status(model)
    I      = JuMP.has_values(model) ? Dict(c => JuMP.value(v) for (c, v) in Iv) : Dict{Int,Float64}()

    result = Dict{String,Any}(
        "termination_status" => status,
        "objective"          => isempty(I) ? NaN : S * JuMP.objective_value(model),
        "solve_time"         => JuMP.solve_time(model),
        "solution"           => Dict{String,Any}("i_unit_magn" => Dict(order[c] => v for (c, v) in I)))

    return result, I
end

"""
    solve_shhc_reduced(data, optimizer, fundamental, angles; moments = ExpansionMoments(),
                       angle_reference = LocalAngle(), bound = CantelliBound(0.05))

Solve the reduced stochastic hosting capacity under [`AbsoluteEquality`](@ref)
over the harmonics of `data`, see [`harmonics_only`](@ref), around the
[`FundamentalPoint`](@ref) `fundamental` with the random angles `angles`, an
[`AngleUncertainty`](@ref), see the header of this file (D10). `moments` is an
[`AbstractMomentModel`](@ref) and `bound` the [`AbstractChanceBound`](@ref)
every limit holds by. `optimizer` takes second order cones, e.g., Clarabel.
The responses need no solver, see [`limit_responses`](@ref).

With [`ExpansionMoments`](@ref) the program is the full stochastic model under
absolute equality, see [`solve_shhc`](@ref), solved as a convex one. The
result holds the magnitude every source draws per order under
`"solution"`, `"i_unit_magn"`.
"""
function solve_shhc_reduced(data::NetworkData, optimizer, fundamental::FundamentalPoint, angles::AngleUncertainty;
                            moments::AbstractMomentModel = ExpansionMoments(),
                            angle_reference::AbstractAngleReference = LocalAngle(),
                            bound::AbstractChanceBound = CantelliBound(0.05))
    hd     = harmonics_only(data)
    setup  = pce_setup(hd, angles, fundamental, angle_reference, bound)
    limits = limit_moments(limit_responses(hd, fundamental), moments, setup, angles)

    return first(_solve_reduced(_orders(hd), _sources_per_harmonic(hd), limits,
                                [risk_factor(bound, l.name, l.key) for l in limits], optimizer))
end

################################################################################
# The empirical calibration                                                    #
################################################################################

"""
    _sample_squares(responses, setup, angles, order, samples, rng) -> Vector{Dict{Int,Vector{Float64}}}

Per [`LimitResponse`](@ref), per harmonic coordinate, `samples` draws of
`|y_c|²`, with the germs drawn from their Beta distributions and the angles in
the frame of the network, see [`PCESetup`](@ref). `order[c]` is the order of
coordinate `c`.
"""
function _sample_squares(responses::Vector{LimitResponse}, setup::PCESetup, angles::AngleUncertainty,
                         order::Dict{Int,Int}, samples::Int, rng)
    sources = sort!(collect(keys(setup.germ)))
    T       = length(angles.types)
    ωu      = [rand(rng, Distributions.Beta(_shape(angles, u)...), samples) for u in sources]
    ωt      = [rand(rng, Distributions.Beta(angles.shape...), samples) for _ in 1:T]
    N       = length(sources)
    cs      = sort!(unique(c for r in responses for c in keys(r.response)))

    # the phasor of every source at every coordinate, per sample
    phasor = Dict{Int,Matrix{ComplexF64}}()
    for c in cs
        P = zeros(ComplexF64, samples, N)
        for (s, u) in enumerate(sources)
            haskey(setup.support, (u, c)) || continue
            lo, hi = setup.support[(u, c)]
            φ = lo .+ (hi - lo) .* ωu[s]
            _, t = setup.germ[u]
            if t != 0
                smin, smax = angles.types[t - N].shift[order[c]]
                φ .+= smin .+ (smax - smin) .* ωt[t - N]
            end
            P[:, s] .= cis.(φ)
        end
        phasor[c] = P
    end

    return [Dict(c => abs2.(phasor[c] * R) for (c, R) in r.response) for r in responses]
end

"""
    _empirical_factor(limit, draws, g, ε)

The factor `λ*` with which the bound of the [`LimitMoments`](@ref) `limit`
reproduces the sampled `(1 − ε)` quantile `q` of `X = ∑_c g_c |y_c|²`,
`λ* = (q − E[X]) / √Var[X]`, on the moments of the model in use, zero where
`X` has no variance. A limit on no coordinate that `g` hosts takes `g = 1`
there, since its factor does not depend on the scale of `g` then.
"""
function _empirical_factor(limit::LimitMoments, draws::Dict{Int,Vector{Float64}}, g::Dict{Int,Float64}, ε::Float64)
    gl = any(c -> get(g, c, 0.0) > 0, keys(limit.mean)) ? g : Dict(c => 1.0 for c in keys(limit.mean))
    X  = sum(get(gl, c, 0.0) .* d for (c, d) in draws)
    q  = sort(X)[clamp(ceil(Int, (1 - ε) * length(X)), 1, length(X))]
    E  = sum(get(gl, c, 0.0) * μ for (c, μ) in limit.mean; init = 0.0)
    σ  = isempty(limit.spread) ? 0.0 :
         LinearAlgebra.norm(sum(get(gl, c, 0.0) .* v for (c, v) in limit.spread))

    return σ > 0 ? max((q - E) / σ, 0.0) : 0.0
end

"""
    solve_shhc_calibrated(data, optimizer, fundamental, angles; ε = 0.05,
                          moments = ExpansionMoments(), angle_reference = LocalAngle(),
                          samples = 20_000, iterations = 6, tol = 1e-3,
                          rng = Random.default_rng())

[`solve_shhc_reduced`](@ref) with every limit held at risk `ε` by its own,
empirical, factor `λ*`: the factor with which the bound on the moments in use
reproduces the `(1 − ε)` quantile of `samples` draws of the angles. The
factor of a limit over several harmonics depends on the hosting decision, so
the solve starts from [`GaussianBound`](@ref)`(ε)` and recalibrates at its
solution, until the objective moves by at most `tol`, relatively, or after
`iterations` recalibrations.

The result adds the factor of every limit, `"factors"`, keyed by its
`(name, key)`, the number of recalibrations, `"iterations"`, and the objective
of every solve, `"objective_history"`.
"""
function solve_shhc_calibrated(data::NetworkData, optimizer, fundamental::FundamentalPoint, angles::AngleUncertainty;
                               ε::Real = 0.05, moments::AbstractMomentModel = ExpansionMoments(),
                               angle_reference::AbstractAngleReference = LocalAngle(),
                               samples::Int = 20_000, iterations::Int = 6, tol::Real = 1e-3,
                               rng = Random.default_rng())
    start     = GaussianBound(ε)
    hd        = harmonics_only(data)
    order     = _orders(hd)
    U         = _sources_per_harmonic(hd)
    setup     = pce_setup(hd, angles, fundamental, angle_reference, start)
    responses = limit_responses(hd, fundamental)
    limits    = limit_moments(responses, moments, setup, angles)
    draws     = _sample_squares(responses, setup, angles, order, samples, rng)

    factors     = fill(risk_factor(start), length(limits))
    result, I   = _solve_reduced(order, U, limits, factors, optimizer)
    history     = [result["objective"]]
    done        = 0
    for _ in 1:iterations
        isempty(I) && break
        g       = Dict(c => v^2 for (c, v) in I)
        factors = [_empirical_factor(l, d, g, Float64(ε)) for (l, d) in zip(limits, draws)]
        result, I = _solve_reduced(order, U, limits, factors, optimizer)
        done   += 1
        push!(history, result["objective"])
        abs(history[end] - history[end - 1]) <= tol * abs(history[end]) && break
    end

    result["factors"]           = Dict((l.name, l.key) => λ for (l, λ) in zip(limits, factors))
    result["iterations"]        = done
    result["objective_history"] = history

    return result
end
