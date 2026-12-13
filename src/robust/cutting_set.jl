################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 src/robust/cutting_set.jl: the cutting set on the       #
#          reduced program, and the a-posteriori check                         #
################################################################################
#                                                                              #
# The robust hosting capacity holds the chance constraints of the reduced     #
# stochastic program, see [`solve_shhc_reduced`](@ref), at every point of the  #
# box. The cutting set (Mutapcic & Boyd, 2009, §5.1) alternates               #
#   optimization:  the master, the reduced program with the limits of a finite #
#                  set of points per limit, the nominal point to start with;   #
#   pessimization: the oracle, see [`pessimize!`](@ref);                       #
# and adds, for every violated limit, its worst point to its set.             #
#                                                                              #
# Bounds. The master relaxes the robust program, so its value is an upper     #
# bound. `g = 0` is a Slater point where every bound is positive, and every    #
# chance constraint is positively homogeneous of degree one in `g`, so the     #
# master's decision scaled by `1/(1 + v)`, i.e., `I/√(1 + v)`, with `v` the    #
# largest normalized violation, is feasible, and its value a lower bound. With #
# an approximate oracle both hold relative to the points evaluated; the       #
# a-posteriori check is the evidence beyond them.                              #
################################################################################

export solve_rhhc, posterior_check

"""
    solve_rhhc(data, optimizer, fundamental, angles, uncertain; moments = ExpansionMoments(),
               angle_reference = LocalAngle(), bound = CantelliBound(0.05), kwargs...)
    solve_rhhc(rs::RobustSetup, optimizer; nbackground = 1024, vertices = d <= 10,
               corners = !vertices, effort = (ncons = 5, starts = 3, iters = 10),
               signoff = (ncons = 20, margin = 0.1, starts = 3, iters = 20), tol = 1e-3,
               maxiter = 50, posterior = 0)

The robust hosting capacity under [`AbsoluteEquality`](@ref): the largest
magnitude per harmonic every source may draw such that every limit holds by its
chance bound at every point of the box of the [`UncertainLines`](@ref)
`uncertain`, by the cutting set, see the header of this file. The first form
builds the [`RobustSetup`](@ref) of the arguments; `optimizer` takes second
order cones.

- The dictionary of the oracle holds the nominal point, the vertices of the box
  (`vertices`) or the corners the means predict (`corners`), and `nbackground`
  background points, see [`build_dictionary`](@ref).
- Every iteration runs the oracle at `effort`, see [`pessimize!`](@ref). Once it
  finds no violation above `tol`, the sign-off runs it again at `signoff`
  before the method stops.
- The gap of the bounds is `1 − 1/√(1 + v)`, so `tol = 1e-3` stops below `5e-4`.

Returns a Dict with the `"termination_status"` of the last master,
`"upper_bound"` (its value), `"lower_bound"`, `"gap"`, under `"solution"` the
robust magnitude per order, `"i_unit_magn"`, the master's under
`"master_solution"`, the last `"max_violation"`, whether it `"signed_off"`, the
`"iterations"` and their `"history"`, the points added per limit,
`"scenarios"`, the `"dictionary"`, the `"setup"` and, where `posterior > 0`,
the [`posterior_check`](@ref) of the robust solution on that many random points
under `"posterior"`. A master not solved to optimality stops the method without
signing off, with the bounds and solution of the last iteration solved.
"""
solve_rhhc(data::NetworkData, optimizer, fundamental::FundamentalPoint, angles::AngleUncertainty,
           uncertain::UncertainLines; moments::AbstractMomentModel = ExpansionMoments(),
           angle_reference::AbstractAngleReference = LocalAngle(),
           bound::AbstractChanceBound = CantelliBound(0.05), kwargs...) =
    solve_rhhc(RobustSetup(data, fundamental, angles, uncertain; moments, angle_reference, bound),
               optimizer; kwargs...)

function solve_rhhc(rs::RobustSetup, optimizer; nbackground::Int = 1024,
                    vertices::Bool = _dims(rs) <= 10, corners::Bool = !vertices,
                    effort = (ncons = 5, starts = 3, iters = 10),
                    signoff = (ncons = 20, margin = 0.1, starts = 3, iters = 20),
                    tol::Real = 1e-3, maxiter::Int = 50, posterior::Int = 0)
    t0 = time()
    m0 = point_moments(rs, nominal_latent(rs.uncertain.box))
    master, Iv, S = _reduced_program(m0, fill(rs.factor, length(m0)), rs.U, optimizer)
    JuMP.set_silent(master)

    dict     = build_dictionary(rs; nbackground, vertices, corners)
    scen     = [Set{Int}(1) for _ in rs.keys]            # the nominal point holds already
    cache    = Dict{Int,Vector{LimitMoments}}(1 => m0)
    bounded  = rs.rhs .> 0
    history  = NamedTuple[]
    I        = Dict{Int,Float64}()
    v, UB, LB, status, signed_off = Inf, NaN, NaN, nothing, false

    for it in 1:maxiter
        JuMP.optimize!(master)
        status = JuMP.termination_status(master)
        if !JuMP.is_solved_and_feasible(master; allow_almost = true)
            @warn "solve_rhhc: the master did not solve to optimality, the method stops with the " *
                  "bounds and solution of the last iteration solved" status iteration = it
            break
        end
        UB = S * JuMP.objective_value(master)
        I  = Dict(c => max(JuMP.value(Iv[c]), 0.0) for c in rs.coords)
        g  = [I[c]^2 for c in rs.coords]

        worst, point = pessimize!(dict, rs, g; effort...)
        v = maximum(worst[bounded]; init = 0.0)
        if v <= tol
            worst, point = pessimize!(dict, rs, g; signoff...)
            v = maximum(worst[bounded]; init = 0.0)
            signed_off = v <= tol
        end
        LB = UB / sqrt(1 + max(v, 0.0))

        cuts = 0
        for j in eachindex(rs.keys)
            signed_off && break
            worst[j] > tol && !(point[j] in scen[j]) || continue
            m = get!(() -> point_moments(rs, dict.points[point[j]]), cache, point[j])
            _chance_row!(master, m[j], rs.factor)
            push!(scen[j], point[j])
            cuts += 1
        end
        push!(history, (iteration = it, max_violation = v, upper_bound = UB, lower_bound = LB,
                        cuts = cuts, time = time() - t0))
        (signed_off || cuts == 0) && break
    end
    !signed_off && !isempty(history) && last(history).cuts == 0 && v > tol &&
        @warn "solve_rhhc: violations above tol remain at points already cut, within the " *
              "tolerance of the master; the lower bound accounts for them"

    scale = 1 / sqrt(1 + max(v, 0.0))
    sol   = Dict(rs.order[c] => scale * m for (c, m) in I)
    return Dict{String,Any}(
        "termination_status" => status,
        "upper_bound"        => UB,
        "lower_bound"        => LB,
        "gap"                => isfinite(UB) && UB > 0 ? (UB - LB) / UB : NaN,
        "solution"           => Dict{String,Any}("i_unit_magn" => sol),
        "master_solution"    => Dict{String,Any}("i_unit_magn" => Dict(rs.order[c] => m for (c, m) in I)),
        "max_violation"      => v,
        "signed_off"         => signed_off,
        "iterations"         => length(history),
        "history"            => history,
        "scenarios"          => Dict(rs.keys[j] => sort!(collect(scen[j])) for j in eachindex(scen) if length(scen[j]) > 1),
        "dictionary"         => dict,
        "setup"              => rs,
        "posterior"          => posterior > 0 && !isempty(I) ? posterior_check(rs, sol; n = posterior, tol) : nothing,
        "solve_time"         => time() - t0)
end

"""
    posterior_check(rs, magnitudes; n = 1024, seed = 2, tol = 1e-4) -> NamedTuple

Check the hosting capacity `magnitudes`, the magnitude per order, e.g., the
`"i_unit_magn"` of a solution of [`solve_rhhc`](@ref), on `n` uniform random
points of the box of the [`RobustSetup`](@ref) `rs`, drawn from `seed`, that
the method did not use. With an approximate oracle this is the evidence of
robustness beyond the points the method evaluated (Mutapcic & Boyd, 2009, §5.1).

Returns the largest normalized violation over the limits with a positive bound,
`max_violation`, the `limit` and latent `point` attaining it, the share of
points with a violation above `tol`, `violated_fraction`, and `n`.
"""
function posterior_check(rs::RobustSetup, magnitudes::AbstractDict; n::Int = 1024, seed::Integer = 2,
                         tol::Real = 1e-4)
    g       = [get(magnitudes, rs.order[c], 0.0)^2 for c in rs.coords]
    rng     = Random.MersenneTwister(seed)
    bounded = findall(>(0), rs.rhs)
    vmax, jmax, ξmax, nviol = -Inf, 0, Float64[], 0
    for _ in 1:n
        ξ  = 2 .* rand(rng, _dims(rs)) .- 1
        ms = point_moments(rs, ξ)
        vs = [_violation(ms[j], rs, j, g) for j in bounded]
        k  = argmax(vs)
        vs[k] > tol && (nviol += 1)
        vs[k] > vmax && ((vmax, jmax, ξmax) = (vs[k], bounded[k], ξ))
    end

    return (max_violation = vmax, limit = rs.keys[jmax], point = ξmax,
            violated_fraction = nviol / n, n = n)
end
