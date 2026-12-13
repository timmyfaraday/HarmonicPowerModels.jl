include(joinpath(@__DIR__, "run.jl"))

"""
    constraint_signs(rs, g)

Differentiate the normalized violation of every positive-limit constraint of the
robust setup `rs` at the nominal point, for the hosting decision `g`, along each
latent coordinate. Use the shared half step on the latent scale and its
sensitivity zero band. Near a box endpoint the difference is one-sided.
Logarithmic axes keep their scale, as the latent scale follows it.
"""
function constraint_signs(rs, g)
    box = rs.uncertain.box
    centre = nominal_latent(box)
    positive = rs.rhs .> 0
    keys = rs.keys[positive]
    derivatives = zeros(length(keys), length(box))
    for j in 1:length(box)
        box.lower[j] == box.upper[j] && continue
        lower = max(-1.0, centre[j] - METHOD.difference_step)
        upper = min(1.0, centre[j] + METHOD.difference_step)
        left, right = copy(centre), copy(centre)
        left[j], right[j] = lower, upper
        derivatives[:, j] = (point_violations(rs, right, g)[positive] .-
                             point_violations(rs, left, g)[positive]) ./ (upper - lower)
    end
    signs = map(x -> abs(x) <= METHOD.zero_band ? 0 : Int(sign(x)), derivatives)
    return (; keys, derivatives, signs)
end

"""
    corner_adversary(rs, magnitudes)

Predict one adverse point per positive-limit constraint from its nominal signs.
Deduplicate the points and evaluate the hosting `magnitudes` at each.
Coordinates with zero sensitivity keep their nominal value.
The result is sampled evidence. Nonlinear constraints can have worse points elsewhere.
"""
function corner_adversary(rs, magnitudes)
    g = hosting_decision(rs, magnitudes)
    box = rs.uncertain.box
    centre = nominal_latent(box)
    positive = rs.rhs .> 0
    sensitivities = constraint_signs(rs, g)
    corners = unique([[sign > 0 ? 1.0 : sign < 0 ? -1.0 : centre[j]
                       for (j, sign) in enumerate(row)]
                      for row in eachrow(sensitivities.signs)])
    observations = map(corners) do ξ
        v = point_violations(rs, ξ, g)[positive]
        k = argmax(v)
        (max_violation = v[k], limit = rs.keys[positive][k])
    end
    worst = argmax([o.max_violation for o in observations])
    return (; max_violation = observations[worst].max_violation,
        limit = observations[worst].limit, point = latent(box, corners[worst]),
        count = length(corners), corners, observations, sensitivities)
end

function comparison(io, paths...)
    reports = [joinpath(STUDIES, "output", splitext(basename(path))[1] * ".txt")
               for path in paths]
    return comparison(io, reports, paths...)
end

function comparison(io, reports::AbstractVector{<:AbstractString}, paths...)
    println(io, "Uncertainty levels and transfer to the source case")
    println(io, "HPM commit: ", readchomp(`git -C $STUDIES rev-parse HEAD`))
    println(io,
        "LCM version: ", pkgversion(LineCableModels))
    println(io, "Cases: ", join(paths, ", "))
    println(io, "Threads: ", Threads.nthreads(), "; solver: Clarabel; unchanged runner settings.")
    println(io, "Method parameters: ", METHOD)
    println(io,
        "level | nominal capacity | reported lower bound | upper bound | gap | iterations | LCM stored pairs | solve seconds | signed off | termination | nominal termination")
    flush(io)
    cases = [study(path) for path in paths]
    runs = NamedTuple[]
    for (case, own_report) in zip(cases, reports)
        label = splitext(basename(case.file))[1]
        println("Solving ", label)
        flush(stdout)
        result = open(own_report, "w") do own_io
            runstudy(case, own_io)
        end
        push!(runs, result)
        res = result.robust
        println(io, label, " | ", result.nominal["upper_bound"],
            " | ", res["lower_bound"], " | ",
            res["upper_bound"], " | ", res["gap"], " | ", res["iterations"], " | ",
            result.solves, " | ", result.elapsed, " | ", res["signed_off"],
            " | ", res["termination_status"],
            " | ", result.nominal["termination_status"])
        isempty(result.nominal["solution"]["i_unit_magn"]) &&
            println(io, label, ": nominal solution = ", result.nominal["solution"])
        isempty(res["solution"]["i_unit_magn"]) && println(io, label, ": solution = ", res["solution"])
        flush(io)
    end
    println(io, "level | harmonic | robust / nominal | robust current")
    for (case, result) in zip(cases, runs)
        label = splitext(basename(case.file))[1]
        rob, nmaster = result.robust["solution"]["i_unit_magn"], result.nominal["master_solution"]["i_unit_magn"]
        if isempty(rob) || isempty(nmaster)
            println(io, label, ": harmonic ratios not evaluated because a solution is empty.")
            continue
        end
        for h in case.config.harmonics
            println(io, label, " | ", h, " | ", rob[h] / nmaster[h], " | ", rob[h])
        end
    end
    println(io, "Posterior checks: 1024 random points, public HPM defaults (seed 2, tolerance 0.0001).")
    println(io,
        "Checks below evaluate positive-limit constraints. An infeasible nominal has no feasible capacity.")
    println(io, "solution | target case | maximum normalized violation | constraint | violated fraction")
    setups = [robust_setup(case) for case in cases]
    for i in eachindex(cases), j in eachindex(cases)

        if isempty(runs[i].robust["solution"]["i_unit_magn"])
            println(io, splitext(basename(cases[i].file))[1], " | ",
                splitext(basename(cases[j].file))[1],
                " | not evaluated: empty solution (", runs[i].robust["termination_status"], ")")
            continue
        end
        checked = posterior_check(setups[j], runs[i].robust["solution"]["i_unit_magn"]; n = 1024)
        println(io, splitext(basename(cases[i].file))[1],
            " | ", splitext(basename(cases[j].file))[1],
            " | ", checked.max_violation, " | ", checked.limit,
            " | ", checked.violated_fraction)
        flush(io)
    end
    println(io, "Corner adversary: nominal finite-difference signs, unique predicted corners.")
    println(io, "Positive own-case violations refute reported feasibility and its lower-bound certificate.")
    println(io, "Positive transfer violations refute feasibility of the level's solution on the source box.")
    println(io, "A transfer failure alone does not refute an own-case certificate.")
    println(io, "The adversary is not a proof of feasibility: resonance constraints can be nonmonotone.")
    println(io,
        "solution | target case | corners evaluated | maximum normalized violation | constraint | case-coordinate point")
    for i in eachindex(cases), j in eachindex(cases)

        if isempty(runs[i].robust["solution"]["i_unit_magn"])
            println(io, splitext(basename(cases[i].file))[1], " | ",
                splitext(basename(cases[j].file))[1],
                " | not evaluated: empty solution (", runs[i].robust["termination_status"], ")")
            continue
        end
        println("Corner adversary: ", basename(cases[i].file), " on ", basename(cases[j].file))
        flush(stdout)
        result = corner_adversary(setups[j], runs[i].robust["solution"]["i_unit_magn"])
        println(io, splitext(basename(cases[i].file))[1],
            " | ", splitext(basename(cases[j].file))[1],
            " | ", result.count, " | ", result.max_violation,
            " | ", result.limit, " | ", result.point)
        flush(io)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("usage: compare.jl cases/<source>.toml cases/<level>.toml ...")
    path = joinpath(STUDIES, "output", splitext(basename(first(ARGS)))[1] *
                                       "-comparison.txt")
    open(path, "w") do io
        comparison(io, ARGS...)
    end
end
