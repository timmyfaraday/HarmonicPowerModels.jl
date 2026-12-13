isdefined(@__MODULE__, :STUDIES) || include(joinpath(@__DIR__, "builders.jl"))

function report(io, args...)
    println(io, args...)
    println(args...)
    flush(io)
end

function runstudy(s, io)
    lines = IOBuffer()
    header(lines, s)
    declarations(lines, s)
    text = String(take!(lines))
    print(io, text)
    print(text)
    source = s.config.network
    label = source.kind == "scenario" ? "IEEE 30-bus, " * source.scenario : source.file
    report(io, label, ", ", length(s.details),
        " branches from LineCableModels, ", length(s.units), " units, ε = ",
        s.config.epsilon, ", ", s.config.bound,
        s.moments isa WorstCaseMoments ? ", no recombination (worst-case alignment)" : "",
        ", ", Threads.nthreads(), " threads")
    nom = nominal_capacity(s)
    report(io, @sprintf("nominal stochastic: %.6f (%s)",
        nom["upper_bound"], nom["termination_status"]))
    isempty(nom["solution"]["i_unit_magn"]) && report(io, "nominal solution: ", nom["solution"])
    flush(io)
    t = @elapsed res = robust(s; posterior = s.config.posterior)
    report(io,
        @sprintf("robust: %.6f  [LB %.6f, UB %.6f, gap %.1e], %d iterations, %.0f s, %s",
            res["lower_bound"], res["lower_bound"], res["upper_bound"], res["gap"],
            res["iterations"], t, res["signed_off"] ? "signed off" : "NOT signed off"))
    report(io, "robust master termination: ", res["termination_status"])
    rob, nmaster = res["solution"]["i_unit_magn"], nom["master_solution"]["i_unit_magn"]
    isempty(rob) && report(io, "solution: ", res["solution"])
    if isempty(rob) || isempty(nmaster)
        report(io, "Harmonic ratios not evaluated: an empty solution has no harmonic currents.")
    else
        report(io, "per harmonic, robust / nominal: ",
            join([@sprintf("h%d %.3f", h, rob[h] / nmaster[h]) for h in s.config.harmonics], ", "))
        report(io, "per sequence, Σ_h I_h nominal → robust [pu]: ",
            join([@sprintf("%s %.6f → %.6f", nameof(typeof(sequence)),
                     sum((get(nmaster, h, 0.0) for h in s.config.harmonics
                          if harmonic_sequence(h) == sequence); init = 0.0),
                     sum((get(rob, h, 0.0) for h in s.config.harmonics
                          if harmonic_sequence(h) == sequence); init = 0.0))
                  for sequence in (PositiveSequence(), NegativeSequence(), ZeroSequence())],
                ", "))
    end
    if isempty(rob)
        report(io, "Posterior check not evaluated: the solution is empty.")
    else
        pr = res["posterior"]
        report(io,
            @sprintf("a posteriori (%d random points): worst %+.2e (%s), violated at %.1f %%",
                s.config.posterior, pr.max_violation, string(pr.limit),
                100pr.violated_fraction))
    end
    solves = lcm_solves(s)
    report(io, "LineCableModels solves (sum of circuit table sizes): ", solves)
    flush(io)
    return (; robust = res, nominal = nom, elapsed = t, solves)
end

function main(path)
    mkpath(joinpath(STUDIES, "output"))
    dest = joinpath(STUDIES, "output", splitext(basename(path))[1] * ".txt")
    failed = open(dest, "w") do io
        try
            s = study(path)
            runstudy(s, io)
            return false
        catch err
            report(io, "Run failed:")
            showerror(io, err)
            println(io)
            showerror(stderr, err, catch_backtrace())
            println(stderr)
            return true
        end
    end
    return failed
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: run.jl cases/<case>.toml")
    main(only(ARGS)) && exit(1)
end
