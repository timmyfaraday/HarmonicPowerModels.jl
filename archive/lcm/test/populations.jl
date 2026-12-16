@testset "Converter populations" begin
    reference = study("cases/ieee30-tom.toml")
    angles = reference.angles
    @test length(reference.units) == 21
    @test all(h -> angles.support[h] == table(PCE_PARAMS, h), reference.config.harmonics)
    @test angles.shape == shape(PCE_PARAMS)
    @test isempty(angles.unit_shape) && isempty(angles.unit_support)
    @test reference.bound == GaussianBound(reference.config.epsilon)
    @test reference.moments == ExpansionMoments()

    mktempdir() do directory
        path = joinpath(directory, "population.toml")
        for population in ("diode", "thyristor", "mix")
            rows = Dict("base" => "ieee30-tom",
                "population" => Dict("value" => population, "origin" => "test"))
            open(path, "w") do io
                TOML.print(io, rows)
            end
            s = study(path)
            if population == "diode"
                @test same_angles(s.angles, angles)
            elseif population == "thyristor"
                @test s.angles.shape == shape(PCE_PARAMS_THYRISTOR)
                for h in s.config.harmonics
                    @test s.angles.support[h] == table(PCE_PARAMS_THYRISTOR, h)
                end
            else
                @test count(u -> s.angles.unit_shape[u] == shape(PCE_PARAMS), s.units) == 11
                @test count(u -> s.angles.unit_shape[u] == shape(PCE_PARAMS_THYRISTOR),
                    s.units) == 10
                for (i, u) in enumerate(s.units)
                    params = isodd(i) ? PCE_PARAMS : PCE_PARAMS_THYRISTOR
                    @test s.angles.unit_shape[u] == shape(params)
                    for h in s.config.harmonics
                        @test s.angles.unit_support[(u, h)] == table(params, h)
                    end
                end
            end
        end
        # List order does not select the converter type: sorted load ids do.
        rows = Dict("base" => "ieee30-tom", "units" => Dict("value" => [9, 2, 7]),
            "population" => Dict("value" => "mix", "origin" => "test"))
        open(path, "w") do io
            TOML.print(io, rows)
        end
        s = study(path)
        @test [s.bus[u] for u in s.units] == load_buses(s.case)[[2, 7, 9]]
        for (i, u) in enumerate(s.units)
            params = isodd(i) ? PCE_PARAMS : PCE_PARAMS_THYRISTOR
            @test s.angles.unit_shape[u] == shape(params)
        end
        # A variant replaces complete top-level records.
        rows["harmonics"] = Dict("value" => [5, 7], "origin" => "test")
        rows["epsilon"] = Dict("value" => 0.1, "origin" => "test")
        open(path, "w") do io
            TOML.print(io, rows)
        end
        s = study(path)
        @test s.config.harmonics == (5, 7)
        @test s.bound == GaussianBound(0.1)
        @test Set(keys(s.angles.support)) == Set([5, 7])

        for population in ("diode", "thyristor", "mix")
            for extra in (Dict("recombination" => false),
                Dict("harmonics" => Dict("value" => [3, 5])))
                rows = merge(
                    Dict("base" => "ieee30-tom",
                        "population" => Dict("value" => population, "origin" => "test")),
                    extra)
                open(path, "w") do io
                    TOML.print(io, rows)
                end
                @test_throws ArgumentError study(path)
            end
        end
        open(path, "w") do io
            TOML.print(io, Dict("base" => "ieee30-tom-mix"))
        end
        @test same_angles(study(path).angles, study("cases/ieee30-tom-mix.toml").angles)
        @test_throws ArgumentError case_rows(path, (path,))
        for population in ("unknown", "")
            open(path, "w") do io
                TOML.print(io, Dict("base" => "ieee30-tom", "population" =>
                    Dict("value" => population)))
            end
            @test_throws ArgumentError study(path)
        end
    end
    for value in ("thyristor", "unknown", "")
        withenv("SHHC_UNIT" => value) do
            @test_throws ArgumentError study("cases/ieee30-tom.toml")
        end
    end
    withenv("SHHC_UNIT" => "diode") do
        @test same_angles(study("cases/ieee30-tom.toml").angles, angles)
    end
end

@testset "Population variants preserve the network" begin
    files = sort(filter(endswith(".toml"), readdir(joinpath(STUDIES, "cases"))))
    bases = filter(file -> !haskey(TOML.parsefile(joinpath(STUDIES, "cases", file)), "base"), files)
    variants = filter(file -> haskey(TOML.parsefile(joinpath(STUDIES, "cases", file)), "population"), files)
    expected = [replace(file, ".toml" => "-mix.toml")
                for file in bases
                if get(readrecord(joinpath(STUDIES, "cases", file)), :recombination, true)]
    @test variants == sort(expected)
    for file in variants
        @testset "$file" begin
            rows = TOML.parsefile(joinpath(STUDIES, "cases", file))
            @test Set(keys(rows)) == Set(["base", "population"])
            @test rows["population"] ==
                  Dict("value" => "mix", "origin" => "examples/shhc/paper_mix_ab.jl")
            base = study("cases/" * rows["base"] * ".toml")
            variant = study("cases/" * file)
            for field in (:names, :nominal, :lower, :upper, :scale)
                @test getproperty(variant.box, field) == getproperty(base.box, field)
            end
            @test variant.case == base.case
            @test variant.details == base.details
            @test variant.fp.v == base.fp.v
            @test typeof(variant.lines) == typeof(base.lines)
            p = nominal_point(base.box)
            for b in uncertain_branches(base), h in (1, 5, 7, 11, 13),
                sequence in (ZeroSequence(), PositiveSequence(), NegativeSequence())
                @test outcome(() -> pi_section(variant, b, p, h, sequence)) ===
                      outcome(() -> pi_section(base, b, p, h, sequence))
            end
        end
    end
end

@testset "Exact variants in a process with the h25 tables" begin
    script = joinpath(@__DIR__, "exact_moments.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$STUDIES $script`
    @test success(pipeline(addenv(command, "SHHC_HMAX" => "25"); stdout, stderr))
end
