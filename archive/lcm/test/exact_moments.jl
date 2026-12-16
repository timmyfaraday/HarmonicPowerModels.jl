using Test
include(joinpath(@__DIR__, "..", "builders.jl"))
include("helpers.jl")

@testset "Exact variants preserve the network" begin
    files = sort(filter(endswith("-exact.toml"), readdir(joinpath(STUDIES, "cases"))))
    @test length(files) == 5
    mktempdir() do directory
        for file in files
            @testset "$file" begin
                rows = TOML.parsefile(joinpath(STUDIES, "cases", file))
                # The base uses the same loaded tables for this network comparison.
                base_rows = TOML.parsefile(joinpath(STUDIES, "cases", rows["base"] *
                                                                      ".toml"))
                base_rows["angle_tables"] = rows["angle_tables"]
                path = joinpath(directory, "base.toml")
                open(path, "w") do io
                    TOML.print(io, base_rows)
                end
                base = study(path)
                variant = study("cases/" * file)
                for field in (:names, :nominal, :lower, :upper, :scale)
                    @test getproperty(variant.box, field) == getproperty(base.box, field)
                end
                @test variant.fp.v == base.fp.v
                @test variant.details == base.details
                @test typeof(variant.lines) == typeof(base.lines)
                @test Set(uncertain_branches(variant)) == Set(uncertain_branches(base))
                p = nominal_point(base.box)
                for b in uncertain_branches(base), h in (1, 5, 25),
                    sequence in (ZeroSequence(), PositiveSequence(), NegativeSequence())
                    @test outcome(() -> pi_section(variant, b, p, h, sequence)) ===
                          outcome(() -> pi_section(base, b, p, h, sequence))
                end
                harmonics = [5, 7, 11, 13, 17, 19, 23, 25]
                @test variant.config.harmonics == Tuple(harmonics)
                @test sort(collect(keys(variant.angles.support))) == harmonics
                @test sort([harmonic_order(variant.data, n) for n in nw_ids(variant.data)]) ==
                      [1; harmonics]
                @test variant.moments == ExactMoments()
            end
        end
    end
end

@testset "Exact uncertainty levels" begin
    source = study("cases/ieee30-full-exact.toml")
    for level in ("equivalent", "factor", "scaled")
        s = study("cases/ieee30-full-exact-$level.toml")
        @test s.config.base == "ieee30-full-exact"
        @test s.config.harmonics == source.config.harmonics
        @test s.config.angle_tables == source.config.angle_tables
        @test s.config.branches == source.config.branches
        @test same_angles(s.angles, source.angles)
        @test s.moments == ExactMoments()
        @test s.bound == source.bound
        # a factor level keeps its source's network: the source is rebuilt per
        # study, so the network is equal to, not the same object as, `source.data`
        if level != "equivalent"
            @test s.case == source.case
            @test all(s.fp.v[n] ≈ source.fp.v[n] for n in keys(source.fp.v))
            values_of(v) = v isa HarmonicPowerModels.NetworkVector ? v.data : v
            for b in uncertain_branches(source), field in (:r, :x, :g_shnt, :b_shnt)
                @test values_of(getfield(network(s.data).edge[b], field)) ==
                      values_of(getfield(network(source.data).edge[b], field))
            end
        end
        @test [harmonic_order(s.data, n) for n in nw_ids(s.data)] ==
              [harmonic_order(source.data, n) for n in nw_ids(source.data)]
        @test Set(uncertain_branches(s)) == Set(uncertain_branches(source))
        @test length(s.box) == (level == "equivalent" ? 35 : 6)
        @test all(s.details[b].len == source.details[b].len for b in keys(source.details))
        mktempdir() do directory
            file = joinpath(directory, "mix.toml")
            open(file, "w") do io
                TOML.print(io, Dict("base" => "ieee30-full-exact-$level", "population" => "mix"))
            end
            mixed = study(file)
            @test mixed.moments == ExactMoments()
            @test mixed.bound == source.bound
            @test length(mixed.angles.unit_shape) == length(source.units)
            @test mixed.box.names == s.box.names
            @test mixed.case == s.case
            for b in uncertain_branches(s), h in (1, 5, 25)

                sequence = harmonic_sequence(h)
                @test pi_section(mixed, b, nominal_point(mixed.box), h, sequence) ===
                      pi_section(s, b, nominal_point(s.box), h, sequence)
            end
        end
        if level == "equivalent"
            Ext = Base.get_extension(HPM, :HarmonicPowerModelsLineCableModelsExt)
            points = (
                nominal_point(s.box),
                NamedTuple{Tuple(s.box.names)}(Tuple(s.box.upper))
            )
            for b in circuits(s), p in points

                c = s.branches[b].zy
                full = Ext.Circuit(c.problem, c.formulation, s.box)
                @test c(p, 1250.0) === compute(full, p, 1250.0)
                for name in s.box.names
                    name in s.details[b].coordinates && continue
                    value = getproperty(p, name) == 1.0 ? -1.0 : 1.0
                    point = merge(p, NamedTuple{(name,)}((value,)))
                    @test compute(full, point, 1250.0) === c(p, 1250.0)
                    @test c(point, 1250.0) === c(p, 1250.0)
                end
            end
        end
    end
end

include("equivalent.jl")
include("surrogates.jl")
