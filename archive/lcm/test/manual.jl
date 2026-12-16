@testset "Manual case records" begin
    page = joinpath(STUDIES, "MANUAL.md")
    blocks = collect(eachmatch(r"(?ms)^```toml\n(.*?)^```", read(page, String)))
    @test !isempty(blocks)
    for block in blocks
        code = block.captures[1]
        parsed = TOML.parse(code)
        @test !isempty(parsed)
        if haskey(parsed, "base") ||
           all(haskey(parsed, key) for key in ("model", "network", "box", "box_names"))
            mktempdir() do directory
                file = joinpath(directory, "manual.toml")
                write(file, code)
                s = study(file)
                @test s.config.model == "exact"
                @test Set(uncertain_branches(s)) == Set(keys(s.details))
                @test all(isfinite(pi_section(s, b, nominal_point(s.box), 5,
                              NegativeSequence()).r) for b in uncertain_branches(s))
            end
        end
    end
end
