using Test
include(joinpath(@__DIR__, "..", "compare.jl"))
include("helpers.jl")

include("populations.jl")
include("coordinates.jl")

@testset "Corner adversary" begin
    s = study("cases/ieee30-tom.toml")
    rs = robust_setup(s)
    nominal = nominal_capacity(s)
    solution = nominal["solution"]["i_unit_magn"]
    g = hosting_decision(rs, solution)
    positive = rs.rhs .> 0
    result = corner_adversary(rs, solution)
    independently_checked = [maximum(point_violations(rs, ξ, g)[positive])
                             for ξ in result.corners]
    @test result.max_violation ≈ maximum(independently_checked) rtol = 1e-12
    @test result.count > 1
    @test any(!iszero, result.sensitivities.signs)
    fixed = robust_setup(s; lines = nominal_lines(s))
    stationary = corner_adversary(fixed, solution)
    direct = posterior_check(fixed, solution; n = 1)
    @test stationary.count == 1
    @test all(isapprox.(values(stationary.point), values(nominal_point(s.box)); rtol = 1e-14))
    # the nominal solution sits on its limit, so the violation is zero to roundoff
    @test stationary.max_violation ≈ direct.max_violation rtol = 1e-12 atol = 1e-12
    @test stationary.limit == direct.limit
    doubled = corner_adversary(fixed, Dict(h => 2current for (h, current) in solution))
    @test doubled.max_violation ≈ 4(stationary.max_violation + 1) - 1 rtol = 1e-12 atol = 1e-12
end

include("stars.jl")

include("transmission.jl")

include("distribution.jl")

include("infeasible.jl")

include("sequences.jl")

include("data_at.jl")

include("manual.jl")
