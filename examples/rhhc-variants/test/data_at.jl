@testset "Other solvers on the physical IEEE30 network" begin
    s = study("cases/ieee30-physical.toml")
    # the network at the nominal point is the study's own data
    at = data_at(s.data, s.lines, nominal_latent(s.box))
    values_of(v) = v isa HarmonicPowerModels.NetworkVector ? v.data : v
    for b in uncertain_branches(s), field in (:r, :x, :g_shnt, :b_shnt)
        @test values_of(getfield(network(at).edge[b], field)) ≈
              values_of(getfield(network(s.data).edge[b], field)) rtol = 1e-12 atol = 1e-15
    end
    stochastic = solve_shhc_reduced(s.data, s.conic, s.fp, s.angles;
        moments = s.moments, bound = s.bound)
    nominal = nominal_capacity(s)
    @test string(stochastic["termination_status"]) == "OPTIMAL"
    @test nominal["signed_off"]
    # the robust method on a box of zero width is the stochastic hosting capacity
    @test stochastic["objective"] ≈ nominal["upper_bound"] rtol = 1e-6
    hhc = solve_hhc(s.data, s.conic, s.fp)
    @test string(hhc["termination_status"]) == "OPTIMAL"
end
