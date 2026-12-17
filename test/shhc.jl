################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the stochastic hosting capacity                                     #
# v0.4.0 - its reduction on the responses of the limits                        #
################################################################################

"the coefficients of the voltage of node `i` at order `h` of a stochastic result, scattered onto the basis"
function shhc_voltage(res, setup::PCESetup, h, i)
    v = zeros(ComplexF64, setup.basis.dim)
    for sol in values(res["solution"]["nw"])
        sol["h"] == h || continue
        nd = sol["node"]["$i"]
        v[sol["k"]] = complex(nd["v_real"], nd["v_imag"])
    end

    return v
end

"the magnitudes a stochastic result decided, at the mean, keyed by order and source"
shhc_magnitudes(res) = Dict((sol["h"], parse(Int, u)) => s["i_unit_magn"]
                            for sol in values(res["solution"]["nw"]) if sol["k"] == 1
                            for (u, s) in sol["unit"] if s["type"] == "HarmonicSource")

"the coefficients of `|v|²` from those of `v`"
shhc_square(setup::PCESetup, v) = galerkin_product(setup.basis, real(v), real(v)) .+
                                  galerkin_product(setup.basis, imag(v), imag(v))

@testset "stochastic hosting capacity" begin
    H    = [1, 5, 7]
    data = quiet(() -> harmonic_data(zero_sequence_standins!(read_case(hpm_case("industrial_network_hhc")));
                                     harmonics = H))
    fp   = fundamental_point(data, OPTIMIZER)
    hd   = harmonics_only(data)

    point  = AngleUncertainty(; support = Dict(5 => (0.0, 0.0), 7 => (0.0, 0.0)),
                                shape = (2.0, 2.0), centre = ReferenceCentre())
    spread = AngleUncertainty(; support = Dict(5 => (-0.4, 0.4), 7 => (-0.6, 0.6)),
                                shape = (2.0, 2.0), centre = ReferenceCentre())
    bound  = CantelliBound(0.05)

    @testset "the angles are data" begin
        @test_throws ArgumentError AngleUncertainty(; support = point.support, shape = (2.0, 2.0), degree = 0)
        @test_throws ArgumentError AngleUncertainty(; support = point.support, shape = (0.0, 2.0))
        @test_throws ArgumentError AngleUncertainty(; support = point.support, shape = (2.0, 2.0),
                                                      types = [TypeGerm("a", [1], Dict{Int,Tuple{Float64,Float64}}()),
                                                               TypeGerm("b", [1], Dict{Int,Tuple{Float64,Float64}}())])
        @test_throws ArgumentError pce_setup(hd, AngleUncertainty(; support = Dict(5 => (0.0, 0.0)), shape = (2.0, 2.0)),
                                             fp, LocalAngle(), bound)
    end

    setup = pce_setup(hd, spread, fp, LocalAngle(), bound)
    sd    = add_pce_dimension(hd, setup)

    @testset "the expansion is a dimension" begin
        N = length(setup.germ)
        @test setup.rows[1] == 1
        @test length(setup.rows) == 1 + N * spread.degree
        @test dim_length(sd) == dim_length(hd) * length(setup.rows)
        @test all(n -> is_mean(sd, mean_id(sd, n)), nw_ids(sd))
        @test count(n -> is_mean(sd, n), nw_ids(sd)) == dim_length(hd)

        # every component is at a coefficient what it is at its order
        for n in nw_ids(sd)
            m = only(nw_ids(dimension(hd); harmonic = coordinates(dimension(sd), n).harmonic))
            @test harmonic_order(sd, n) == harmonic_order(hd, m)
            for (u, c) in units(network(sd))
                @test is_active(dimension(sd), c, n) == is_active(dimension(hd), units(network(hd))[u], m)
            end
        end

        # the mean of e^{jφ} shrinks with the spread, a point mass keeps its modulus at the mean only
        ps = pce_setup(hd, point, fp, LocalAngle(), bound)
        for (key, a) in setup.coef
            @test abs(a[1]) < 1
            @test abs(ps.coef[key][1]) ≈ 1 atol = 1e-12
            @test all(iszero, ps.coef[key][2:end])
            @test angle(ps.coef[key][1]) ≈ angle(a[1]) atol = 1e-9          # a symmetric support keeps the mean angle
        end
    end

    @testset "a point mass is the deterministic capacity" begin
        for p in (MaximumEfficiency(), AbsoluteEquality(), Maximin())
            det = solve_hhc(data, OPTIMIZER, fp; principle = p)
            sto = solve_shhc(data, OPTIMIZER, fp, point; principle = p, bound)
            @test sto["termination_status"] in (JuMP.LOCALLY_SOLVED, JuMP.ALMOST_LOCALLY_SOLVED)
            @test sto["objective"] ≈ det["objective"] rtol = 1e-5
        end
    end

    @testset "a spread angle holds its chance constraints" begin
        det = solve_hhc(data, OPTIMIZER, fp; principle = AbsoluteEquality())
        res = solve_shhc(data, OPTIMIZER, fp, spread; principle = AbsoluteEquality(), bound)
        @test res["termination_status"] in (JuMP.LOCALLY_SOLVED, JuMP.ALMOST_LOCALLY_SOLVED)
        @test 0 < res["objective"]

        # the magnitudes live at the mean only
        @test all(values(res["solution"]["nw"])) do sol
            all(haskey(s, "i_unit_magn") == (sol["k"] == 1)
                for s in values(sol["unit"]) if s["type"] == "HarmonicSource")
        end

        # every distortion limit, recomputed from the coefficients of the result
        λ = risk_factor(bound)
        for lim in limits(data)
            lim isa VoltageIHDLimit || continue
            v1 = abs2(fp.v[lim.node])
            for h in H[2:end]
                haskey(lim.ihd_max, h) || continue
                w = shhc_square(setup, shhc_voltage(res, setup, h, lim.node))
                @test w[1] + λ * sqrt(pce_variance(w, setup.basis)) <= lim.ihd_max[h]^2 * v1 * (1 + 1e-6)
            end
        end
    end

    @testset "the reduction on the responses of the limits" begin
        responses = limit_responses(hd, fp)
        @test !isempty(responses)
        @test all(r -> all(R -> length(R) == length(harmonic_sources(hd)), values(r.response)), responses)

        det = solve_hhc(data, OPTIMIZER, fp; principle = AbsoluteEquality())

        # a point mass is the deterministic capacity, whatever the moments
        for moments in (ExpansionMoments(), ExactMoments())
            red = solve_shhc_reduced(data, CONIC, fp, point; moments, bound)
            @test red["termination_status"] == JuMP.OPTIMAL
            @test red["objective"] ≈ det["objective"] rtol = 1e-4
        end

        # without recombination the contributions align, which hosts no more than any angles do
        worst = solve_shhc_reduced(data, CONIC, fp, point; moments = WorstCaseMoments())
        @test worst["termination_status"] == JuMP.OPTIMAL
        @test worst["objective"] <= det["objective"] * (1 + 1e-4)

        # with a spread angle the reduction is the full model under absolute equality, convex
        full = solve_shhc(data, OPTIMIZER, fp, spread; principle = AbsoluteEquality(), bound)
        red  = solve_shhc_reduced(data, CONIC, fp, spread; bound)
        @test red["objective"] ≈ full["objective"] rtol = 1e-4
        for (h, m) in red["solution"]["i_unit_magn"]
            @test m ≈ shhc_magnitudes(full)[(h, first(harmonic_sources(hd)))] rtol = 1e-3 atol = 1e-8
        end
        exact = solve_shhc_reduced(data, CONIC, fp, spread; moments = ExactMoments(), bound)
        @test exact["objective"] ≈ red["objective"] rtol = 0.05

        # the empirical factors are no larger than the distribution-free one
        cal = solve_shhc_calibrated(data, CONIC, fp, spread; samples = 5_000, rng = _HPM.Random.MersenneTwister(1))
        @test cal["termination_status"] == JuMP.OPTIMAL
        @test cal["iterations"] >= 1
        @test all(λ -> 0 <= λ <= risk_factor(bound) + 1e-6, values(cal["factors"]))
        @test cal["objective"] >= red["objective"] * (1 - 1e-6)

        # by the factors of the calibration, the two models are one again
        own      = LimitFactors(cal["factors"])
        full_own = solve_shhc(data, OPTIMIZER, fp, spread; principle = AbsoluteEquality(), bound = own)
        red_own  = solve_shhc_reduced(data, CONIC, fp, spread; bound = own)
        @test full_own["objective"] ≈ cal["objective"] rtol = 1e-4
        @test red_own["objective"] ≈ cal["objective"] rtol = 1e-6
    end
end
