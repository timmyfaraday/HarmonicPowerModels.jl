################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the robust hosting capacity                                         #
################################################################################

"the responses of `resp` as one vector, to compare two systems"
flat_responses(resp) = reduce(vcat, [vcat((r.response[c] for c in sort!(collect(keys(r.response))))...) for r in resp])

"whether the limit evaluator of `rs` gives `resp`, the responses of every limit at its last point `ξ`"
function same_responses(rs, resp, ξ)
    every = limit_responses(rs.evaluator, ξ)
    return all(eachindex(resp)) do j
        r = _HPM.limit_response(rs.evaluator, ξ, j)
        all(c -> isapprox(every[j].response[c], resp[j].response[c]; rtol = 1e-10, atol = 1e-12), keys(resp[j].response)) &&
            (r.name, r.key, r.rhs) == (resp[j].name, resp[j].key, resp[j].rhs) && keys(r.response) == keys(resp[j].response) &&
            all(c -> isapprox(r.response[c], resp[j].response[c]; rtol = 1e-10, atol = 1e-12), keys(r.response))
    end
end

@testset "robust hosting capacity" begin
    H    = [1, 5, 7]
    data = quiet(() -> harmonic_data(zero_sequence_standins!(read_case(hpm_case("industrial_network_hhc")));
                                     harmonics = H))
    fp   = fundamental_point(data, OPTIMIZER)
    hd   = harmonics_only(data)

    spread = AngleUncertainty(; support = Dict(5 => (-0.4, 0.4), 7 => (-0.6, 0.6)),
                                shape = (2.0, 2.0), centre = ReferenceCentre())
    bound  = CantelliBound(0.05)
    cables = [2, 3]
    box    = ParameterBox(:kR => (1.0, 0.9, 1.2), :kC => (1.0, 0.7, 1.3))
    lines  = UncertainLines(box, p -> Dict(e => ScaledLine(LumpedLine(); r = p.kR, b = p.kC) for e in cables))

    @testset "the box" begin
        @test_throws DomainError ParameterBox(:a => (2.0, 0.0, 1.0))
        @test_throws ArgumentError ParameterBox(:a => (1.0, 0.0, 2.0, :cubic))
        @test_throws DomainError ParameterBox(:a => (1.0, 0.0, 2.0, :log))
        @test latent(box, [-1.0, 1.0]) == (kR = 0.9, kC = 1.3)
        @test collect(latent(box, nominal_latent(box))) ≈ box.nominal
        logbox = ParameterBox(:ρ => (100.0, 10.0, 1000.0, :log))
        @test latent(logbox, nominal_latent(logbox)).ρ ≈ 100.0
        pts = background_points(box, 64)
        @test length(pts) == 64 && all(ξ -> all(x -> -1 <= x <= 1, ξ), pts)
        @test background_points(box, 8; seed = 1) != background_points(box, 8; seed = 2)
    end

    @testset "the data at a point" begin
        row = hd.ext[:case]["branch"][2]
        @test line_parameters(ScaledLine(LumpedLine()), row, 5, PositiveSequence()) ==
              line_parameters(LumpedLine(), row, 5, PositiveSequence())
        at = data_at(hd, lines, [1.0, -1.0])
        br, br0 = edges(network(at))[2], edges(network(hd))[2]
        for n in nw_ids(hd)
            @test nw_value(dimension(hd), br.r, n) ≈ 1.2 .* nw_value(dimension(hd), br0.r, n)
            @test nw_value(dimension(hd), br.b_shnt, n) ≈ 0.7 .* nw_value(dimension(hd), br0.b_shnt, n)
            @test nw_value(dimension(hd), br.x, n) == nw_value(dimension(hd), br0.x, n)
        end
        @test edges(network(at))[1] === edges(network(hd))[1]
        @test_throws ArgumentError data_at(hd, UncertainLines(box, p -> Dict(99 => LumpedLine())), [0.0, 0.0])
    end

    @testset "the response system is the network equations, updated in place" begin
        sys = ResponseSystem(hd, fp)
        @test size(sys.A, 1) == size(sys.A, 2)
        for ξ in ([1.0, -1.0], [-0.3, 0.8], [0.0, 0.0])
            at = data_at(hd, lines, ξ)
            update_system!(sys, at)
            @test flat_responses(limit_responses(sys)) ≈ flat_responses(limit_responses(at, fp)) rtol = 1e-10
        end
        @test length(limit_responses(sys; only = 2)) == 1
    end

    @testset "one limit alone is that limit of the response system" begin
        for moments in (ExpansionMoments(), ExactMoments())
            rs = RobustSetup(data, fp, spread, lines; bound, moments)
            g  = fill(1e-6, length(rs.coords))
            @test :cstr_node_ihd in first.(rs.keys)
            for ξ in ([1.0, -1.0], [-0.3, 0.8], [0.0, 0.0])
                ms = [only(point_moments(rs, ξ; only = j)) for j in eachindex(rs.keys)]
                @test same_responses(rs, limit_responses(rs.system), ξ)
                @test all(j -> isapprox(_HPM.limit_violation(rs, ξ, j, g), _HPM._violation(ms[j], rs, j, g);
                                        rtol = 1e-10, atol = 1e-10), eachindex(ms))
            end
        end
    end

    @testset "the cutting set" begin
        # a box of one point is the reduced stochastic hosting capacity
        fixed = UncertainLines(ParameterBox(:kR => (1.0, 1.0, 1.0)),
                               p -> Dict(e => ScaledLine(LumpedLine(); r = p.kR) for e in cables))
        red = solve_shhc_reduced(data, CONIC, fp, spread; bound)
        one = solve_rhhc(data, CONIC, fp, spread, fixed; bound, nbackground = 4)
        @test one["signed_off"]
        @test one["iterations"] == 1
        @test one["lower_bound"] ≈ red["objective"] rtol = 1e-6

        rob = solve_rhhc(data, CONIC, fp, spread, lines; bound, nbackground = 32, posterior = 64)
        @test rob["termination_status"] in (JuMP.OPTIMAL, JuMP.ALMOST_OPTIMAL)
        @test rob["signed_off"]
        @test rob["lower_bound"] <= rob["upper_bound"] * (1 + 1e-9)
        @test rob["upper_bound"] <= red["objective"] * (1 + 1e-6)
        @test rob["gap"] <= 1e-3
        @test rob["posterior"].max_violation <= 1e-3
        @test Set(keys(rob["solution"]["i_unit_magn"])) == Set([5, 7])

        # every vertex holds the robust solution
        rs = rob["setup"]
        g  = hosting_decision(rs, rob["solution"]["i_unit_magn"])
        @test g == [rob["solution"]["i_unit_magn"][rs.order[c]]^2 for c in rs.coords]
        for ξ in ([-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0])
            ms = point_moments(rs, ξ)
            @test all(j -> rs.rhs[j] <= 0 || _HPM._violation(ms[j], rs, j, g) <= 1e-3, eachindex(ms))
            @test point_violations(rs, ξ, g) ≈ [_HPM._violation(ms[j], rs, j, g) for j in eachindex(ms)]
        end

        # the sample mean of every limit is its mean at the point
        X  = sample_limits(rs, [1.0, 1.0], g; samples = 20_000, rng = _HPM.Random.MersenneTwister(1))
        ms = point_moments(rs, [1.0, 1.0])
        gc = Dict(zip(rs.coords, g))
        for (x, m) in zip(X, ms)
            E = sum(get(gc, c, 0.0) * μ for (c, μ) in m.mean; init = 0.0)
            E > 0 && @test sum(x) / length(x) ≈ E rtol = 0.05
        end
    end
end

@testset "a bus behind a delta winding is out of reach of the zero sequence" begin
    # the condensers at buses 11 and 13 of the IEEE 30-bus system behind their delta
    # windings, branches 9-11 and 12-13: neither earths, so at h = 3 both buses are
    # out of reach, their balance without terms and their voltage zero
    case = zero_sequence_standins!(read_case(hpm_case("30bus_network_hhc")))
    case["gen_sc"] = [Dict{String,Any}("rsc" => 0.0025, "xsc" => 0.05, "rsc0" => 0.0025, "xsc0" => 0.05)
                      for _ in case["gen"]]
    for g in (5, 6)
        case["gen_sc"][g]["rsc0"], case["gen_sc"][g]["xsc0"] = 0.0, Inf
    end
    for b in (13, 16)
        case["branch"][b]["vg"], case["branch"][b]["gnd1"], case["branch"][b]["gnd2"] = "Yd11", 1, 0
    end
    data = quiet(() -> harmonic_data(case; harmonics = [1, 3, 5]))
    hd   = harmonics_only(data)
    at3  = only(n for n in nw_ids(hd) if harmonic_order(hd, n) == 3)
    subtransient(g) = only(u for u in values(units(network(hd))) if u isa Shunt && get(u.ext, :subtransient_of, 0) == g)
    for g in (5, 6)
        u = subtransient(only(k for (k, x) in units(network(data)) if x isa Generator && x.ext[:source_id] == g))
        @test !nw_value(dimension(hd), u.status, at3)
    end

    sys = ResponseSystem(hd, fundamental_point(data, OPTIMIZER))
    @test size(sys.A, 1) == size(sys.A, 2)
    tz = transfer_impedances(sys)
    @test all(iszero, tz.Z[3][findfirst(==(11), tz.nodes), :])
    @test any(!iszero, tz.Z[5][findfirst(==(11), tz.nodes), :])

    # one limit alone, the zero sequence included, on lines of every bus and the
    # terminal currents of these lines
    cables = [e for (e, x) in edges(network(hd)) if x isa Branch && x.ext[:source_id][3] <= 10]
    lines  = UncertainLines(ParameterBox(:kR => (1.0, 0.8, 1.3), :kC => (1.0, 0.5, 2.0)),
                            p -> Dict(e => ScaledLine(LumpedLine(); r = p.kR, x = p.kR, b = p.kC) for e in cables))
    rs = RobustSetup(data, fundamental_point(data, OPTIMIZER),
                     AngleUncertainty(; support = Dict(h => (-0.4, 0.4) for h in (3, 5)), shape = (2.0, 2.0)), lines;
                     moments = WorstCaseMoments())
    @test any(l -> any(t -> !isempty(t.own), l[4]), rs.evaluator.limits)
    for ξ in ([1.0, -1.0], [-0.6, 0.4])
        point_moments(rs, ξ)
        @test same_responses(rs, limit_responses(rs.system), ξ)
    end
end
