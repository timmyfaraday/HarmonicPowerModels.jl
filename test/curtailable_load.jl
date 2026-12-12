################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/curtailable_load.jl                                                   #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
################################################################################

# A fixed load is demand that is given, and, once it is given prices, demand that
# may be given up at a price per level. Every number below is worked out by hand
# on a one node system, so nothing a component does can hide behind the network:
# a generator that can deliver at most `pmax` at 10 per per unit and a load of
# 1.0 that can only be served or curtailed.

"""
A one node system with a generator of capability `[0, pmax]` at a linear `price`
and the load `load`, which takes the id 2.
"""
function cl_node(load::FixedLoad; dim::Dimension = Dimension(), pmax = 0.4, price = 10.0)
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0))
    E = Dict{Int,AbstractEdge}()
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = pmax, q_min = -5.0, q_max = 5.0,
                       c = [0.0, price]),
        2 => load)

    return NetworkData(Network(I, E, U; dim); name = "curtailable load", s_base_mva = 100.0)
end

"""
Two nodes and a branch that carries 0.5, with the generator in front of it and the
load behind it. The market serves the whole of the load, which the branch cannot
carry, and relieving that costs the load what it gives up and the generator what it
no longer delivers. With `parallel` there is a second branch, taken out of service
by the second contingency.
"""
function cl_line(load::FixedLoad; dim::Dimension = Dimension(), parallel::Bool = false,
                 market = 1.0, extra::Dict{Int,AbstractUnit} = Dict{Int,AbstractUnit}())
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5))
    parallel && (E[2] = Branch(; id = 2, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5,
                               status = nw_vector(dim, (n, c) -> n == 1)))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = market, c = [0.0, 10.0]),
        2 => load)
    merge!(U, extra)

    return NetworkData(Network(I, E, U; dim); name = "curtailable load line", s_base_mva = 100.0)
end

const CL_HIGHS = JuMP.optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)

@testset "curtailable load" begin

    @testset "it has no action until a price is given" begin
        ld = FixedLoad(; id = 2, node = 1, p_set = 1.0, q_set = 0.3)

        @test isempty(ld.c_curt)
        @test isempty(ld.p_curt_max)

        # a level without a limit of its own is limited by the demand itself
        @test FixedLoad(; id = 2, node = 1, p_set = 1.0, c_curt = [1000.0, 5000.0]).p_curt_max ==
              [Inf, Inf]

        # a demand that is negative is an injection, which is a net position and not a load
        @test FixedLoad(; id = 2, node = 1, p_set = -0.2) isa FixedLoad
    end

    @testset "what no model can use is refused" begin
        make(; kwargs...) = FixedLoad(; id = 2, node = 1, p_set = 1.0, kwargs...)

        @test_throws ArgumentError make(c_curt = [-1.0])
        @test_throws ArgumentError make(c_curt = [5000.0, 1000.0])
        @test_throws ArgumentError make(c_curt = [1000.0, 5000.0], p_curt_max = [0.5])
        @test_throws ArgumentError make(c_curt = [1000.0], p_curt_max = [1.2])
        @test_throws ArgumentError make(p_curt_max = [0.5])

        # an injection cannot be shed: it would be a spill, with a price of its own
        @test_throws ArgumentError make(p_set = -0.2, c_curt = [1000.0])

        # at any network index, not only the first
        dim = Dimension(:time => 3)
        @test_throws ArgumentError make(p_set = nw_vector(dim, :time, [1.0, -0.1, 1.0]),
                                        c_curt = [1000.0])
        @test make(p_set = nw_vector(dim, :time, [1.0, 0.0, 1.0]), c_curt = [1000.0]) isa FixedLoad
    end

    @testset "without levels it is the load it was" begin
        ld = FixedLoad(; id = 2, node = 1, p_set = 0.4, q_set = 0.1)
        nm = instantiate_model(cl_node(ld), OptimalPowerFlowProblem, LPFFormulation)

        @test !haskey(_HPM.var(nm), :p_curt)
        @test dispatch_cost(nm, FixedLoad, 2; nw = 1) == 0.0

        result = solve_opf(cl_node(ld), LPFFormulation, OPTIMIZER)
        sol    = nw_solution(result, 1)["unit"]["2"]
        @test sol["p_set"] ≈ 0.4 atol = 1e-6
        @test !haskey(sol, "p_curt")
    end

    @testset "a power flow curtails nothing" begin
        for F in (IVRFormulation, LPFFormulation)
            ld = FixedLoad(; id = 2, node = 1, p_set = 0.3, c_curt = [5000.0])
            nm = instantiate_model(cl_node(ld), LoadFlowProblem, F)

            @test !haskey(_HPM.var(nm), :p_curt)

            # the generator at the reference node closes the balance, with all of the load
            result = quiet(() -> solve_lf(cl_node(ld), F, OPTIMIZER))
            sol    = nw_solution(result, 1)["unit"]
            @test sol["1"]["p_gen"]  ≈ 0.3 atol = 1e-6
            @test sol["2"]["p_set"]  ≈ 0.3 atol = 1e-6
            @test sol["2"]["p_unit"] ≈ -0.3 atol = 1e-6
            @test !haskey(sol["2"], "p_curt")
        end
    end

    @testset "what the generation cannot cover is curtailed at the price" begin
        ld     = FixedLoad(; id = 2, node = 1, p_set = 1.0, c_curt = [5000.0])
        result = solve_opf(cl_node(ld), LPFFormulation, OPTIMIZER)

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED ||
              result["termination_status"] == JuMP.OPTIMAL

        sol = nw_solution(result, 1)["unit"]
        @test sol["1"]["p_gen"]    ≈ 0.4 atol = 1e-6            # the generator runs flat out
        @test sol["2"]["p_curt"]   ≈ 0.6 atol = 1e-6            # and 0.6 pu is not served
        @test sol["2"]["p_curt_1"] ≈ 0.6 atol = 1e-6
        @test sol["2"]["p_set"]    ≈ 0.4 atol = 1e-6            # what the load takes is what is served
        @test sol["2"]["p_unit"]   ≈ -0.4 atol = 1e-6

        # 10 · 0.4 of generation plus 5000 · 0.6 of lost load
        @test result["objective"] ≈ 3004.0 atol = 1e-4
    end

    @testset "it is served in full where there is room for it" begin
        ld     = FixedLoad(; id = 2, node = 1, p_set = 0.3, c_curt = [5000.0])
        result = solve_opf(cl_node(ld), LPFFormulation, OPTIMIZER)

        sol = nw_solution(result, 1)["unit"]
        @test sol["2"]["p_curt"] ≈ 0.0 atol = 1e-6
        @test sol["1"]["p_gen"]   ≈ 0.3 atol = 1e-6
        @test result["objective"] ≈ 3.0 atol = 1e-4
    end

    @testset "curtailment goes through the levels cheap to dear" begin
        ld     = FixedLoad(; id = 2, node = 1, p_set = 1.0, c_curt = [1000.0, 5000.0],
                             p_curt_max = [0.5, Inf])
        result = solve_opf(cl_node(ld), LPFFormulation, OPTIMIZER)

        sol = nw_solution(result, 1)["unit"]["2"]
        @test sol["p_curt_1"] ≈ 0.5 atol = 1e-6                 # the cheap level to its limit
        @test sol["p_curt_2"] ≈ 0.1 atol = 1e-6                 # then the dear one for the rest
        @test sol["p_curt"]   ≈ 0.6 atol = 1e-6

        # 10 · 0.4 plus 1000 · 0.5 plus 5000 · 0.1
        @test result["objective"] ≈ 1004.0 atol = 1e-4

        # as a share of the demand the limits are the same ones
        ratio = parse_tables(
            node = (id = [1], type = ["REF"], v_magn_set = [1.0]),
            edge = (id = Int[], component = String[], terminals = Vector{Int}[]),
            unit = (id        = [1, 2],
                    component = ["Generator", "FixedLoad"],
                    node      = [1, 1],
                    p_max     = [0.4, missing],
                    q_min     = [-5.0, missing],
                    q_max     = [5.0, missing],
                    p_set     = [missing, 1.0],
                    c         = [[0.0, 10.0], missing],
                    c_curt    = [missing, [1000.0, 5000.0]],
                    f_curt    = [missing, [0.5, 1.0]]))
        @test units(network(ratio))[2].p_curt_max ≈ [0.5, 1.0]
        @test solve_opf(ratio, LPFFormulation, OPTIMIZER)["objective"] ≈ 1004.0 atol = 1e-4
    end

    @testset "the levels are bounded variables, and a row where one can overshoot" begin
        ld = FixedLoad(; id = 2, node = 1, p_set = 1.0, c_curt = [1000.0, 5000.0],
                         p_curt_max = [0.5, Inf])
        nm = instantiate_model(cl_node(ld), OptimalPowerFlowProblem, LPFFormulation)

        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (2, 1))) == 0.5
        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (2, 2))) == 1.0
        @test (1, :cstr_unit_limit, 2) in keys(_HPM.registered_constraints(nm))
        @test JuMP.objective_function_type(nm.model) == JuMP.AffExpr
    end

    @testset "the reactive demand follows the active one at the nominal ratio" begin
        ld     = FixedLoad(; id = 2, node = 1, p_set = 1.0, q_set = 0.5, c_curt = [5000.0])
        result = quiet(() -> solve_opf(cl_node(ld), IVRFormulation, OPTIMIZER))

        # 0.4 of 1.0 is served, so 0.4 of 0.5 of reactive power is
        sol = nw_solution(result, 1)["unit"]["2"]
        @test sol["p_set"] ≈ 0.4 atol = 1e-4
        @test sol["q_set"] ≈ 0.2 atol = 1e-4
        @test sol["p_curt"] ≈ 0.6 atol = 1e-4
        @test result["objective"] ≈ 3004.0 atol = 1e-3

        # a load that takes no active power has no ratio, and keeps its reactive demand
        idle = FixedLoad(; id = 2, node = 1, p_set = 0.0, q_set = 0.1, c_curt = [5000.0])
        nm   = instantiate_model(cl_node(idle), OptimalPowerFlowProblem, IVRFormulation)
        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (2, 1))) == 0.0

        result = quiet(() -> solve_opf(cl_node(idle), IVRFormulation, OPTIMIZER))
        @test nw_solution(result, 1)["unit"]["2"]["q_set"] ≈ 0.1 atol = 1e-4
    end

    @testset "it is a generator that can only be switched on, to the cent" begin
        # a curtailable load is the load, and next to it a generator that sheds it at the same price
        load  = [1.0, 0.8, 0.4, 1.0]
        dim   = Dimension(:time => length(load))
        p_set = nw_vector(dim, :time, load)

        ld  = FixedLoad(; id = 2, node = 1, p_set, c_curt = [1000.0])
        emu = Dict{Int,AbstractUnit}(3 => Generator(; id = 3, node = 1, p_min = 0.0, q_min = -5.0, q_max = 5.0,
                                                      p_max = p_set, c = [0.0, 1000.0]))
        fixed = FixedLoad(; id = 2, node = 1, p_set)

        function emulated()
            I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0))
            U = Dict{Int,AbstractUnit}(
                1 => Generator(; id = 1, node = 1, p_max = 0.5, q_min = -5.0, q_max = 5.0, c = [0.0, 10.0]),
                2 => fixed)
            merge!(U, emu)
            return NetworkData(Network(I, Dict{Int,AbstractEdge}(), U; dim); s_base_mva = 100.0)
        end

        a = solve_opf(cl_node(ld; dim, pmax = 0.5), LPFFormulation, CL_HIGHS)
        b = solve_opf(emulated(), LPFFormulation, CL_HIGHS)

        @test a["termination_status"] == JuMP.OPTIMAL
        @test a["objective"] ≈ b["objective"] rtol = 1e-9

        # 10 · 0.5 and 1000 · 0.5, then 10 · 0.5 and 1000 · 0.3, then 10 · 0.4, then the first again
        @test a["objective"] ≈ 505.0 + 305.0 + 4.0 + 505.0 atol = 1e-6

        for n in 1:length(load)
            @test nw_solution(a, n)["unit"]["2"]["p_curt"] ≈ nw_solution(b, n)["unit"]["3"]["p_gen"] atol = 1e-7
        end
    end
end
