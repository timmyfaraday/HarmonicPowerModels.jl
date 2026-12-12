################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/hierarchy.jl                                                          #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
# v0.4.0 - linearized formulation cut                                          #
################################################################################

"case5 with edge 5, which has a turns ratio, rebuilt as a transformer carrying `extra`"
function as_transformer(; extra...)
    data = quiet(() -> parse_file(case("case5")))
    net  = network(data)
    tf   = edge(net, 5)::Transformer
    E    = Dict{Int,AbstractEdge}(net.edge)

    E[5] = Transformer(; id = tf.id, name = tf.name, terminals = tf.terminals, r = tf.r, x = tf.x,
                       g_shnt = tf.g_shnt, b_shnt = tf.b_shnt, t_magn = tf.t_magn, t_angl = tf.t_angl, s_max = tf.s_max,
                       v_angl_min = tf.v_angl_min, v_angl_max = tf.v_angl_max, status = tf.status, extra...)

    return NetworkData(Network(net.node, E, net.unit);
                       name = "case5 with a controlled transformer", s_base_mva = s_base_mva(data))
end

@testset "component hierarchy" begin

    @testset "the type tree" begin
        @test Branch <: AbstractBranch <: AbstractEdge <: AbstractComponent
        @test Transformer <: AbstractTransformer <: AbstractEdge

        @test Generator <: AbstractGenerator <: AbstractUnit
        @test FixedLoad <: AbstractLoad <: AbstractUnit
        @test Shunt <: AbstractShunt <: AbstractUnit

        # a branch transports and so has no turns ratio; a transformer does
        @test :t_magn ∉ fieldnames(Branch)
        @test :t_magn ∈ fieldnames(Transformer)

        for T in (Branch, Transformer)
            @test T in edge_types()
        end

        # a cable and an overhead line are a Branch with another length, not types
        @test !isdefined(_HPM, :Cable) && !isdefined(_HPM, :OverheadLine)
        @test !any(T -> nameof(T) in (:Cable, :OverheadLine), edge_types())

        # a rating that follows the weather is a profile in the `s_max` of any branch
        br = Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 1.5)
        @test dynamic_rating(br) == [1.5, 1.5]
        for T in (Generator, FixedLoad, Shunt)
            @test T in unit_types()
        end
    end

    @testset "a controllable tap is fixed in a load flow" begin
        # a load flow has no freedom, so a transformer whose angle or magnitude can
        # move must behave exactly as the one it was built from
        reference = quiet(() -> solve_lf(case("case5"), IVRFormulation, OPTIMIZER))

        for data in (as_transformer(; pst = true, t_angl_min = -0.3, t_angl_max = 0.3),
                     as_transformer(; oltc = true, t_magn_min = 0.9, t_magn_max = 1.1))
            result = quiet(() -> solve_lf(data, IVRFormulation, OPTIMIZER))

            @test result["termination_status"] == JuMP.LOCALLY_SOLVED
            for i in keys(nw_solution(reference)["node"])
                @test nw_solution(result)["node"][i]["v_magn"] ≈
                      nw_solution(reference)["node"][i]["v_magn"] atol = 1e-7
            end
        end
    end

    @testset "a controllable tap is a decision in a dispatch problem" begin
        fixed = quiet(() -> solve_opf(case("case5"), IVRFormulation, OPTIMIZER))

        @testset "$name" for (name, extra) in (
                ("angle", (pst  = true, t_angl_min = -0.2, t_angl_max = 0.2)),
                ("magnitude", (oltc = true, t_magn_min = 0.9, t_magn_max = 1.1)))
            data   = as_transformer(; extra...)
            nm     = instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation)
            result = quiet(() -> optimize_model!(nm, OPTIMIZER))

            @test result["termination_status"] == JuMP.LOCALLY_SOLVED

            # a free tap enlarges the feasible set, so the optimum cannot be worse
            @test result["objective"] <= fixed["objective"] + 1e-6

            # and the tap it chose sits inside its limits
            tap = nw_solution(result)["edge"]["5"]["terminal"]["1"]["tap"]
            if name == "angle"
                @test tap["t_magn"] ≈ edge(nm, 5).t_magn[1] atol = 1e-6     # magnitude preserved
                @test -0.2 - 1e-6 <= tap["t_angl"] <= 0.2 + 1e-6
            else
                @test 0.9 - 1e-6 <= tap["t_magn"] <= 1.1 + 1e-6
                @test tap["t_angl"] ≈ edge(nm, 5).t_angl[1] atol = 1e-6     # angle preserved
            end
        end
    end

    @testset "a transformer with three windings hides its star point" begin
        r, x = [0.010, 0.020, 0.030], [0.100, 0.200, 0.300]

        star = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.02),
                                   2 => Node(; id = 2), 3 => Node(; id = 3)),
            Dict{Int,AbstractEdge}(1 => Transformer(; id = 1,
                                                    terminals = [1, 2, 3],
                                                    r = r, x = x)),
            Dict{Int,AbstractUnit}(1 => Generator(; id = 1, node = 1),
                                   2 => FixedLoad(; id = 2, node = 2, p_set = 0.40, q_set = 0.15),
                                   3 => FixedLoad(; id = 3, node = 3, p_set = 0.25, q_set = 0.10)));
            name = "star")

        split = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.02),
                                   2 => Node(; id = 2), 3 => Node(; id = 3),
                                   4 => Node(; id = 4)),
            Dict{Int,AbstractEdge}(k => Branch(; id = k, terminals = [k, 4],
                                               r = r[k], x = x[k]) for k in 1:3),
            Dict{Int,AbstractUnit}(1 => Generator(; id = 1, node = 1),
                                   2 => FixedLoad(; id = 2, node = 2, p_set = 0.40, q_set = 0.15),
                                   3 => FixedLoad(; id = 3, node = 3, p_set = 0.25, q_set = 0.10)));
            name = "split")

        # the star point is not a node: three nodes, one edge, three arcs
        @test length(ids(network(star), Node)) == 3
        @test length(arcs(network(star))) == 3
        @test nterminals(edge(network(star), 1)) == 3

        a = quiet(() -> solve_lf(star,  IVRFormulation, OPTIMIZER))
        b = quiet(() -> solve_lf(split, IVRFormulation, OPTIMIZER))

        for i in 1:3
            @test nw_solution(a)["node"]["$i"]["v_magn"] ≈ nw_solution(b)["node"]["$i"]["v_magn"] atol = 1e-8
            @test nw_solution(a)["node"]["$i"]["v_angl"] ≈ nw_solution(b)["node"]["$i"]["v_angl"] atol = 1e-8
        end
        @test nw_solution(a)["unit"]["1"]["p_unit"] ≈ nw_solution(b)["unit"]["1"]["p_unit"] atol = 1e-8

        # the star point appears in the edge, and nowhere among the nodes
        @test !haskey(nw_solution(a)["node"], "4")
        @test length(nw_solution(a)["edge"]["1"]["terminal"]) == 3
    end
end

################################################################################
# Units that couple network indices                                            #
################################################################################

"""
A lossless two node network whose cheap generator has an energy limit, and whose
dear one behind the load makes up the rest: every number below is exact.
"""
function allocation_network(prices, limit; period::Union{Nothing,Int} = nothing)
    dim = Dimension(:time => length(prices))
    period === nothing || (dim_meta(dim, :time)[:period_length] = period)

    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(1 => Branch(; id = 1, terminals = [1, 2],
                                           r = 0.0, x = 0.01))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       e_per_max = limit,
                       c = nw_vector(dim, [[0.0, p] for p in prices])),
        2 => Generator(; id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       c = [0.0, 200.0]),
        3 => FixedLoad(; id = 3, node = 2, p_set = 0.20, q_set = 0.05))

    return NetworkData(Network(I, E, U; dim); name = "allocation", s_base_mva = 100.0)
end

@testset "units that couple network indices" begin

    # Four steps of 0.2 pu, cheap-dear-cheap-dear at 10 and 100, with a generator
    # at 200 behind the load to make up whatever the limit will not allow.
    #
    #   no limit        : 10(.2) + 100(.2) + 10(.2) + 100(.2)            = 44
    #   0.3 per horizon : the 0.3 goes to the two cheap steps, 200 pays for
    #                     0.2 + 0.1 + 0.2 of the rest                     = 103
    #   0.3 per day     : 0.3 in each half, 200 pays for 0.1 in each      = 64
    @testset "a generator can be given an energy limit per period" begin
        prices = [10.0, 100.0, 10.0, 100.0]
        cheap(result) = [nw_solution(result, n)["unit"]["1"]["p_gen"] for n in 1:4]

        free = quiet(() -> solve_model(allocation_network(prices, Inf),
                                       OptimalPowerFlowProblem, IVRFormulation, OPTIMIZER))
        @test cheap(free) ≈ [0.2, 0.2, 0.2, 0.2] atol = 1e-6
        @test free["objective"] ≈ 44.0 atol = 1e-4

        # one period spanning the horizon: the allowance goes to the cheap steps
        loose = quiet(() -> solve_model(allocation_network(prices, 0.3),
                                        OptimalPowerFlowProblem, IVRFormulation, OPTIMIZER))
        pg = cheap(loose)
        @test sum(pg) ≈ 0.3 atol = 1e-6
        @test pg[2] < 1e-6
        @test pg[4] < 1e-6
        @test loose["objective"] ≈ 103.0 atol = 1e-4

        # grouped into two days, it gets the same allowance in each of them
        grouped = quiet(() -> solve_model(allocation_network(prices, 0.3; period = 2),
                                          OptimalPowerFlowProblem, IVRFormulation, OPTIMIZER))
        pg = cheap(grouped)
        @test sum(pg[1:2]) ≈ 0.3 atol = 1e-6
        @test sum(pg[3:4]) ≈ 0.3 atol = 1e-6
        @test grouped["objective"] ≈ 64.0 atol = 1e-4

        # one row per limited generator per period, and none for the others
        nm = instantiate_model(allocation_network(prices, 0.3; period = 2),
                               OptimalPowerFlowProblem, IVRFormulation)
        @test haskey(_HPM.registered_constraints(nm), (1, :cstr_gen_energy, 1))
        @test haskey(_HPM.registered_constraints(nm), (3, :cstr_gen_energy, 1))
        @test !haskey(_HPM.registered_constraints(nm), (2, :cstr_gen_energy, 1))
        @test !haskey(_HPM.registered_constraints(nm), (1, :cstr_gen_energy, 2))

        # an infinite limit is the absence of a row, not a row against infinity
        open = instantiate_model(allocation_network(prices, Inf), OptimalPowerFlowProblem,
                                 IVRFormulation)
        @test !haskey(_HPM.registered_constraints(open), (1, :cstr_gen_energy, 1))

        @test_throws ArgumentError Generator(; id = 1, node = 1,
                                             e_per_max = -1.0)
        @test Generator(; id = 1, node = 1).e_per_max == Inf
    end

    @testset "a time coupled unit says so when there is no time" begin
        I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2))
        E = Dict{Int,AbstractEdge}(1 => Branch(; id = 1, terminals = [1, 2],
                                               r = 0.001, x = 0.01))
        U = Dict{Int,AbstractUnit}(1 => Generator(; id = 1, node = 1, p_max = 5.0),
                                   3 => Generator(; id = 3, node = 2, p_max = 1.0,
                                                  e_per_max = 0.5))
        data = NetworkData(Network(I, E, U); name = "no time")

        err = try
            instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("couples network indices along `:time`", err.msg)
    end
end
