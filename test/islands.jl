################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/islands.jl                                                            #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
# v0.4.0 - linearized formulation cut                                          #
# v0.4.0 - the anchored load flow island is lossless and held by a PV node     #
################################################################################

# Which nodes can exchange power, what a model does about an island that cannot
# be supplied, and how an island that can be supplied gets an angle to be
# measured against.

@testset "islands" begin

    br(id, i, j; kw...)   = Branch(; id, terminals = [i, j], r = 0.01, x = 0.1, kw...)
    gen(id, i; kw...)     = Generator(; id, node = i, p_max = 5.0, kw...)
    load(id, i; pd = 1.0) = FixedLoad(; id, node = i, p_set = pd)

    "a network of `n` nodes whose reference node is `reference`, none when it is 0, and whose `PV` nodes are `pv`"
    function toy(; n = 4, edges, units = AbstractUnit[], reference = 1, pv = (), dim = nothing)
        I = Dict{Int,AbstractNode}(i => Node(; id = i, type = i == reference ? REF : i in pv ? PV : PQ)
                                   for i in 1:n)
        E = Dict{Int,AbstractEdge}(e.id => e for e in edges)
        U = Dict{Int,AbstractUnit}(u.id => u for u in units)

        return NetworkData(dim === nothing ? Network(I, E, U) : Network(I, E, U; dim))
    end

    "the same edge, out of service"
    function out_of_service(c::AbstractEdge)
        kw = Dict{Symbol,Any}(f => getfield(c, f) for f in fieldnames(typeof(c)))
        kw[:status] = false

        return typeof(c)(; kw...)
    end

    message(f) = try f(); nothing catch e e isa ArgumentError ? e.msg : rethrow() end

    @testset "an island is what a path of connecting edges reaches" begin
        data = toy(n = 5, edges = [br(1, 1, 2), br(2, 2, 3), br(3, 4, 5)])

        @test islands(data) == [[1, 2, 3], [4, 5]]
        @test islands(network(data)) == islands(data)
        @test islands(data; nw = 1) == islands(data)
        @test islands(data; without = [2]) == [[1, 2], [3], [4, 5]]
        @test islands(data; without = [1, 2, 3]) == [[i] for i in 1:5]
        @test islands(instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation;
                                        build = false)) == islands(data)

        # an edge out of service is not there to join anything
        data = toy(n = 5, edges = [br(1, 1, 2), br(2, 2, 3; status = false), br(3, 4, 5)])
        @test islands(data) == [[1, 2], [3], [4, 5]]

        # and neither is a node, nor an edge that was to reach it
        I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2),
                                   3 => Node(; id = 3, status = false))
        E = Dict{Int,AbstractEdge}(1 => br(1, 1, 2))
        @test islands(NetworkData(Network(I, E, Dict{Int,AbstractUnit}()))) == [[1, 2]]
    end

    @testset "which islands there are depends on the network index" begin
        dim  = Dimension(:time => 3)
        data = toy(n = 3, dim = dim, edges = [br(1, 1, 2),
                                              br(2, 2, 3; status = nw_vector(dim, [true, false, true]))])

        @test islands(data; nw = 1) == [[1, 2, 3]]
        @test islands(data; nw = 2) == [[1, 2], [3]]
        @test islands(data; nw = 3) == [[1, 2, 3]]
    end

    @testset "an island with load and nothing to supply it is refused" begin
        data = toy(edges = [br(1, 1, 2), br(2, 3, 4)],
                   units = [gen(1, 1), load(2, 2), load(3, 4)])

        msg = message(() -> check_islands(data))
        @test msg !== nothing
        @test occursin("[3, 4]", msg) && occursin("network index 1", msg)
        @test occursin("no reference node and no source", msg)

        # the model refuses it before it builds, in every problem
        for P in (LoadFlowProblem, OptimalPowerFlowProblem)
            @test_throws ArgumentError instantiate_model(data, P, IVRFormulation)
        end
        @test_throws ArgumentError solve_opf(data, IVRFormulation, OPTIMIZER)

        # unless nobody asked for it to be built
        @test instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation;
                                build = false) isa NetworkModel

        # a source is enough, a reference node is enough, and units are not needed
        @test check_islands(toy(edges = [br(1, 1, 2), br(2, 3, 4)],
                                units = [gen(1, 1), load(2, 2), gen(3, 3), load(4, 4)])) === nothing
        @test check_islands(toy(edges = [br(1, 1, 2), br(2, 3, 4)],
                                units = [gen(1, 1), load(2, 2)])) === nothing   # empty island
        @test check_islands(toy(edges = [br(1, 1, 2), br(2, 3, 4)], reference = 3,
                                units = [gen(1, 1), load(2, 2), load(3, 4)])) === nothing
    end

    @testset "it is a network that went wrong that gets refused: case14 with node 14 cut off" begin
        data = quiet(() -> parse_file(case("case14")))
        net  = network(data)
        cut  = [e for (e, c) in edges(net) if sort(terminals(c)) in ([9, 14], [13, 14])]
        E    = Dict{Int,AbstractEdge}(net.edge)
        for e in cut
            E[e] = out_of_service(E[e])
        end
        island = NetworkData(Network(net.node, E, net.unit); name = "case14, node 14 cut off",
                             s_base_mva = s_base_mva(data))

        @test length(cut) == 2
        @test islands(island) == [collect(1:13), [14]]

        for solve in (() -> solve_lf(island, IVRFormulation, OPTIMIZER),
                      () -> solve_opf(island, IVRFormulation, OPTIMIZER))
            msg = message(() -> quiet(solve))
            @test msg !== nothing && occursin("[14]", msg)
        end

        # the network it was cut from is still fine
        @test solve_lf(data, IVRFormulation, OPTIMIZER)["termination_status"] ==
              JuMP.LOCALLY_SOLVED
    end

    @testset "an island with a source and no reference node is anchored" begin
        data = toy(edges = [br(1, 1, 2), br(2, 3, 4)],
                   units = [gen(1, 1), load(2, 2), gen(3, 3), load(4, 4)])

        for F in (IVRFormulation,)
            nm = instantiate_model(data, OptimalPowerFlowProblem, F)

            @test collect(keys(_HPM.con(nm)[:cstr_node_voltage_reference])) == [1]
            @test collect(keys(_HPM.con(nm)[:cstr_node_voltage_anchor])) == [3]       # the lowest node

            result = quiet(() -> solve_opf(data, F, OPTIMIZER))
            sol    = nw_solution(result)["node"]
            @test result["termination_status"] == JuMP.LOCALLY_SOLVED
            @test sol["1"]["v_angl"] ≈ 0 atol = 1e-6
            @test sol["3"]["v_angl"] ≈ 0 atol = 1e-6
            @test sol["4"]["v_angl"] < sol["3"]["v_angl"]                           # the load pulls it
        end

        # a network that has its reference node needs none
        whole = toy(edges = [br(1, 1, 2), br(2, 2, 3), br(3, 3, 4)],
                    units = [gen(1, 1), load(2, 2), load(3, 4)])
        nm    = instantiate_model(whole, OptimalPowerFlowProblem, IVRFormulation)
        @test isempty(_HPM.con(nm)[:cstr_node_voltage_anchor])

        # and a load flow anchors the same way. Nothing in the island closes its
        # balance, so it is lossless, and its generator holds the voltage
        lf = toy(edges = [br(1, 1, 2), br(2, 3, 4; r = 0.0)], pv = (3,),
                 units = [gen(1, 1), load(2, 2), gen(3, 3; p_set = 1.0), load(4, 4)])
        pf = quiet(() -> solve_lf(lf, IVRFormulation, OPTIMIZER))
        @test pf["termination_status"] == JuMP.LOCALLY_SOLVED
        @test nw_solution(pf)["node"]["3"]["v_angl"] ≈ 0 atol = 1e-6
    end

    @testset "every network index is checked, once for each shape" begin
        dim  = Dimension(:time => 3)
        data = toy(n = 3, dim = dim, units = [gen(1, 1), load(2, 3)],
                   edges = [br(1, 1, 2), br(2, 2, 3; status = nw_vector(dim, [true, true, false]))])

        msg = message(() -> check_islands(data))
        @test msg !== nothing && occursin("network index 3", msg)

        fine = toy(n = 3, dim = dim, units = [gen(1, 1), load(2, 3)],
                   edges = [br(1, 1, 2), br(2, 2, 3)])
        @test check_islands(fine) === nothing
    end
end
