################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/rd.jl                                                                 #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - the window tests of test/rd.jl, without the rolling horizon         #
################################################################################

const WINDOW_PRICES = [10.0, 10.0, 10.0, 200.0]

"a radial network over `length(prices)` steps whose expensive generator is priced per step"
function window_network(prices = WINDOW_PRICES; energy = 0.4, energy_final = NaN,
                        extra_dims = ())
    dim = Dimension(:time => length(prices), extra_dims...)

    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 1.0, c = [0.0, 10.0]),
        2 => Generator(; id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0, p_set = 0.0,
                       c = nw_vector(dim, :time, [[0.0, c] for c in prices])),
        3 => FixedLoad(; id = 3, node = 2, p_set = 1.0, q_set = 0.0),
        4 => Storage(; id = 4, node = 2, e_max = energy, e_init = energy,
                     e_fin = energy_final,
                     p_chg_max = 0.0, p_dch_max = 0.5,
                     η_chg = 1.0, η_dch = 1.0))

    return NetworkData(Network(I, E, U; dim); name = "window", s_base_mva = 100.0)
end

"an edge without physics whose one integer decides the shape of a model"
Base.@kwdef struct IntegerGate <: AbstractEdge
    id       ::Int
    terminals::Vector{Int}
    gate     ::NetworkQuantity{Int}
    status   ::NetworkQuantity{Bool} = true
    ext      ::Dict{Symbol,Any}      = Dict{Symbol,Any}()
end
_HPM.structure_gates(::IntegerGate) = (:gate,)

@testset "windows over a dimension" begin

    @testset "a window is an ordinary data set over fewer coordinates" begin
        data = window_network()
        w    = window(data, :time, 2:3)

        @test w isa NetworkData
        @test dim_names(w) == (:time,)
        @test dim_length(w) == 2
        @test nw_ids(w) == [1, 2]                     # indexed from one, not from two
        @test s_base_mva(w) == s_base_mva(data)

        # the profile of the source is sliced, not recomputed
        for (k, n) in enumerate(2:3)
            @test unit(network(w), 2; nw = k).c == unit(network(data), 2; nw = n).c
        end

        # and what does not vary is left as a plain value
        @test !has_nw_data(units(network(w))[1])
        @test units(network(w))[3].p_set == 1.0
    end

    @testset "a window keeps every other dimension whole" begin
        data = window_network(; extra_dims = (:contingency => 3,))
        w    = window(data, :time, 3:4)

        @test dim_names(w) == (:time, :contingency)
        @test dim_length(w, :time) == 2
        @test dim_length(w, :contingency) == 3
        @test dim_length(w) == 6

        # window index k sits at the source index with the same contingency
        idx = window_indices(data, :time, 3:4)
        @test length(idx) == 6
        for m in nw_ids(w)
            @test coordinates(w, m).contingency == coordinates(data, idx[m]).contingency
            @test coordinates(data, idx[m]).time == (3:4)[coordinates(w, m).time]
        end
        @test window_indices(data, :time, 1:4) == nw_ids(data)
    end

    @testset "a window carries the properties of the coordinates it keeps" begin
        dim = Dimension(:time => [Dict{Symbol,Any}(:duration => d) for d in (0.25, 0.5, 1.0, 2.0)])
        I   = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF))
        E   = Dict{Int,AbstractEdge}(1 => Branch(; id = 1, terminals = [1, 1], r = 0.0, x = 0.1))
        U   = Dict{Int,AbstractUnit}(1 => Generator(; id = 1, node = 1))
        data = NetworkData(Network(I, E, U; dim))

        w = window(data, :time, 2:4)
        @test [dim_prop(w, :time, k, :duration) for k in 1:3] == [0.5, 1.0, 2.0]
    end

    @testset "a window re-derives its topology from the statuses it kept" begin
        dim  = Dimension(:time => 4)
        out  = nw_vector(dim, (n, c) -> n != 2)          # edge 2 is out at step 2 only
        I    = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2))
        E    = Dict{Int,AbstractEdge}(
            1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1),
            2 => Branch(; id = 2, terminals = [1, 2], r = 0.0, x = 0.2, status = out))
        U    = Dict{Int,AbstractUnit}(1 => Generator(; id = 1, node = 1),
                                      2 => FixedLoad(; id = 2, node = 2, p_set = 0.1))
        data = NetworkData(Network(I, E, U; dim))

        # a window that spans the outage still switches
        early = window(data, :time, 1:2)
        @test switchable(network(early)) == [(:edge, 2)]
        @test 2 ∈ ids(network(early), Branch; nw = 1)
        @test 2 ∉ ids(network(early), Branch; nw = 2)

        # one that steps over it has nothing switchable left at all
        late = window(data, :time, 3:4)
        @test isempty(switchable(network(late)))
        @test all(2 ∈ ids(network(late), Branch; nw = n) for n in nw_ids(late))
    end

    @testset "a window says what it cannot cut" begin
        data = window_network()

        @test_throws ArgumentError window(data, :scenario, 1:2)
        @test_throws ArgumentError window(data, :time, Int[])
        @test_throws ArgumentError window(data, :time, 3:5)
        @test_throws ArgumentError window(data, :time, 0:2)
    end

    @testset "a profile target follows its window" begin
        dim     = Dimension(:time => 4)
        profile = nw_vector(dim, [0.1, 0.2, 0.3, 0.4])
        net     = network(window_network())
        net.unit[4] = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.1, p_chg_max = 0.0, p_dch_max = 0.5,
                              terminal = [Pin(profile)])
        data = NetworkData(Network(net.node, net.edge, net.unit; dim))

        # the last window reads its own indices, not the first ones
        sliced = units(network(window(data, :time, 3:4)))[4].terminal
        @test only(sliced) isa Pin && only(sliced).e isa NetworkVector
        @test only(sliced).e.data == [0.3, 0.4]
        @test only(units(network(window(data, :time, 2:2)))[4].terminal).e == 0.2

        # one that does not vary is left alone
        net.unit[4] = Storage(; id = 4, node = 2, e_max = 0.5, p_dch_max = 0.5, terminal = [Pin(0.3), Floor(0.2)])
        flat = NetworkData(Network(net.node, net.edge, net.unit; dim))
        @test [t.e for t in units(network(window(flat, :time, 3:4)))[4].terminal] == [0.3, 0.2]
    end

    @testset "when two network indices give the same model" begin
        data = window_network()
        net  = network(data)

        # nothing switches and no gate varies, so one shape serves the year
        @test !structure_varies(data)
        @test all(same_structure(data, 1, n) for n in 2:4)
        @test all(same_topology(data, 1, n) for n in 2:4)

        # and `topology` proves it by handing back the very same object
        @test topology(net; nw = 1) === topology(net; nw = 4)
        @test length(topologies(net)) == 1

        # the gates are the fields the model asks a question of before writing
        @test structure_gates(edges(net)[1]) == (:s_max, :v_angl_min, :v_angl_max)
        @test structure_gates(units(net)[1]) == (:p_min, :p_max, :q_min, :q_max)
        @test structure_gates(units(net)[3]) == ()          # a fixed load has none
        @test structure_gates(units(net)[4]) == (:s_max,)   # a storage unit has its converter
    end

    @testset "a converter rating that is finite at one index only is a change of shape" begin
        dim  = Dimension(:time => 4)
        net  = network(window_network())
        net.unit[4] = Storage(; id = 4, node = 2, e_max = 0.4, e_init = 0.4, p_dch_max = 0.5,
                              s_max = nw_vector(dim, [Inf, Inf, 0.3, 0.3]))
        data = NetworkData(Network(net.node, net.edge, net.unit; dim))

        @test structure_varies(data)
        @test same_structure(data, 1, 2)
        @test !same_structure(data, 2, 3)
        @test same_structure(data, 3, 4)
    end

    @testset "an outage is a change of topology" begin
        dim  = Dimension(:time => 4)
        data = window_network()
        net  = network(data)
        net.edge[1] = Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5,
                             status = nw_vector(dim, (n, c) -> n != 3))
        data = NetworkData(Network(net.node, net.edge, net.unit; dim))

        @test structure_varies(data)
        @test same_structure(data, 1, 2)
        @test !same_topology(data, 2, 3)
        @test !same_structure(data, 2, 3)
        @test same_structure(data, 2, 4)                    # in service at both
    end

    @testset "a gate changes the model without touching the topology" begin
        # the branch is in service throughout — only its rating moves, and only
        # across the boundary between finite and unlimited
        dim  = Dimension(:time => 3)
        net  = network(window_network())
        net.edge[1] = Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1,
                             s_max = nw_vector(dim, [0.5, 0.9, Inf]))
        data = NetworkData(Network(net.node, net.edge, net.unit; dim))

        # the topology cannot tell the difference: nothing went out of service
        @test isempty(switchable(network(data)))
        @test all(same_topology(data, 1, n) for n in 2:3)

        # but the model does, and `same_structure` is what catches it
        @test structure_varies(data)
        @test same_structure(data, 1, 2)                    # 0.5 and 0.9 both bound
        @test !same_structure(data, 1, 3)                   # Inf writes no rating

        # and that is not a theory about the code, it is what gets built
        counts = map(1:3) do n
            nm = instantiate_model(window(data, :time, n:n), OptimalPowerFlowProblem, LPFFormulation)
            sum(JuMP.num_constraints(nm.model, F, S) for (F, S) in
                JuMP.list_of_constraint_types(nm.model))
        end
        @test counts[1] == counts[2]
        @test counts[3] < counts[1]
    end

    @testset "a limit that crosses ±π/2 does not change the shape" begin
        # π/2 = 1.571 is where an angle limit stops being one. It means nothing to a power
        # limit or a rating, which only the boundary with unlimited can change
        dim = Dimension(:time => 3)
        v(x) = nw_vector(dim, x)
        function limited(; pmax = 5.0, rate_a = 0.5, angmin = -pi / 2)
            net = network(window_network([10.0, 40.0, 90.0]))
            net.unit[1] = Generator(; id = 1, node = 1, q_min = -5.0, q_max = 5.0, p_set = 1.0,
                                    p_max = pmax, c = [0.0, 10.0])
            net.edge[1] = Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = rate_a, v_angl_min = angmin)
            return NetworkData(Network(net.node, net.edge, net.unit; dim))
        end

        data = limited(; pmax = v([1.0, 2.0, Inf]))
        @test same_structure(data, 1, 2)                    # 1.0 and 2.0 pu both bound
        @test !same_structure(data, 1, 3)                   # Inf writes no bound

        data = limited(; rate_a = v([1.0, 2.0, Inf]))
        @test same_structure(data, 1, 2)
        @test !same_structure(data, 1, 3)

        # an angle limit still is one only inside (-π/2, π/2)
        data = limited(; angmin = v([-1.0, -1.2, -1.6]))
        @test same_structure(data, 1, 2)
        @test !same_structure(data, 1, 3)
    end

    @testset "an integer gate separates two shapes" begin
        # 0 and 1 are both finite and both inside (-π/2, π/2), which is all a gate
        # used to ask, so a switch open at one index and closed at the next would
        # have been updated into the wrong shape
        dim = Dimension(:time => 3)
        I   = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0), 2 => Node(; id = 2))
        E   = Dict{Int,AbstractEdge}(
            1 => IntegerGate(; id = 1, terminals = [1, 2], gate = nw_vector(dim, [1, 0, 1])))
        data = NetworkData(Network(I, E, Dict{Int,AbstractUnit}(); dim))

        @test isempty(switchable(network(data)))            # nothing went out of service
        @test structure_varies(data)
        @test same_structure(data, 1, 3)
        @test !same_structure(data, 1, 2)
    end

    @testset "update_model! refuses data of another shape" begin
        data = window_network()
        nm   = instantiate_model(window(data, :time, 1:2), OptimalPowerFlowProblem, LPFFormulation)

        err = try
            update_model!(nm, window(data, :time, 1:3))
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("same shape", err.msg)

        # and accepts one of the same shape, leaving the model the size it was
        before = JuMP.num_variables(nm.model)
        update_model!(nm, window(data, :time, 3:4))
        @test JuMP.num_variables(nm.model) == before
        @test length(registered_constraints(nm)) > 0
    end

    @testset "a binary variable stays binary through fixing and updating" begin
        data = window_network()
        nm   = instantiate_model(window(data, :time, 1:2), OptimalPowerFlowProblem, LPFFormulation)

        z = variable!(nm, :z, 7; nw = 1, start = 1.0, binary = true)
        @test JuMP.is_binary(z)
        @test JuMP.start_value(z) == 1.0
        @test !JuMP.is_binary(variable!(nm, :w, 7; nw = 1))

        # asked for again it is the same variable, not a second one
        count = JuMP.num_variables(nm.model)
        @test variable!(nm, :z, 7; nw = 1) === z
        @test JuMP.num_variables(nm.model) == count

        # a load flow pins it and a dispatch problem releases it, binary throughout
        variable!(nm, :z, 7; nw = 1, fix = 0)
        @test JuMP.is_fixed(z) && JuMP.fix_value(z) == 0 && JuMP.is_binary(z)
        variable!(nm, :z, 7; nw = 1)
        @test !JuMP.is_fixed(z) && JuMP.is_binary(z)

        # and an update of the same shape leaves it where it was
        update_model!(nm, window(data, :time, 3:4))
        @test _HPM.var(nm, :z, 7; nw = 1) === z
        @test JuMP.is_binary(z)
    end
end
