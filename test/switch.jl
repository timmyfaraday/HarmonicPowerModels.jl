################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/switch.jl                                                             #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

# What a switch is, before any model is built from one: the data it takes and
# refuses, how it sits in a network, and how a table says it.

@testset "switch" begin

    @testset "a switch is closed, locked and between two nodes unless told otherwise" begin
        sw = Switch(; id = 1, terminals = [2, 7])

        @test sw isa AbstractSwitch
        @test sw isa AbstractEdge
        @test sw.lock === LOCKED
        @test sw.position == 1
        @test isinf(sw.s_max)
        @test sw.v_angl_min == -Float64(pi) && sw.v_angl_max == Float64(pi)
        @test is_active(sw)
        @test Switch in edge_types()

        free = Switch(; id = 2, terminals = [3, 4], lock = FREE, position = 0, s_max = 2.0)
        @test free.lock === FREE && free.position == 0 && free.s_max == 2.0
    end

    @testset "it says what it refuses" begin
        two = [1, 2]

        @test_throws ArgumentError Switch(; id = 1, terminals = [1])
        @test_throws ArgumentError Switch(; id = 1, terminals = [1, 2, 3])
        @test_throws ArgumentError Switch(; id = 1, terminals = two, position = 2)
        @test_throws ArgumentError Switch(; id = 1, terminals = two, position = -1)
        @test_throws ArgumentError Switch(; id = 1, terminals = two, s_max = -1.0)
        @test_throws ArgumentError Switch(; id = 1, terminals = two, v_angl_min = 0.1)
        @test_throws ArgumentError Switch(; id = 1, terminals = two, v_angl_max = -0.1)

        err = try Switch(; id = 7, terminals = [1, 2, 3]) catch e e end
        @test occursin("switch 7", err.msg) && occursin("exactly two", err.msg)

        # at every network index, not only the first
        dim = Dimension(:time => 3)
        @test_throws ArgumentError Switch(; id = 1, terminals = two,
                                          position = nw_vector(dim, [1, 0, 2]))
        @test Switch(; id = 1, terminals = two,
                     position = nw_vector(dim, [1, 0, 1])).position isa NetworkVector
    end

    @testset "it is an edge like any other, so an outage takes it out" begin
        dim = Dimension(:time => 3)
        I   = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0), 2 => Node(; id = 2))
        E   = Dict{Int,AbstractEdge}(
            1 => Switch(; id = 1, terminals = [1, 2], status = nw_vector(dim, [true, false, true])))
        net = Network(I, E, Dict{Int,AbstractUnit}(); dim)

        @test ids(net, Switch; nw = 1) == [1]
        @test ids(net, AbstractSwitch; nw = 1) == [1]
        @test isempty(ids(net, Branch; nw = 1))
        @test isempty(ids(net, Switch; nw = 2))             # out of service, no arcs
        @test edge_arcs(net, 1; nw = 1) == [_HPM.Arc(1, 1, 1), _HPM.Arc(1, 2, 2)]
        @test only(switchable(net)) == (:edge, 1)           # a status that varies, as for a branch
    end

    @testset "a position that changes is a change of shape, a rating that stops binding too" begin
        dim = Dimension(:time => 4)
        I   = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0), 2 => Node(; id = 2))
        E   = Dict{Int,AbstractEdge}(
            1 => Switch(; id = 1, terminals = [1, 2], position = nw_vector(dim, [1, 0, 1, 1]),
                        s_max = nw_vector(dim, [1.0, 1.0, 1.0, Inf])))
        data = NetworkData(Network(I, E, Dict{Int,AbstractUnit}(); dim))

        @test structure_gates(edges(network(data))[1]) == (:s_max, :position)
        @test isempty(switchable(network(data)))            # nothing went out of service
        @test same_structure(data, 1, 3)
        @test !same_structure(data, 1, 2)                   # open against closed
        @test !same_structure(data, 3, 4)                   # a rating against none
    end

    @testset "a table reads it, lock and all" begin
        base = (node = (id = [1, 2], type = ["REF", "PQ"]),
                unit = (id = [1, 2], component = ["Generator", "FixedLoad"], node = [1, 2],
                        p_max = [5.0, missing], p_set = [missing, 1.0]))
        edge = (id = [1, 2], component = ["Switch", "Switch"], terminals = [[1, 2], [1, 2]],
                lock = ["FREE", missing], position = [0, missing], s_max = [2.0, missing])

        data = parse_tables(; base..., edge)
        sw   = edges(network(data))

        @test sw[1] isa Switch
        @test sw[1].lock === FREE && sw[1].position == 0 && sw[1].s_max == 2.0
        @test sw[2].lock === LOCKED && sw[2].position == 1          # blank is the default
        @test haskey(component_types(), "Switch")

        # and says what it takes where it cannot
        err = try
            parse_tables(; base..., edge = (id = [1], component = ["Switch"],
                                            terminals = [[1, 2]], lock = ["STUCK"]))
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("FREE", err.msg) && occursin("LOCKED", err.msg)
        @test_throws ArgumentError parse_tables(; base..., edge = (id = [1], component = ["Switch"],
                                                                    terminals = [[1, 2, 3]]))

        # a position that varies arrives as a profile
        dim  = Dimension(:time => 3)
        prof = (family = fill("edge", 3), id = fill(1, 3), field = fill("position", 3),
                nw = 1:3, value = [1, 0, 1])
        data = parse_tables(; base..., dim, profile = prof,
                            edge = (id = [1], component = ["Switch"], terminals = [[1, 2]]))
        @test edges(network(data))[1].position isa NetworkVector
        @test !same_structure(data, 1, 2)
    end

end

# What a switch held at its position does to a model: the same as the nodes it
# joins being one node, or as the edge not being there, and no more than that to a
# loop of them. In both formulations.

@testset "switch, held" begin

    br(id, i, j; kw...)   = Branch(; id, terminals = [i, j], r = 0.0, x = 0.1, kw...)
    sw(id, i, j; kw...)   = Switch(; id, terminals = [i, j], kw...)
    gen(id, i; kw...)     = Generator(; id, node = i, p_max = 5.0, kw...)
    load(id, i; pd = 1.0) = FixedLoad(; id, node = i, p_set = pd)

    "a network of `n` nodes, the first of which is the reference"
    function toy(edges, units; n = 3)
        I = Dict{Int,AbstractNode}(i => Node(; id = i, type = i == 1 ? REF : PQ) for i in 1:n)
        E = Dict{Int,AbstractEdge}(e.id => e for e in edges)
        U = Dict{Int,AbstractUnit}(u.id => u for u in units)

        return NetworkData(Network(I, E, U))
    end

    "the active power into the first terminal of edge `e`"
    flow(result, e) = nw_solution(result)["edge"]["$e"]["terminal"]["1"]["p_term"]

    "the same component with some of its fields replaced"
    function rebuilt(c; kw...)
        fields = Dict{Symbol,Any}(f => getfield(c, f) for f in fieldnames(typeof(c)))
        merge!(fields, Dict{Symbol,Any}(kw))

        return typeof(c)(; fields...)
    end

    highs(solver) = JuMP.optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false,
                                                   "solver" => solver)
    solvers = (simplex = highs("simplex"), ipm = highs("ipm"), ipopt = OPTIMIZER)

    @testset "a closed switch is its two nodes as one, an open one is no edge" begin
        data = quiet(() -> parse_file(case("case14")))
        net  = network(data)
        e14  = only(e for (e, c) in edges(net) if sort(terminals(c)) == [13, 14])
        keep = filter(!=(e14), collect(keys(net.edge)))
        make(E, I = net.node, U = net.unit) =
            NetworkData(Network(I, Dict{Int,AbstractEdge}(E), U); s_base_mva = s_base_mva(data))

        closed  = make(merge(net.edge, Dict(e14 => sw(e14, 13, 14))))
        opened  = make(merge(net.edge, Dict(e14 => sw(e14, 13, 14; position = 0))))
        removed = make(Dict(e => net.edge[e] for e in keep))
        merged  = make(
            Dict(e => rebuilt(net.edge[e]; terminals = [t == 14 ? 13 : t for t in terminals(net.edge[e])])
                 for e in keep),
            Dict(i => nd for (i, nd) in net.node if i != 14),
            Dict(u => (c.node == 14 ? rebuilt(c; node = 13) : c) for (u, c) in net.unit))

        for F in (LPFFormulation, IVRFormulation),
            solve in (d -> solve_opf(d, F, OPTIMIZER), d -> solve_lf(d, F, OPTIMIZER))

            ref = quiet(() -> solve(merged))
            r   = quiet(() -> solve(closed))
            @test r["termination_status"] == JuMP.LOCALLY_SOLVED
            @test r["objective"] ≈ ref["objective"] rtol = 1e-6
            @test all(isapprox(flow(r, e), flow(ref, e); atol = 1e-5) for e in keep)

            ref = quiet(() -> solve(removed))
            r   = quiet(() -> solve(opened))
            @test r["objective"] ≈ ref["objective"] rtol = 1e-6
            @test all(isapprox(flow(r, e), flow(ref, e); atol = 1e-5) for e in keep)
            @test abs(flow(r, e14)) < 1e-7
        end
    end

    @testset "two switches in parallel share the flow, in every solver" begin
        data = toy([br(1, 1, 2), sw(2, 2, 3), sw(3, 2, 3)], [gen(1, 1), load(2, 3)])

        for (name, solver) in pairs(solvers)
            r = solve_opf(data, LPFFormulation, solver)
            @test r["termination_status"] in (JuMP.OPTIMAL, JuMP.LOCALLY_SOLVED)
            @test flow(r, 1) ≈ 1.0 atol = 1e-6
            @test flow(r, 2) ≈ 0.5 atol = 1e-6
            @test flow(r, 3) ≈ 0.5 atol = 1e-6
        end

        # and in the current-based formulation, where the loop row is on each current
        r = quiet(() -> solve_opf(data, IVRFormulation, OPTIMIZER))
        @test r["termination_status"] == JuMP.LOCALLY_SOLVED
        @test flow(r, 2) ≈ 0.5 atol = 1e-5
        @test flow(r, 3) ≈ 0.5 atol = 1e-5
        current(e, part) = nw_solution(r)["edge"]["$e"]["terminal"]["1"][part]
        @test current(2, "i_term_real") ≈ current(3, "i_term_real") atol = 1e-6
        @test current(2, "i_term_imag") ≈ current(3, "i_term_imag") atol = 1e-6

        # one angle equality for the pair, and a loop row for the other switch
        nm   = instantiate_model(data, OptimalPowerFlowProblem, LPFFormulation)
        rows = Set((key, id) for (_, key, id) in keys(registered_constraints(nm))
                   if key in (:cstr_sw_angle, :cstr_sw_loop, :cstr_sw_open))
        @test rows == Set([(:cstr_sw_angle, 2), (:cstr_sw_loop, 3)])

        # the same in current, a real row and an imaginary one for each
        nm   = instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation)
        rows = Set((key, id) for (_, key, id) in keys(registered_constraints(nm))
                   if key in (:cstr_sw_voltage, :cstr_sw_loop, :cstr_sw_open))
        @test rows == Set([(:cstr_sw_voltage, (2, :real)), (:cstr_sw_voltage, (2, :imag)),
                           (:cstr_sw_loop, (3, :real)), (:cstr_sw_loop, (3, :imag))])
    end

    @testset "three switches in a triangle split the flow by the length of the way" begin
        data = toy([sw(1, 1, 2), sw(2, 2, 3), sw(3, 1, 3)], [gen(1, 1), load(2, 3)])

        for (name, solver) in pairs(solvers)
            r = solve_opf(data, LPFFormulation, solver)
            @test flow(r, 3) ≈ 2 / 3 atol = 1e-6            # the way that is one switch long
            @test flow(r, 1) ≈ 1 / 3 atol = 1e-6            # the way that is two long
            @test flow(r, 2) ≈ 1 / 3 atol = 1e-6
        end

        # a switch that runs from its second terminal to its first is the same loop
        data = toy([sw(1, 1, 2), sw(2, 3, 2), sw(3, 1, 3)], [gen(1, 1), load(2, 3)])
        for F in (LPFFormulation, IVRFormulation)
            r = quiet(() -> solve_opf(data, F, OPTIMIZER))
            @test flow(r, 3) ≈ 2 / 3 atol = 1e-5
            @test flow(r, 1) ≈ 1 / 3 atol = 1e-5
            @test flow(r, 2) ≈ -1 / 3 atol = 1e-5
        end
    end

    @testset "an open switch writes no angle row, and a closed one no flow row" begin
        data = toy([br(1, 1, 2), sw(2, 2, 3; position = 0)], [gen(1, 1), load(2, 2)])

        for (F, equal) in ((LPFFormulation, :cstr_sw_angle), (IVRFormulation, :cstr_sw_voltage))
            nm    = instantiate_model(data, OptimalPowerFlowProblem, F)
            keys_ = Set(key for (_, key, _) in keys(registered_constraints(nm)))

            @test :cstr_sw_open in keys_ && :cstr_sw_flow in keys_
            @test equal ∉ keys_ && :cstr_sw_loop ∉ keys_
        end
    end

    @testset "the rating of a closed switch holds in a dispatch problem, not in a power flow" begin
        cheap, dear = [0.0, 1.0], [0.0, 100.0]
        units = [gen(1, 1; c = cheap), gen(2, 2; c = dear, p_set = 1.0), load(3, 2; pd = 2.0)]
        net(rate; position = 1) = toy([sw(1, 1, 2; s_max = rate, position)], units; n = 2)

        for F in (LPFFormulation, IVRFormulation)
            free  = quiet(() -> solve_opf(net(Inf), F, OPTIMIZER))
            tight = quiet(() -> solve_opf(net(0.5), F, OPTIMIZER))
            @test flow(free, 1) ≈ 2.0 atol = 1e-5
            @test flow(tight, 1) ≈ 0.5 atol = 1e-5              # the dear one makes up the rest
            @test nw_solution(tight)["unit"]["2"]["p_gen"] ≈ 1.5 atol = 1e-5

            # a power flow chooses nothing and has no rating, as for a branch
            pf = quiet(() -> solve_lf(net(0.5), F, OPTIMIZER))
            @test flow(pf, 1) ≈ 1.0 atol = 1e-5

            # open, there is nothing to limit
            r = quiet(() -> solve_opf(net(0.5; position = 0), F, OPTIMIZER))
            @test abs(flow(r, 1)) < 1e-7
            @test nw_solution(r)["unit"]["2"]["p_gen"] ≈ 2.0 atol = 1e-5
        end
    end

    @testset "a rolling horizon over a position that changes is every hour on its own" begin
        dim = Dimension(:time => 6)
        I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2))
        E = Dict{Int,AbstractEdge}(
            1 => sw(1, 1, 2; position = nw_vector(dim, [1, 1, 1, 0, 0, 0])))
        U = Dict{Int,AbstractUnit}(1 => gen(1, 1; c = [0.0, 10.0]),
                                   2 => gen(2, 2; c = [0.0, 50.0]),
                                   3 => load(3, 2))
        data = NetworkData(Network(I, E, U; dim))

        @test same_structure(data, 1, 2) && same_structure(data, 5, 6)
        @test !same_structure(data, 3, 4)

        roll(F; reuse) = quiet(() -> solve_rolling_horizon(data, OptimalPowerFlowProblem,
                                                           F, OPTIMIZER;
                                                           horizon = 2, step = 1, reuse))

        for F in (LPFFormulation, IVRFormulation)
            whole  = quiet(() -> solve_opf(data, F, OPTIMIZER))
            built  = roll(F; reuse = false)
            reused = roll(F; reuse = true)

            for result in (built, reused)
                @test result["termination_status"] == JuMP.LOCALLY_SOLVED
                @test result["objective"] ≈ whole["objective"] rtol = 1e-6
                @test [nw_solution(result, n)["unit"]["2"]["p_gen"] for n in 1:6] ≈
                      [0.0, 0.0, 0.0, 1.0, 1.0, 1.0] atol = 1e-5
            end

            # one model served the windows that had the same shape, and no more
            @test 1 < reused["horizon"]["built"] < built["horizon"]["built"]
        end
    end

    @testset "a power flow holds a free switch where the data has it" begin
        data = toy([br(1, 1, 2), sw(2, 2, 3; lock = FREE, s_max = 5.0), br(3, 1, 3)],
                   [gen(1, 1), load(2, 3)])

        for F in (LPFFormulation, IVRFormulation)
            r = quiet(() -> solve_lf(data, F, OPTIMIZER))
            @test r["termination_status"] == JuMP.LOCALLY_SOLVED

            nm = instantiate_model(data, LoadFlowProblem, F)
            @test isempty(get(_HPM.var(nm), :z_sw, Dict()))          # no decision to make
        end
    end

end

# What a free switch does to a dispatch problem: the position is a decision, and
# the model that decides it is the first mixed-integer one in the package.

@testset "switch, free" begin

    br(id, i, j; kw...)   = Branch(; id, terminals = [i, j], r = 0.0, x = 0.1, kw...)
    sw(id, i, j; kw...)   = Switch(; id, terminals = [i, j], kw...)
    gen(id, i; kw...)     = Generator(; id, node = i, p_max = 5.0, kw...)
    load(id, i; pd = 1.0) = FixedLoad(; id, node = i, p_set = pd)

    "the active power into the first terminal of edge `e`"
    flow(result, e) = nw_solution(result)["edge"]["$e"]["terminal"]["1"]["p_term"]

    exact = JuMP.optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false,
                                           "mip_rel_gap" => 0.0, "mip_abs_gap" => 0.0)

    # A loop 1 - 2 - 3 - 1 with the cheap generator at 1, the dear one at 3 and the
    # load at 2, an edge of each kind in it, and three switches. How much the cheap
    # generator can send depends on which of them are closed, and the best setting
    # is not the one with all of them closed.
    "the loop, its three switches locked or free at `positions`, over `dim` if given"
    function loop(locks, positions; dim = nothing, pd = 1.8)
        I = Dict{Int,AbstractNode}(i => Node(; id = i, type = i == 1 ? REF : PQ) for i in 1:3)
        E = Dict{Int,AbstractEdge}(
            1 => br(1, 1, 2; s_max = 1.0),
            2 => br(2, 3, 2; s_max = 1.5),
            3 => sw(3, 1, 3; lock = locks[1], position = positions[1], s_max = 0.6),
            4 => sw(4, 1, 2; lock = locks[2], position = positions[2], s_max = 0.8),
            5 => sw(5, 2, 3; lock = locks[3], position = positions[3], s_max = 5.0))
        U = Dict{Int,AbstractUnit}(1 => gen(1, 1; c = [0.0, 1.0]),
                                   2 => gen(2, 3; c = [0.0, 10.0]),
                                   3 => load(3, 2; pd))

        return NetworkData(dim === nothing ? Network(I, E, U) : Network(I, E, U; dim))
    end

    locked(positions) = loop((LOCKED, LOCKED, LOCKED), positions)
    free(positions = (1, 1, 1); kw...) = loop((FREE, FREE, FREE), positions; kw...)

    @testset "the optimum is the best of every way of setting the switches" begin
        tries = [(positions, quiet(() -> solve_opf(locked(positions), LPFFormulation, exact)))
                 for positions in Iterators.product((0, 1), (0, 1), (0, 1))]
        solved = [(p, r["objective"]) for (p, r) in tries
                  if r["termination_status"] == JuMP.OPTIMAL]

        # the choice matters, and one setting is not feasible at all
        @test length(solved) == 7
        @test maximum(last, solved) - minimum(last, solved) > 5.0
        best = minimum(last, solved)

        nm = instantiate_model(free(), OptimalPowerFlowProblem, LPFFormulation)
        optimize_model!(nm, exact)
        @test JuMP.termination_status(nm.model) == JuMP.OPTIMAL
        @test JuMP.objective_value(nm.model) ≈ best atol = 1e-6

        # it closes the one across and opens the other two
        z = [round(Int, JuMP.value(_HPM.var(nm, :z_sw, e))) for e in 3:5]
        @test z == [1, 0, 0]
        @test only(p for (p, o) in solved if o ≈ best) == (1, 0, 0)

        # whatever the position it starts from
        for start in ((0, 0, 0), (1, 1, 1), (0, 1, 0))
            r = quiet(() -> solve_opf(free(start), LPFFormulation, exact))
            @test r["objective"] ≈ best atol = 1e-6
        end
    end

    @testset "a free switch is a binary variable that starts where the data has it" begin
        nm = instantiate_model(free((1, 0, 1)), OptimalPowerFlowProblem, LPFFormulation)
        zs = [_HPM.var(nm, :z_sw, e) for e in 3:5]

        @test all(JuMP.is_binary, zs)
        @test JuMP.start_value.(zs) == [1.0, 0.0, 1.0]

        # for each switch the flow row, the angle range twice and the flow range twice
        keys_ = [(key, id) for (_, key, id) in keys(registered_constraints(nm))]
        @test count(==(:cstr_sw_flow), first.(keys_)) == 3
        @test count(==(:cstr_sw_angle_range), first.(keys_)) == 6
        @test count(==(:cstr_sw_flow_range), first.(keys_)) == 6

        # and the one loop they make between them, which holds when all three are closed
        @test count(==(:cstr_sw_cycle), first.(keys_)) == 2

        # a locked one has none of it
        nm = instantiate_model(locked((1, 1, 1)), OptimalPowerFlowProblem, LPFFormulation)
        @test isempty(_HPM.var(nm)[:z_sw])
        @test !any(JuMP.is_binary, JuMP.all_variables(nm.model))
    end

    @testset "a model with a free switch has no prices, one without has" begin
        mixed = instantiate_model(free(), OptimalPowerFlowProblem, LPFFormulation)
        optimize_model!(mixed, exact)
        @test !JuMP.has_duals(mixed.model)
        @test all(active_nodal_price(mixed, i) === nothing for i in 1:3)
        @test build_solution(mixed)["dual_status"] == JuMP.NO_SOLUTION

        held = instantiate_model(locked((1, 0, 0)), OptimalPowerFlowProblem, LPFFormulation)
        optimize_model!(held, exact)
        @test JuMP.has_duals(held.model)
        @test all(active_nodal_price(held, i) isa Float64 for i in 1:3)
    end

    @testset "a free switch needs a rating, and in current a positive lower voltage limit" begin
        data(; vmin = 0.9, rate = Inf) = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_min = vmin), 2 => Node(; id = 2, v_magn_min = vmin)),
            Dict{Int,AbstractEdge}(1 => br(1, 1, 2), 2 => sw(2, 1, 2; lock = FREE, s_max = rate)),
            Dict{Int,AbstractUnit}(1 => gen(1, 1), 2 => load(2, 2))))

        for F in (LPFFormulation, IVRFormulation)
            err = try instantiate_model(data(), OptimalPowerFlowProblem, F) catch e e end
            @test err isa ArgumentError
            @test occursin("switch 2", err.msg) && occursin("s_max", err.msg)

            # a power flow opens nothing, so it asks for none
            @test instantiate_model(data(), LoadFlowProblem, F) isa NetworkModel
        end

        # the bound on a current is the rating over the lowest voltage there may be
        err = try
            instantiate_model(data(; rate = 2.0, vmin = 0.0), OptimalPowerFlowProblem, IVRFormulation)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("v_magn_min", err.msg)
        @test instantiate_model(data(; rate = 2.0, vmin = 0.0), OptimalPowerFlowProblem,
                                LPFFormulation) isa NetworkModel
    end

    @testset "a rolling horizon on one model keeps the position binary" begin
        dim  = Dimension(:time => 4)
        data = free((1, 1, 1); dim, pd = nw_vector(dim, [1.8, 0.5, 1.8, 1.5]))

        roll(; reuse) = quiet(() -> solve_rolling_horizon(data, OptimalPowerFlowProblem,
                                                          LPFFormulation, exact;
                                                          horizon = 2, step = 1, reuse))
        whole  = quiet(() -> solve_opf(data, LPFFormulation, exact))
        built  = roll(reuse = false)
        reused = roll(reuse = true)

        for result in (built, reused)
            @test result["termination_status"] == JuMP.OPTIMAL
            @test result["objective"] ≈ whole["objective"] atol = 1e-4      # the integrality tolerance
        end
        @test reused["horizon"]["built"] < built["horizon"]["built"]
    end

    @testset "in current a free switch is nine rows and a nonconvex one" begin
        nm    = instantiate_model(free((1, 0, 1)), OptimalPowerFlowProblem, IVRFormulation)
        keys_ = first.([(key, id) for (_, key, id) in keys(registered_constraints(nm))])
        zs    = [_HPM.var(nm, :z_sw, e) for e in 3:5]

        @test all(JuMP.is_binary, zs)
        @test JuMP.start_value.(zs) == [1.0, 0.0, 1.0]

        # for each switch two flow rows, four on the voltage, four on the current, one rating
        @test count(==(:cstr_sw_flow), keys_) == 6
        @test count(==(:cstr_sw_voltage_range), keys_) == 12
        @test count(==(:cstr_sw_current_range), keys_) == 12
        @test count(==(:cstr_sw_rating), keys_) == 3
        @test count(==(:cstr_sw_cycle), keys_) == 4          # the loop, on each current twice

        nm = instantiate_model(locked((1, 1, 1)), OptimalPowerFlowProblem, IVRFormulation)
        @test isempty(_HPM.var(nm)[:z_sw])
        @test !any(JuMP.is_binary, JuMP.all_variables(nm.model))
    end

    @testset "a free switch fixed at a position is the same model as a locked one" begin
        for F in (LPFFormulation, IVRFormulation),
            positions in Iterators.product((0, 1), (0, 1), (0, 1))

            nm = instantiate_model(free(), OptimalPowerFlowProblem, F)
            JuMP.relax_integrality(nm.model)
            for (e, z) in zip(3:5, positions)
                JuMP.fix(_HPM.var(nm, :z_sw, e), z; force = true)
            end
            relaxed = quiet(() -> optimize_model!(nm, OPTIMIZER))
            held    = quiet(() -> solve_opf(locked(positions), F, OPTIMIZER))

            if held["termination_status"] != JuMP.LOCALLY_SOLVED
                # the one setting that cannot be fed
                @test relaxed["termination_status"] != JuMP.LOCALLY_SOLVED
            else
                # three closed switches round a loop included: the free model has the
                # equation of that loop as well, when the switches are closed
                @test relaxed["termination_status"] == JuMP.LOCALLY_SOLVED
                @test relaxed["objective"] ≈ held["objective"] rtol = 1e-6
                @test all(isapprox(flow(relaxed, e), flow(held, e); atol = 1e-5) for e in 1:5)
            end
        end
    end

    @testset "a nonconvex mixed-integer solver chooses the position in current" begin
        juniper = JuMP.optimizer_with_attributes(
            Juniper.Optimizer, "log_levels" => Symbol[],
            "nl_solver" => JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0,
                                                           "sb" => "yes"))

        # one switch free, the other two held open
        data = loop((FREE, LOCKED, LOCKED), (1, 0, 0))
        nm   = instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation)
        quiet(() -> optimize_model!(nm, juniper))

        held = [quiet(() -> solve_opf(loop((LOCKED, LOCKED, LOCKED), (z, 0, 0)),
                                      IVRFormulation, OPTIMIZER)) for z in (0, 1)]
        best = minimum(r["objective"] for r in held
                       if r["termination_status"] == JuMP.LOCALLY_SOLVED)

        @test JuMP.termination_status(nm.model) in (JuMP.OPTIMAL, JuMP.LOCALLY_SOLVED)
        @test JuMP.objective_value(nm.model) ≈ best rtol = 1e-5
        @test round(Int, JuMP.value(_HPM.var(nm, :z_sw, 3))) == 1
        @test maximum(r["objective"] for r in held) > best + 1.0       # and it was a choice

        # a mixed-integer program has no prices in this formulation either
        @test !JuMP.has_duals(nm.model)
        @test all(active_nodal_price(nm, i) === nothing for i in 1:3)
    end

    @testset "a loop that a free switch can close has a row that holds when it is closed" begin
        # a closed switch rated 0.6 beside a free one: a load of 1.0 needs both, and they share it
        parallel(; rate = 0.6) = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2)),
            Dict{Int,AbstractEdge}(1 => sw(1, 1, 2; s_max = rate),
                                   2 => sw(2, 1, 2; lock = FREE, s_max = 5.0)),
            Dict{Int,AbstractUnit}(1 => gen(1, 1), 2 => load(2, 2))))

        r = quiet(() -> solve_opf(parallel(), LPFFormulation, exact))
        @test r["termination_status"] == JuMP.OPTIMAL
        @test flow(r, 1) ≈ 0.5 atol = 1e-6
        @test flow(r, 2) ≈ 0.5 atol = 1e-6

        # and in current, with the position fixed at closed
        nm = instantiate_model(parallel(), OptimalPowerFlowProblem, IVRFormulation)
        JuMP.relax_integrality(nm.model)
        JuMP.fix(_HPM.var(nm, :z_sw, 2), 1; force = true)
        r = quiet(() -> optimize_model!(nm, OPTIMIZER))
        @test r["termination_status"] == JuMP.LOCALLY_SOLVED
        @test flow(r, 1) ≈ 0.5 atol = 1e-5
        @test flow(r, 2) ≈ 0.5 atol = 1e-5

        # a loop that a locked switch has opened is none
        nm    = instantiate_model(loop((FREE, FREE, LOCKED), (1, 1, 0)),
                                  OptimalPowerFlowProblem, LPFFormulation)
        keys_ = first.([(key, id) for (_, key, id) in keys(registered_constraints(nm))])
        @test :cstr_sw_cycle ∉ keys_

        # a switch of a loop that one can close has to have a finite rating, as the free one has
        err = try
            instantiate_model(parallel(; rate = Inf), OptimalPowerFlowProblem, LPFFormulation)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("switch 1", err.msg) && occursin("s_max", err.msg)

        # a power flow closes nothing, so it asks for nothing
        @test instantiate_model(parallel(; rate = Inf), LoadFlowProblem, LPFFormulation) isa NetworkModel
    end

    @testset "every loop that a free switch can close is found once, and not too many" begin
        everywhere(n; kw...) = NetworkData(Network(
            Dict{Int,AbstractNode}(i => Node(; id = i, type = i == 1 ? REF : PQ) for i in 1:n),
            Dict{Int,AbstractEdge}(k => sw(k, i, j; lock = FREE, s_max = 1.0, kw...)
                                   for (k, (i, j)) in enumerate((i, j) for i in 1:n for j in i+1:n)),
            Dict{Int,AbstractUnit}(1 => gen(1, 1), 2 => load(2, n))))
        loops(data) = _HPM._free_switch_cycles(
            instantiate_model(data, OptimalPowerFlowProblem, LPFFormulation; build = false); nw = 1)

        # the simple cycles of a complete graph on 3, 4, 5 and 6 nodes
        @test [length(loops(everywhere(n))) for n in 3:6] == [1, 7, 37, 197]

        # no loop is the same set of switches twice
        @test allunique(Tuple(sort([e for (e, _) in cycle])) for cycle in loops(everywhere(5)))

        # parallel switches are loops of two, and three of them are three
        triple = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2)),
            Dict{Int,AbstractEdge}(k => sw(k, 1, 2; lock = FREE, s_max = 1.0) for k in 1:3),
            Dict{Int,AbstractUnit}(1 => gen(1, 1), 2 => load(2, 2))))
        @test length(loops(triple)) == 3

        # one that goes round the other way has the signs to show it
        data = NetworkData(Network(
            Dict{Int,AbstractNode}(i => Node(; id = i, type = i == 1 ? REF : PQ) for i in 1:3),
            Dict{Int,AbstractEdge}(1 => sw(1, 1, 2; lock = FREE, s_max = 1.0),
                                   2 => sw(2, 3, 2; lock = FREE, s_max = 1.0),
                                   3 => sw(3, 1, 3; lock = FREE, s_max = 1.0)),
            Dict{Int,AbstractUnit}(1 => gen(1, 1), 2 => load(2, 3))))
        cycle = only(loops(data))
        @test sort([e for (e, _) in cycle]) == [1, 2, 3]
        @test sum(σ for (e, σ) in cycle if e == 1) + sum(σ for (e, σ) in cycle if e == 2) == 0

        # seven nodes make 1,172, which is more than a model is written with
        err = try
            instantiate_model(everywhere(7), OptimalPowerFlowProblem, LPFFormulation;
                              islanding = :allow)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("1000 loops", err.msg)
    end

    @testset "a free switch is a measure that can be preventive or corrective" begin
        # in the first state the load can only come over the closed switch, in the
        # second the closed switch cannot take it and the branch, open, can
        dim   = Dimension(:contingency => 2)
        state(a, b) = nw_vector(dim, (n, c) -> n == 1 ? a : b)
        data  = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2)),
            Dict{Int,AbstractEdge}(
                1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1,
                            v_angl_min = -0.05, v_angl_max = 0.05),
                2 => sw(2, 1, 2; lock = FREE, s_max = state(5.0, 0.2))),
            Dict{Int,AbstractUnit}(
                1 => gen(1, 1; p_set = state(1.0, 0.4), c = [0.0, 10.0]),
                2 => gen(2, 2; p_set = 0.0, c = [0.0, 100.0]),
                3 => load(3, 2; pd = state(1.0, 0.4))); dim))

        @test _HPM.redispatch_controls(instantiate_model(data, RedispatchProblem, LPFFormulation;
                                                         build = false), Switch) == (:z_sw,)

        corrective = quiet(() -> solve_rd(data, LPFFormulation, exact;
                                          redispatch = Redispatch(; control = :corrective)))
        preventive = quiet(() -> solve_rd(data, LPFFormulation, exact))

        position(r, n) = nw_solution(r, n)["edge"]["2"]["position"]
        @test corrective["termination_status"] == JuMP.OPTIMAL
        @test preventive["termination_status"] == JuMP.OPTIMAL

        # after the outage it is closed in the one state and open in the other, at no cost
        @test [position(corrective, n) for n in 1:2] == [1, 0]
        @test corrective["objective"] ≈ 0.0 atol = 1e-6

        # decided beforehand it has to serve both, and one of them pays for it
        @test position(preventive, 1) == position(preventive, 2)
        @test preventive["objective"] > corrective["objective"] + 1e-3

        # the tie is a row for the free switch under a preventive setup and none under a corrective one
        ties(nm) = [id for (_, key, id) in keys(registered_constraints(nm)) if key == :cstr_rd_control]
        @test (:edge, 2, :z_sw) in ties(instantiate_model(data, RedispatchProblem, LPFFormulation))
        @test (:edge, 2, :z_sw) ∉ ties(instantiate_model(data, RedispatchProblem, LPFFormulation;
            ext = Dict{Symbol,Any}(:redispatch => Redispatch(; control = :corrective))))

        # a locked switch has nothing to tie
        locked_data = NetworkData(Network(
            Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF), 2 => Node(; id = 2)),
            Dict{Int,AbstractEdge}(1 => br(1, 1, 2), 2 => sw(2, 1, 2)),
            Dict{Int,AbstractUnit}(1 => gen(1, 1), 2 => load(2, 2)); dim))
        @test all(first(id) == :unit
                  for id in ties(instantiate_model(locked_data, RedispatchProblem, LPFFormulation)))
    end

    @testset "the solution says where a switch is, and how it was allowed to be" begin
        r = quiet(() -> solve_opf(free(), LPFFormulation, exact))
        @test [nw_solution(r)["edge"]["$e"]["position"] for e in 3:5] == [1, 0, 0]
        @test all(nw_solution(r)["edge"]["$e"]["lock"] == "FREE" for e in 3:5)

        r = quiet(() -> solve_opf(locked((1, 0, 0)), LPFFormulation, exact))
        @test [nw_solution(r)["edge"]["$e"]["position"] for e in 3:5] == [1, 0, 0]
        @test all(nw_solution(r)["edge"]["$e"]["lock"] == "LOCKED" for e in 3:5)

        # a power flow holds a free switch where the data has it, and says it was free
        r = quiet(() -> solve_lf(free((0, 1, 0)), LPFFormulation, OPTIMIZER))
        @test [nw_solution(r)["edge"]["$e"]["position"] for e in 3:5] == [0, 1, 0]
        @test nw_solution(r)["edge"]["4"]["lock"] == "FREE"

        # and the tables carry both, for the switches only
        tables = solution_tables(free(), quiet(() -> solve_opf(free(), LPFFormulation, exact)))
        rows   = findall(==("Switch"), tables.edge.type)
        @test Set(tables.edge.position[rows]) == Set([0, 1])
        @test all(tables.edge.lock[rows] .== "FREE")
        @test all(ismissing, tables.edge.position[findall(==("Branch"), tables.edge.type)])
    end

end
