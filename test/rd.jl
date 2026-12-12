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
################################################################################

# Every network below is built so that the answer can be worked out by hand. The
# linearized formulation is lossless, so what leaves a generator arrives at the
# load and the redispatch volumes are exact rather than approximate.

"a two-node radial network whose single branch cannot carry the market dispatch"
function radial_network(; dim::Dimension = Dimension(), rate::Float64 = 0.5,
                          pd = 1.0, pg_market = 1.0,
                          extra::Dict{Int,AbstractUnit} = Dict{Int,AbstractUnit}())
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = rate))
    U = Dict{Int,AbstractUnit}(
        # the cheap generator the market ran up, far from the load
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = pg_market, c = [0.0, 10.0]),
        # the expensive one behind the constraint
        2 => Generator(; id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 2, p_set = pd, q_set = 0.0))
    merge!(U, extra)

    return NetworkData(Network(I, E, U; dim); name = "radial", s_base_mva = 100.0)
end

"""
A three-node meshed network: a tight direct corridor `1–3` in parallel with a
path `1–2–3` carrying a phase shifter, which can steer flow off the corridor at
no cost. Edge 3 is what a contingency takes out. With `star`, the phase shifter has
a third winding that ends on a node of its own, so it is the same device with an
extra terminal. `tap` is what else the shifter is given, a way to make it step.
"""
function meshed_network(; dim::Dimension = Dimension(), rate::Float64 = 0.5,
                          shift::Bool = true, out = (), star::Bool = false, tap = (;))
    ps_limit = shift ? 0.3 : 0.0
    status   = isempty(out) ? true : nw_vector(dim, (n, c) -> n ∉ out)

    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2), 3 => Node(; id = 3))
    shifter = star ?
        Transformer(; id = 2, terminals = [1, 2, 4], r = 0.0, x = [0.05, 0.05, 0.1],
                    pst = [true, false, false],
                    t_angl_min = [-ps_limit, 0.0, 0.0], t_angl_max = [ps_limit, 0.0, 0.0], tap...) :
        Transformer(; id = 2, terminals = [1, 2], r = 0.0, x = 0.1, pst = true,
                    t_angl_min = -ps_limit, t_angl_max = ps_limit, tap...)
    star && (I[4] = Node(; id = 4))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 3], r = 0.0, x = 0.1, s_max = rate),
        2 => shifter,
        3 => Branch(; id = 3, terminals = [2, 3], r = 0.0, x = 0.1, status = status))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 1.0, c = [0.0, 10.0]),
        2 => Generator(; id = 2, node = 3, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 3, p_set = 1.0, q_set = 0.0))

    return NetworkData(Network(I, E, U; dim); name = "meshed", s_base_mva = 100.0)
end

"""
Three parallel branches of 0.4 into a load of 1.0 that a generator of the market serves from the
other end, a dear generator at the load, and `behind` at the load as unit 4, over one step and
three contingencies: none, branch 3 out, branches 2 and 3 out. A state needs 0, 0.2 and 0.6 of
relief, which what comes down at the far end is paid 10 for and what comes up at the load 100.
"""
function parallel_network(behind::AbstractStorage; dim::Dimension = Dimension(:time => 1, :contingency => 3))
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0), 2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.4),
        2 => Branch(; id = 2, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.4,
                    status = nw_vector(dim, (n, c) -> c.contingency != 3)),
        3 => Branch(; id = 3, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.4,
                    status = nw_vector(dim, (n, c) -> c.contingency == 1)))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0, p_set = 1.0, c = [0.0, 10.0]),
        2 => Generator(; id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0, p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 2, p_set = 1.0, q_set = 0.0),
        4 => behind)

    return NetworkData(Network(I, E, U; dim); name = "parallel", s_base_mva = 100.0)
end

"the tap of the phase shifter, edge 2, at network index `n`"
ps_tap(result, n = 1) = nw_solution(result, n)["edge"]["2"]["terminal"]["1"]["tap"]

"the redispatch volumes of every generator of a solution at network index `n`"
volumes(result, n = 1) = Dict(u => (nw_solution(result, n)["unit"]["$u"]["p_gen_up"],
                                    nw_solution(result, n)["unit"]["$u"]["p_gen_dn"])
                              for u in ("1", "2"))

@testset "redispatch" begin

    @testset "the problem is registered in both formulations" begin
        @test (RedispatchProblem, IVRFormulation) in implemented_models()
        @test (RedispatchProblem, LPFFormulation) in implemented_models()

        # and only in those two
        err = try
            instantiate_model(radial_network(), RedispatchProblem, ACPFormulation)
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("RedispatchProblem with IVRFormulation", err.msg)
    end

    @testset "the market dispatch is the setpoint the component carries" begin
        nm = instantiate_model(radial_network(), RedispatchProblem, LPFFormulation)

        # pg splits into the setpoint plus what was moved, and nothing else
        @test haskey(_HPM.var(nm), :p_gen_up)
        @test haskey(_HPM.var(nm), :p_gen_dn)
        @test haskey(_HPM.con(nm), :cstr_gen_redispatch)
        @test JuMP.lower_bound(_HPM.var(nm, :p_gen_up, 1)) == 0.0
        @test JuMP.lower_bound(_HPM.var(nm, :p_gen_dn, 1)) == 0.0

        # the headroom left in each direction bounds the volumes
        @test JuMP.upper_bound(_HPM.var(nm, :p_gen_up, 1)) ≈ 5.0 - 1.0   # p_max - pg
        @test JuMP.upper_bound(_HPM.var(nm, :p_gen_dn, 1)) ≈ 1.0 - 0.0   # pg - p_min
    end

    @testset "a feasible market dispatch is not redispatched" begin
        # the branch carries the dispatch, so there is nothing to relieve
        data   = radial_network(; rate = 2.0)
        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test result["objective"] ≈ 0.0 atol = 1e-5
        @test nw_solution(result)["unit"]["1"]["p_gen"] ≈ 1.0 atol = 1e-5
        @test nw_solution(result)["unit"]["1"]["p_gen_mkt"] ≈ 1.0
    end

    @testset "congestion is relieved at the price of the volumes moved" begin
        data   = radial_network(; rate = 0.5)
        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED

        # 0.5 has to come from behind the constraint instead of in front of it
        up, dn = volumes(result)["2"], volumes(result)["1"]
        @test up[1] ≈ 0.5 atol = 1e-6                 # generator 2 up by 0.5
        @test dn[2] ≈ 0.5 atol = 1e-6                 # generator 1 down by 0.5

        # priced at each generator's own marginal cost, the default
        @test result["objective"] ≈ 0.5 * 100.0 + 0.5 * 10.0 atol = 1e-5

        # and the branch is at its rating rather than beyond it
        @test abs(nw_solution(result)["edge"]["1"]["terminal"]["1"]["p_term"]) ≤ 0.5 + 1e-6

        # the volumes net out: the load did not change and the model is lossless
        @test sum(nw_solution(result)["unit"]["$u"]["p_gen_up"] -
                  nw_solution(result)["unit"]["$u"]["p_gen_dn"] for u in 1:2) ≈ 0.0 atol = 1e-6
    end

    @testset "an explicit price is used where it is given" begin
        # generator 2 bids 40 upward instead of the 100 its cost curve implies
        data = radial_network()
        net  = network(data)
        g    = units(net)[2]::Generator
        units(net)[2] = Generator(; id = g.id, node = g.node, p_set = g.p_set, p_max = g.p_max,
                                  q_min = g.q_min, q_max = g.q_max, c = g.c,
                                  c_up = 40.0, c_dn = 5.0)

        @test redispatch_price(units(net)[2]) == (40.0, 5.0)
        @test redispatch_price(units(net)[1]) == (10.0, 10.0)   # the cost curve stands in
        @test marginal_cost(units(net)[1], 0.0) ≈ 10.0

        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        @test result["objective"] ≈ 0.5 * 40.0 + 0.5 * 10.0 atol = 1e-5
    end

    @testset "only the monitored edges are watched" begin
        data = radial_network(; rate = 0.5)

        # watching nothing leaves the market dispatch alone
        none = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                    redispatch = Redispatch(; monitored = Int[])))
        @test none["objective"] ≈ 0.0 atol = 1e-5
        @test nw_solution(none)["unit"]["1"]["p_gen"] ≈ 1.0 atol = 1e-5

        # watching the one edge that is congested is the same as watching them all
        one = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                   redispatch = Redispatch(; monitored = [1])))
        all = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        @test one["objective"] ≈ all["objective"] atol = 1e-6

        nm = instantiate_model(data, RedispatchProblem, LPFFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => Redispatch(; monitored = Int[])))
        @test !is_monitored(nm, 1)
        @test isempty(monitored_edges(nm))
        rating, angle = _HPM.con(nm, :cstr_edge_limit)[1]
        @test rating === nothing          # the congestion limit is gone
        @test angle !== nothing           # the angle difference limit is not

        # an optimal power flow watches everything, whatever the setup says
        opf = instantiate_model(data, OptimalPowerFlowProblem, LPFFormulation;
                                ext = Dict{Symbol,Any}(:redispatch => Redispatch(; monitored = Int[])))
        @test is_monitored(opf, 1)
        @test monitored_edges(opf) == [1]
    end

    @testset "a phase shifter relieves congestion for free" begin
        # the flow splits two thirds over the direct corridor, which is rated 0.5
        with = quiet(() -> solve_rd(meshed_network(; shift = true),
                                    LPFFormulation, OPTIMIZER))
        @test with["termination_status"] == JuMP.LOCALLY_SOLVED
        @test with["objective"] ≈ 0.0 atol = 1e-5
        @test abs(nw_solution(with)["edge"]["1"]["terminal"]["1"]["p_term"]) ≤ 0.5 + 1e-6

        # the shifter moved, and it steered flow onto the parallel path. Which
        # angle it settled on is not determined: every setting that brings the
        # corridor under 0.5 costs the same nothing, so the solver returns one of
        # them, and `-0.05` — the setting that just clears the rating — is only
        # the mildest of those.
        @test ps_tap(with)["t_angl"] < -1e-3
        @test abs(nw_solution(with)["edge"]["3"]["terminal"]["1"]["p_term"]) > 0.5 - 1e-6

        # take the control away and the same congestion has to be paid for
        without = quiet(() -> solve_rd(meshed_network(; shift = false),
                                       LPFFormulation, OPTIMIZER))
        @test without["objective"] > 1.0
    end

    @testset "a phase shifter is a non-costly measure" begin
        # nothing is paid for moving it, so it settles on any angle that clears the
        # rating, and nothing asks it to stop at the mildest one
        result = quiet(() -> solve_rd(meshed_network(), LPFFormulation, OPTIMIZER))
        tap    = ps_tap(result)

        @test result["objective"] ≈ 0.0 atol = 1e-5
        @test -0.3 - 1e-6 <= tap["t_angl"] <= 0.3 + 1e-6

        # the setpoint the market had is reported next to the angle it moved to
        @test tap["t_angl_mkt"] == 0.0
        @test tap["t_magn_mkt"] == 1.0
        @test tap["t_magn"] == 1.0

        # the movement has no volumes of its own, since there is no price to pay
        # them on
        nm = instantiate_model(meshed_network(), RedispatchProblem, LPFFormulation)
        @test !haskey(_HPM.var(nm), :taup)
        @test !haskey(_HPM.var(nm), :tadn)
        @test !haskey(tap, "taup")

        # and the current based formulation takes the same shifter
        @test instantiate_model(meshed_network(), RedispatchProblem, IVRFormulation) isa
              NetworkModel
    end

    @testset "a storage unit is a measure over the time window" begin
        dim     = Dimension(:time => 2)
        battery = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25,
                          p_chg_max = 0.5, p_dch_max = 0.5,
                          η_chg = 1.0, η_dch = 1.0)
        data = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => battery))

        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED

        # the corridor caps generator 1 at 0.5 in both steps, so it comes down by
        # 1.0 over the window. Behind the constraint the battery gives the 0.25
        # it holds for free and the expensive generator supplies the other 0.75.
        #
        # Only the *net* volume of the battery is determined: both its prices are
        # zero, so nothing stops the solver from adding the same amount to the
        # upward and the downward volume, and it does.
        moved = sum(nw_solution(result, n)["unit"]["4"]["p_stor_up"] -
                    nw_solution(result, n)["unit"]["4"]["p_stor_dn"] for n in 1:2)
        @test moved ≈ 0.25 atol = 1e-5
        @test sum(nw_solution(result, n)["unit"]["2"]["p_gen_up"] for n in 1:2) ≈ 0.75 atol = 1e-5
        @test sum(nw_solution(result, n)["unit"]["1"]["p_gen_dn"] for n in 1:2) ≈ 1.0 atol = 1e-5
        @test result["objective"] ≈ 0.75 * 100.0 + 1.0 * 10.0 atol = 1e-4

        # the market schedule of a storage unit is its setpoint too
        @test nw_solution(result)["unit"]["4"]["p_stor_mkt"] == 0.0

        # price the battery above the generator and it stays where the market put it
        dear = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25,
                       p_chg_max = 0.5, p_dch_max = 0.5,
                       η_chg = 1.0, η_dch = 1.0,
                       c_up = 500.0, c_dn = 500.0)
        idle = quiet(() -> solve_rd(radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => dear)),
                                    LPFFormulation, OPTIMIZER))
        @test sum(nw_solution(idle, n)["unit"]["4"]["p_stor_up"] for n in 1:2) ≈ 0.0 atol = 1e-5
        @test idle["objective"] ≈ 1.0 * 100.0 + 1.0 * 10.0 atol = 1e-3
    end

    @testset "a unit lost in a contingency has no variables there and ends nothing" begin
        dim     = Dimension(:time => 2, :contingency => 2)
        battery = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.5, p_dch_max = 0.5,
                          η_chg = 1.0, η_dch = 1.0, terminal = Pin(0.3),
                          status = nw_vector(dim, (n, c) -> c.contingency == 1))
        data    = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => battery))
        lost    = nw_ids(data; contingency = 2)
        kept    = nw_ids(data; contingency = 1)

        # the energy of the lost unit is what it started with for the whole contingency
        nm = instantiate_model(data, OptimalPowerFlowProblem, LPFFormulation)
        @test all(energy_at(nm, 4, n) == 0.25 for n in lost)
        @test all(energy_at(nm, 4, n) isa JuMP.VariableRef for n in kept)

        # and it is asked nothing there, where the other contingency is asked for its pin; a
        # corrective unit, since a preventive one that is lost cannot serve what it does at the base case
        corrective = Redispatch(; control = :corrective)
        for result in (quiet(() -> solve_opf(data, LPFFormulation, OPTIMIZER)),
                       quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; redispatch = corrective)))
            @test result["termination_status"] == JuMP.LOCALLY_SOLVED
            @test all(!haskey(nw_solution(result, n)["unit"], "4") for n in lost)
            @test nw_solution(result, last(kept))["unit"]["4"]["e_stor"] ≈ 0.3 atol = 1e-5
        end
    end

    @testset "a preventive unit that is lost in a contingency is refused" begin
        dim     = Dimension(:time => 2, :contingency => 2)
        battery = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.5, p_dch_max = 0.5,
                          status = nw_vector(dim, (n, c) -> c.contingency == 1))
        stored  = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => battery))

        # preventive is the default, and a unit that is out of service where it cannot take the setting
        # is not a unit that constrains nothing
        err = try
            instantiate_model(stored, RedispatchProblem, LPFFormulation)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("unit 4", err.msg) && occursin("preventive", err.msg)
        @test occursin("`:contingency`", err.msg) && occursin("corrective", err.msg)
        @test_throws ArgumentError quiet(() -> solve_rd(stored, LPFFormulation, OPTIMIZER))

        # a generator is a measure too
        gen   = radial_network(; dim, extra = Dict{Int,AbstractUnit}(2 => Generator(;
                    id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0, p_set = 0.0,
                    c = [0.0, 100.0], status = nw_vector(dim, (n, c) -> c.contingency == 1))))
        err = try
            instantiate_model(gen, RedispatchProblem, LPFFormulation)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("unit 2", err.msg)

        # the way out is to say that it is corrective, for it or for everything
        for setup in (Redispatch(; exception = Dict((:unit, 4) => :corrective)),
                      Redispatch(; control = :corrective))
            @test instantiate_model(stored, RedispatchProblem, LPFFormulation;
                                    ext = Dict{Symbol,Any}(:redispatch => setup)) isa NetworkModel
        end

        # a unit that is out of service in the base case as well was never preventive there, and a
        # problem with no state of the world to be preventive about asks nothing
        away = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.5, p_dch_max = 0.5,
                       status = false)
        @test instantiate_model(radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => away)),
                                RedispatchProblem, LPFFormulation) isa NetworkModel
        @test instantiate_model(stored, OptimalPowerFlowProblem, LPFFormulation) isa NetworkModel
    end

    @testset "a preventive unit counts its cycles once, a corrective one in every contingency" begin
        dim     = Dimension(:time => 2, :contingency => 2)
        battery = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.5, p_dch_max = 0.5,
                          k_cycl_max = 0.4)
        data    = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => battery))
        rows(setup) = count(k -> k[2] === :cstr_stor_cycle,
                            keys(_HPM.registered_constraints(instantiate_model(
                                data, RedispatchProblem, LPFFormulation;
                                ext = Dict{Symbol,Any}(:redispatch => setup)))))

        # the rows of a held unit are the base case's, a row per step; a corrective unit has them in each state
        @test rows(Redispatch()) == 2
        @test rows(Redispatch(; control = :corrective)) == 4
    end

    @testset "a corrective storage unit may be held to a curative range" begin
        # a state needs 0, 0.2 and 0.6 of relief. A free unit of 0.5 behind the constraint gives what it
        # can in each, and what it gives comes off the generator at the far end whether it is needed or not:
        # no row, 10(0.2) + 10(0.6) + 100(0.1) = 18, over three equal states
        battery(; kw...) = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.5,
                                p_chg_max = 0.5, p_dch_max = 0.5, kw...)
        corrective(; kw...) = quiet(() -> solve_rd(parallel_network(battery(; kw...)), LPFFormulation, OPTIMIZER;
                                                   redispatch = Redispatch(; control = :corrective)))
        net(result) = [nw_solution(result, n)["unit"]["4"]["p_dch"] - nw_solution(result, n)["unit"]["4"]["p_chg"]
                       for n in 1:3]

        free = corrective()
        @test free["termination_status"] == JuMP.LOCALLY_SOLVED
        @test free["objective"] ≈ 6.0 atol = 1e-4
        @test net(free) ≈ [0.0, 0.2, 0.5] atol = 1e-5

        # a holding time of 2 h puts the net power in one band of 0.5 / 2 = 0.25, which the base case is in:
        # the unit gives 0.25 in the first two states, 10(0.25) + 10(0.25) + 160 = 21
        banded = corrective(h_cur = 2.0)
        @test banded["objective"] ≈ 7.0 atol = 1e-4
        @test net(banded) ≈ [0.25, 0.25, 0.5] atol = 1e-5

        # a band as wide as the states are apart is no band, and a larger capacity is a wider one: 0.8 / 2 = 0.4
        @test corrective(h_cur = 1.0)["objective"] ≈ 6.0 atol = 1e-4
        wide = corrective(e_max = 0.8, h_cur = 2.0)
        @test wide["objective"] ≈ 19 / 3 atol = 1e-4
        @test net(wide) ≈ [0.1, 0.2, 0.5] atol = 1e-5

        # the rows: a pair for every state the unit is in, and the width once, at the first of them
        rows(st; setup = Redispatch(; control = :corrective), data = parallel_network(st)) =
            Dict(key => count(k -> k[2] === key, keys(_HPM.registered_constraints(instantiate_model(
                     data, RedispatchProblem, LPFFormulation; ext = Dict{Symbol,Any}(:redispatch => setup)))))
                 for key in (:cstr_stor_range, :cstr_stor_range_limit))
        @test rows(battery(h_cur = 2.0)) == Dict(:cstr_stor_range => 6, :cstr_stor_range_limit => 1)

        # none for a unit with no holding time, for a preventive one, whose net power is the same in every
        # state, for a problem with one state, and for the states a unit is lost in
        @test rows(battery()) == Dict(:cstr_stor_range => 0, :cstr_stor_range_limit => 0)
        @test rows(battery(h_cur = 2.0); setup = Redispatch()) == Dict(:cstr_stor_range => 0, :cstr_stor_range_limit => 0)
        single = Dimension(:time => 1, :contingency => 1)
        @test rows(battery(h_cur = 2.0); data = parallel_network(battery(h_cur = 2.0); dim = single)) ==
              Dict(:cstr_stor_range => 0, :cstr_stor_range_limit => 0)
        away = battery(h_cur = 2.0, status = nw_vector(Dimension(:time => 1, :contingency => 3), (n, c) -> c.contingency != 3))
        @test rows(away) == Dict(:cstr_stor_range => 4, :cstr_stor_range_limit => 1)

        # the range is a row and two variables of the redispatch only
        opf = instantiate_model(parallel_network(battery(h_cur = 2.0)), OptimalPowerFlowProblem, LPFFormulation)
        @test !any(k -> k[2] in (:cstr_stor_range, :cstr_stor_range_limit), keys(_HPM.registered_constraints(opf)))
        nm = instantiate_model(parallel_network(battery(h_cur = 2.0)), RedispatchProblem, LPFFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => Redispatch(; control = :corrective)))
        @test haskey(_HPM.var(nm; nw = 1), :p_stor_max) && haskey(_HPM.var(nm; nw = 1), :p_stor_min)
        @test !haskey(_HPM.var(nm; nw = 2), :p_stor_max)
    end

    @testset "a redispatch can ask a unit to leave the energy its schedule leaves" begin
        dim = Dimension(:time => 2)
        battery(; kw...) = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25,
                                   p_chg_max = 0.5, p_dch_max = 0.5, η_chg = 1.0, η_dch = 1.0, kw...)
        network(st) = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => st))
        solved(st)  = quiet(() -> solve_rd(network(st), LPFFormulation, OPTIMIZER))
        energy(result) = [nw_solution(result, n)["unit"]["4"]["e_stor"] for n in 1:2]

        # left to itself the unit gives what it holds and ends empty: 85.0
        free = solved(battery())
        @test free["objective"] ≈ 85.0 atol = 1e-4
        @test energy(free)[end] ≈ 0.0 atol = 1e-5

        # the schedule has it hold 0.25, and ending there gives the expensive generator the whole
        # 1.0 to supply: 110.0
        target = scheduled_energy(network(battery()), 4)
        @test target.data ≈ [0.25, 0.25]
        for terminal in (Pin(target), Soft(target; c_up = 1000.0, c_dn = 1000.0))
            held = solved(battery(; terminal))
            @test held["objective"] ≈ 110.0 atol = 1e-3
            @test energy(held)[end] ≈ 0.25 atol = 1e-5
        end
    end

    @testset "an exact storage unit is a measure over the time window too" begin
        highs   = JuMP.optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)
        dim     = Dimension(:time => 2)
        battery = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25,
                          p_chg_max = 0.5, p_dch_max = 0.5, η_chg = 1.0, η_dch = 1.0, exact = EXACT)
        data    = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => battery))

        # the same 85.0 as the relaxed unit, with no step in which it does both
        result = quiet(() -> solve_rd(data, LPFFormulation, highs))
        @test result["termination_status"] == JuMP.OPTIMAL
        @test result["objective"] ≈ 85.0 atol = 1e-4
        @test all(nw_solution(result, n)["unit"]["4"]["p_chg"] *
                  nw_solution(result, n)["unit"]["4"]["p_dch"] < 1e-5 for n in 1:2)
    end

    @testset "a storage unit pays for what it moves in a redispatch too" begin
        dim = Dimension(:time => 2)
        battery(; kw...) = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25,
                                   p_chg_max = 0.5, p_dch_max = 0.5, η_chg = 1.0, η_dch = 1.0, kw...)
        network(st) = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => st))
        solved(st)  = quiet(() -> solve_rd(network(st), LPFFormulation, OPTIMIZER))

        # the battery gives the 0.25 it holds, and what it gives is paid for on the way out
        @test solved(battery())["objective"] ≈ 85.0 atol = 1e-4
        @test solved(battery(c_dch = 10.0))["objective"] ≈ 85.0 + 10.0 * 0.25 atol = 1e-4

        # nothing is charged in this run, so a price on the way in changes nothing
        @test solved(battery(c_chg = 10.0))["objective"] ≈ 85.0 atol = 1e-4

        # a price per cycle is paid on the same count, half of what goes in and what comes out over the
        # capacity: 0.25 out of the store is 0.125 over 0.5, a quarter of a cycle
        @test solved(battery(c_cycl = 20.0))["objective"] ≈ 85.0 + 20.0 * 0.25 atol = 1e-4

        # each price is on its own volume, whatever the reason the energy moved
        nm = instantiate_model(network(battery(c_chg = 3.0, c_dch = 7.0)),
                               RedispatchProblem, LPFFormulation)
        @test JuMP.coefficient(network_cost(nm, 1), _HPM.var(nm, :p_chg, 4; nw = 1)) ≈ 3.0
        @test JuMP.coefficient(network_cost(nm, 1), _HPM.var(nm, :p_dch, 4; nw = 1)) ≈ 7.0
    end

    @testset "a converter rating is written where the base case does not already imply it" begin
        # one unit over two steps and three contingencies, which no outage separates
        dim     = Dimension(:time => 2, :contingency => 3)
        battery = Storage(; id = 4, node = 2, e_max = 0.5, e_init = 0.25,
                          p_chg_max = 0.5, p_dch_max = 0.5, η_chg = 1.0, η_dch = 1.0, s_max = 0.3)
        data    = radial_network(; dim, extra = Dict{Int,AbstractUnit}(4 => battery))

        rated(m)   = count(k -> k[2] === :cstr_stor_rating, keys(_HPM.registered_constraints(m)))
        corrective = Dict{Symbol,Any}(:redispatch => Redispatch(; control = :corrective))

        # the linearized formulation has the active power alone, which a preventive unit holds
        # equal in every contingency: its rating is the base case's, two rows a step
        @test rated(instantiate_model(data, RedispatchProblem, LPFFormulation)) == 2 * 2
        @test rated(instantiate_model(data, RedispatchProblem, LPFFormulation; ext = corrective)) == 2 * 2 * 3

        # the current based one has reactive power too, and that is not held: a circle at every index
        @test rated(instantiate_model(data, RedispatchProblem, IVRFormulation)) == 2 * 3
        @test rated(instantiate_model(data, RedispatchProblem, IVRFormulation; ext = corrective)) == 2 * 3
    end

    @testset "a preventive measure serves every contingency" begin
        # contingency 2 takes the parallel path out, and everything has to go
        # over the corridor the phase shifter can no longer relieve
        dim  = Dimension(:contingency => 2)
        data = meshed_network(; dim, out = (2,))

        preventive = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        corrective = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                          redispatch = Redispatch(; control = :corrective)))

        @test preventive["termination_status"] == JuMP.LOCALLY_SOLVED
        @test corrective["termination_status"] == JuMP.LOCALLY_SOLVED

        # a corrective measure is only ever applied in the state it belongs to,
        # so it never costs more than one that has to serve both
        @test corrective["objective"] < preventive["objective"] - 1e-6

        # under a preventive setup the volumes are the same in both states
        for u in ("1", "2"), key in ("p_gen_up", "p_gen_dn")
            @test nw_solution(preventive, 1)["unit"][u][key] ≈
                  nw_solution(preventive, 2)["unit"][u][key] atol = 1e-6
        end

        # and under a corrective one the base case is left alone
        @test nw_solution(corrective, 1)["unit"]["2"]["p_gen_up"] ≈ 0.0 atol = 1e-6
        @test nw_solution(corrective, 2)["unit"]["2"]["p_gen_up"] > 1e-3
    end

    @testset "the control mode is per component" begin
        dim  = Dimension(:contingency => 2)
        data = meshed_network(; dim, out = (2,))
        rd   = Redispatch(; control = :corrective,
                            exception = Dict((:unit, 1) => :preventive))

        nm = instantiate_model(data, RedispatchProblem, LPFFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => rd))

        @test control_mode(nm, :unit, 1) === :preventive
        @test control_mode(nm, :unit, 2) === :corrective
        @test is_preventive(nm, :unit, 1)
        @test is_corrective(nm, :unit, 2)

        # generator 1 is tied across the states, generator 2 is not
        tied = held_controls(nm)
        @test (:unit, 1, :p_gen_up, 2) in tied
        @test (:unit, 2, :p_gen_up, 2) ∉ tied

        # held is what is tied: never the base case, never a corrective measure, and
        # nothing at all without a redispatch
        @test !is_held(nm, :unit, 1; nw = 1)
        @test is_held(nm, :unit, 1; nw = 2)
        @test !is_held(nm, :unit, 2; nw = 2)
        @test !is_held(instantiate_model(data, OptimalPowerFlowProblem, LPFFormulation),
                       :unit, 1; nw = 2)

        result = quiet(() -> optimize_model!(nm, OPTIMIZER))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test nw_solution(result, 1)["unit"]["1"]["p_gen_dn"] ≈
              nw_solution(result, 2)["unit"]["1"]["p_gen_dn"] atol = 1e-6
    end

    @testset "the objective is an expectation over the contingencies" begin
        rd   = Redispatch(; control = :corrective)
        one  = meshed_network(; out = ())                       # no contingencies at all
        data = meshed_network(; dim = Dimension(:contingency => 4), out = (2, 3, 4))

        # a contingency coordinate weighs 1/N unless the data says otherwise, so
        # the states are equally likely and their weights add up to one
        nm = instantiate_model(data, RedispatchProblem, LPFFormulation)
        @test default_weight(dimension(nm), :contingency) ≈ 0.25
        @test all(network_weight(nm, n) ≈ 0.25 for n in nw_ids(nm))
        @test sum(network_weight(nm, n) for n in nw_ids(nm)) ≈ 1.0

        # three of the four states are the outaged one, so a corrective measure
        # costs three quarters of what it costs in a single outaged network
        outaged = quiet(() -> solve_rd(meshed_network(; dim = Dimension(:contingency => 2),
                                                        out = (1, 2)),
                                       LPFFormulation, OPTIMIZER; redispatch = rd))
        spread  = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; redispatch = rd))
        @test spread["objective"] ≈ 0.75 * outaged["objective"] atol = 1e-4

        # and a `:time` dimension is untouched by any of this
        hours = instantiate_model(meshed_network(; dim = Dimension(:time => 3)),
                                  RedispatchProblem, LPFFormulation)
        @test default_weight(dimension(hours), :time) == 1.0
        @test all(network_weight(hours, n) == 1.0 for n in nw_ids(hours))
    end

    @testset "an explicit weight overrides the default" begin
        dim  = Dimension(:contingency => [Dict{Symbol,Any}(:weight => w) for w in (0.9, 0.1)])
        data = meshed_network(; dim, out = (2,))
        rd   = Redispatch(; control = :corrective)

        weighted = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; redispatch = rd))
        flat     = quiet(() -> solve_rd(meshed_network(; dim = Dimension(:contingency => 2),
                                                         out = (2,)),
                                        LPFFormulation, OPTIMIZER; redispatch = rd))

        # only the outaged state is redispatched: 0.1 against the 0.5 it defaults to
        @test weighted["objective"] ≈ (0.1 / 0.5) * flat["objective"] atol = 1e-5
    end

    @testset "the controls a preventive measure holds" begin
        ivr = instantiate_model(meshed_network(), RedispatchProblem, IVRFormulation)
        lpf = instantiate_model(meshed_network(), RedispatchProblem, LPFFormulation)

        @test redispatch_controls(ivr, Generator) == (:p_gen_up, :p_gen_dn)
        @test redispatch_controls(lpf, Generator) == (:p_gen_up, :p_gen_dn)
        @test redispatch_controls(ivr, Storage) == (:p_chg, :p_dch, :p_stor_up, :p_stor_dn)

        # the ratio is carried differently in the two formulations; the positions of a
        # winding that steps are not tied, the preventive one reuses the base case's
        @test redispatch_controls(ivr, Transformer) == (:t_magn, :t_real, :t_imag)
        @test redispatch_controls(lpf, Transformer) == (:t_angl,)

        # a load is no measure at all
        @test redispatch_controls(lpf, FixedLoad) == ()
        @test redispatch_cost(lpf, FixedLoad, 3; nw = 1) == 0.0
    end

    @testset "the linearized redispatch is a linear program" begin
        nm = instantiate_model(radial_network(), RedispatchProblem, LPFFormulation)

        # the cost polynomial has left the objective, so nothing raises its degree
        @test all(T <: Union{JuMP.AffExpr,JuMP.VariableRef}
                  for (T, S) in JuMP.list_of_constraint_types(nm.model))
        @test JuMP.objective_function_type(nm.model) == JuMP.AffExpr

        # the cost polynomial is what makes the optimal power flow on case14 a
        # quadratic program; a redispatch on the same case stays linear, since
        # that polynomial only ever reaches its objective as a price
        opf = quiet(() -> instantiate_model(case("case14"), OptimalPowerFlowProblem, LPFFormulation))
        rd  = quiet(() -> instantiate_model(case("case14"), RedispatchProblem, LPFFormulation))
        @test JuMP.objective_function_type(opf.model) == JuMP.QuadExpr
        @test JuMP.objective_function_type(rd.model) == JuMP.AffExpr
    end

    @testset "a preventive phase shifter holds one setting" begin
        dim  = Dimension(:contingency => 2)
        data = meshed_network(; dim, out = (2,))

        nm = instantiate_model(data, RedispatchProblem, LPFFormulation)
        @test (:edge, Arc(2, 1, 1), :t_angl, 2) in held_controls(nm)

        result = quiet(() -> optimize_model!(nm, OPTIMIZER))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test ps_tap(result, 1)["t_angl"] ≈ ps_tap(result, 2)["t_angl"] atol = 1e-6

        # left corrective it may steer differently in each state
        free = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                    redispatch = Redispatch(; control = :corrective)))
        @test isempty(held_controls(instantiate_model(data, RedispatchProblem, LPFFormulation;
                          ext = Dict{Symbol,Any}(:redispatch =>
                              Redispatch(; control = :corrective)))))
        @test free["objective"] ≤ result["objective"] + 1e-6
    end

    @testset "the current based formulation asks the same question" begin
        data   = radial_network(; rate = 0.5)
        result = quiet(() -> solve_rd(data, IVRFormulation, OPTIMIZER))

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED

        # the same measure, up to the losses the linearized model discards
        @test nw_solution(result)["unit"]["2"]["p_gen_up"] > 0.4
        @test nw_solution(result)["unit"]["1"]["p_gen_dn"] > 0.4
        @test result["objective"] > 0.0

        # the rating is a limit on apparent power here, so it binds too
        s = hypot(nw_solution(result)["edge"]["1"]["terminal"]["1"]["p_term"],
                  nw_solution(result)["edge"]["1"]["terminal"]["1"]["q_term"])
        @test s ≤ 0.5 + 1e-5
    end

    @testset "a redispatch on case5 relieves what an unlimited market ignored" begin
        data = quiet(() -> parse_file(case("case5")))

        # watching no edge asks only for a dispatch that balances: the setpoints
        # of a Matpower case do not add up to its load on their own
        market = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                      redispatch = Redispatch(; monitored = Int[])))
        @test market["termination_status"] == JuMP.LOCALLY_SOLVED
        @test market["objective"] > 0.0

        # and it leaves the network congested, which is the point of the exercise
        @test any(abs(nw_solution(market)["edge"]["$e"]["terminal"]["$k"]["p_term"]) >
                  rating_at(edge(network(data), e), k) + 1e-5
                  for e in ids(network(data), AbstractEdge), k in 1:2)

        # watching them all costs more, and every rating holds afterwards
        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test result["objective"] > market["objective"] + 1e-6
        for e in ids(network(data), AbstractEdge), k in 1:2
            rate = rating_at(edge(network(data), e), k)
            @test abs(nw_solution(result)["edge"]["$e"]["terminal"]["$k"]["p_term"]) ≤ rate + 1e-5
        end
    end

    @testset "the setup validates what it is given" begin
        @test_throws ArgumentError Redispatch(; control = :curative)
        @test_throws ArgumentError Redispatch(; exception = Dict((:unit, 1) => :curative))
        @test_throws ArgumentError Redispatch(; exception = Dict((:widget, 1) => :preventive))

        rd = Redispatch(; monitored = [7, 3, 3])
        @test rd.monitored == [3, 7]                    # sorted and deduplicated
        @test rd.control === :preventive
        @test occursin("2 edge(s) monitored", sprint(show, rd))
        @test occursin("every edge monitored", sprint(show, Redispatch()))
    end

    # Relieving the whole 0.5 of congestion on the radial network costs
    # 0.5(100) + 0.5(10) = 55, i.e. 110 per pu relieved. So a price above 110
    # buys the relief and a price below it buys the overload instead, and 110 is
    # exactly where the problem is indifferent — which is what makes these
    # numbers worth asserting rather than a solver artefact.
    @testset "a rating can be priced instead of enforced" begin
        data = radial_network(; rate = 0.5)
        hard = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))

        dear = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                    redispatch = Redispatch(; overload = 500.0)))
        @test dear["termination_status"] == JuMP.LOCALLY_SOLVED
        @test dear["objective"] ≈ hard["objective"] atol = 1e-5
        @test nw_solution(dear)["edge"]["1"]["s_ovl"] ≈ 0.0 atol = 1e-6

        cheap = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                     redispatch = Redispatch(; overload = 20.0)))
        @test cheap["termination_status"] == JuMP.LOCALLY_SOLVED
        # nothing is redispatched: 0.5 of overload at 20 beats 0.5 relieved at 110
        @test cheap["objective"] ≈ 0.5 * 20.0 atol = 1e-5
        @test nw_solution(cheap)["edge"]["1"]["s_ovl"] ≈ 0.5 atol = 1e-6
        @test nw_solution(cheap)["unit"]["1"]["p_gen"] ≈ 1.0 atol = 1e-6
        @test abs(nw_solution(cheap)["edge"]["1"]["terminal"]["1"]["p_term"]) ≈ 1.0 atol = 1e-6
    end

    @testset "an infeasible congestion becomes an expensive one" begin
        # generator 2 cannot produce, so nothing behind the constraint can
        # relieve it and a hard rating has no answer at all
        data = radial_network(; rate = 0.1)
        g    = units(network(data))[2]::Generator
        units(network(data))[2] = Generator(; id = g.id, node = g.node, p_set = 0.0,
                                            p_max = 0.0, q_min = -5.0, q_max = 5.0,
                                            c     = g.c)

        hard = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        @test hard["termination_status"] != JuMP.LOCALLY_SOLVED

        priced = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                      redispatch = Redispatch(; overload = 30.0)))
        @test priced["termination_status"] == JuMP.LOCALLY_SOLVED
        # the flow is the load, and 0.9 of it is past the rating
        @test nw_solution(priced)["edge"]["1"]["s_ovl"] ≈ 0.9 atol = 1e-6
        @test priced["objective"] ≈ 0.9 * 30.0 atol = 1e-5
    end

    @testset "the priced rating is a different row, not the same one relaxed" begin
        data = radial_network(; rate = 0.5)

        hard = instantiate_model(data, RedispatchProblem, LPFFormulation)
        @test overload_price(hard) === nothing
        @test !haskey(_HPM.var(hard), :s_ovl)
        @test haskey(_HPM.registered_constraints(hard), (1, :cstr_edge_rating, (1, 1)))

        rd = Redispatch(; overload = 500.0)
        soft = instantiate_model(data, RedispatchProblem, LPFFormulation;
                                 ext = Dict{Symbol,Any}(:redispatch => rd))
        @test overload_price(soft) == OverloadPrice(; c_ener = 500.0)
        @test haskey(_HPM.var(soft), :s_ovl)

        # the hard row is gone and the pair that replaced it is under its own key,
        # since a range constraint cannot be updated in place into a one-sided one
        @test !haskey(_HPM.registered_constraints(soft), (1, :cstr_edge_rating, (1, 1)))
        @test haskey(_HPM.registered_constraints(soft), (1, :cstr_edge_overload, (1, 1, :pos)))
        @test haskey(_HPM.registered_constraints(soft), (1, :cstr_edge_overload, (1, 1, :neg)))

        # one overload per edge, shared by its terminals, and non-negative
        @test length(_HPM.var(soft, :s_ovl)) == 1
        @test JuMP.lower_bound(_HPM.var(soft, :s_ovl, 1)) == 0.0
    end

    @testset "an unwatched edge is not priced either" begin
        data = radial_network(; rate = 0.5)
        rd   = Redispatch(; monitored = Int[], overload = 500.0)

        nm = instantiate_model(data, RedispatchProblem, LPFFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => rd))
        # `is_monitored` is asked first: an edge nobody watches has no rating to
        # exceed, so it gets no overload variable and costs nothing
        @test !haskey(_HPM.var(nm), :s_ovl) || isempty(_HPM.var(nm, :s_ovl))
        @test _HPM.overload_cost(nm) == 0.0

        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; redispatch = rd))
        @test result["objective"] ≈ 0.0 atol = 1e-5
    end

    @testset "only a redispatch prices a rating" begin
        data = radial_network(; rate = 0.5)
        rd   = Redispatch(; overload = 500.0)

        # an optimal power flow enforces every rating whatever the setup says,
        # exactly as it monitors every edge
        opf = instantiate_model(data, OptimalPowerFlowProblem, LPFFormulation;
                                ext = Dict{Symbol,Any}(:redispatch => rd))
        @test overload_price(opf) === nothing
        @test !haskey(_HPM.var(opf), :s_ovl)
    end

    @testset "the current based formulation prices it too" begin
        data = radial_network(; rate = 0.5)
        hard = quiet(() -> solve_rd(data, IVRFormulation, OPTIMIZER))

        dear = quiet(() -> solve_rd(data, IVRFormulation, OPTIMIZER;
                                    redispatch = Redispatch(; overload = 5000.0)))
        @test dear["termination_status"] == JuMP.LOCALLY_SOLVED
        @test nw_solution(dear)["edge"]["1"]["s_ovl"] ≈ 0.0 atol = 1e-5
        @test dear["objective"] ≈ hard["objective"] rtol = 1e-4

        cheap = quiet(() -> solve_rd(data, IVRFormulation, OPTIMIZER;
                                     redispatch = Redispatch(; overload = 1.0)))
        @test cheap["termination_status"] == JuMP.LOCALLY_SOLVED
        # the apparent power flow runs past the rating rather than paying to move
        @test nw_solution(cheap)["edge"]["1"]["s_ovl"] > 0.4
        @test cheap["objective"] < hard["objective"]

        # and it is the AC rating that was relaxed, under its own key
        nm = instantiate_model(data, RedispatchProblem, IVRFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => Redispatch(; overload = 1.0)))
        @test !haskey(_HPM.registered_constraints(nm), (1, :cstr_edge_rating, (1, 1)))
        @test haskey(_HPM.registered_constraints(nm), (1, :cstr_edge_overload, (1, 1)))
    end

    @testset "an overload is a per-index cost like any other" begin
        # two contingencies, the second twice as likely as the first: the price
        # of an overload in each is weighted the way every other cost is
        dim  = Dimension(:contingency => [Dict{Symbol,Any}(:weight => w) for w in (1.0, 2.0)])
        data = radial_network(; dim, rate = 0.1)
        g    = units(network(data))[2]::Generator
        units(network(data))[2] = Generator(; id = g.id, node = g.node, p_set = 0.0,
                                            p_max = 0.0, q_min = -5.0, q_max = 5.0,
                                            c     = g.c)

        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                      redispatch = Redispatch(; overload = 30.0)))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        for n in 1:2
            @test nw_solution(result, n)["edge"]["1"]["s_ovl"] ≈ 0.9 atol = 1e-6
        end
        @test result["objective"] ≈ (1.0 + 2.0) * 0.9 * 30.0 atol = 1e-4
    end

    @testset "an overload price validates what it is given" begin
        @test_throws ArgumentError OverloadPrice(; c_ener = -1.0)
        @test_throws ArgumentError OverloadPrice(; c_ener = Inf)
        @test_throws ArgumentError Redispatch(; overload = -1.0)

        @test Redispatch(; overload = 500.0).overload == OverloadPrice(; c_ener = 500.0)
        @test Redispatch().overload === nothing
        @test occursin("overload at 500.0 per pu",
                       sprint(show, Redispatch(; overload = 500.0)))
        @test !occursin("overload", sprint(show, Redispatch()))

        # the peak price is a second, independent price on the same setup
        @test_throws ArgumentError OverloadPrice(; c_ener = 1.0, c_peak = -1.0)
        @test_throws ArgumentError OverloadPrice(; c_ener = 1.0, c_peak = Inf)
        @test OverloadPrice(; c_ener = 1.0).c_peak == 0.0
        @test occursin("150.0 per pu of peak",
                       sprint(show, OverloadPrice(; c_ener = 0.0, c_peak = 150.0)))
        @test occursin("and 150.0 per pu of peak",
                       sprint(show, Redispatch(; overload = OverloadPrice(; c_ener = 0.0,
                                                                            c_peak = 150.0))))
        @test !occursin("of peak", sprint(show, Redispatch(; overload = 500.0)))
    end

    # A day of two hours behind the constraint. The market runs generator 1 up to
    # the load in both, so the branch carries 1.0 and 0.6 against a rating of 0.5
    # and overloads by 0.5 and 0.1. Relief costs 110 per pu, as above, and the
    # peak is priced at 150 — which is worth paying for the first hour and not the
    # second, since bringing the peak below 0.1 means relieving both.
    #
    #   one period  : relieve 0.4 in the first hour, 110(0.4) + 150(0.1) = 59
    #   two periods : every hour is its own peak, 110(0.5) + 110(0.1)    = 66
    peak_setup(per_peak = 150.0) =
        Redispatch(; overload = OverloadPrice(; c_ener = 0.0, c_peak = per_peak))

    function peak_network(; period::Union{Nothing,Int} = nothing)
        dim = Dimension(:time => 2)
        period === nothing || (dim_meta(dim, :time)[:period_length] = period)

        return radial_network(; dim, rate = 0.5, pd = NetworkVector([1.0, 0.6]),
                                pg_market = NetworkVector([1.0, 0.6]))
    end

    @testset "the worst overload of a period can be priced" begin
        result = quiet(() -> solve_rd(peak_network(), LPFFormulation, OPTIMIZER;
                                      redispatch = peak_setup()))

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test nw_solution(result, 1)["edge"]["1"]["s_ovl"] ≈ 0.1 atol = 1e-6
        @test nw_solution(result, 2)["edge"]["1"]["s_ovl"] ≈ 0.1 atol = 1e-6
        @test result["objective"] ≈ 110 * 0.4 + 150 * 0.1 atol = 1e-4
    end

    @testset "the periods are what the peak is worst over" begin
        # the same system cut into two periods of one hour: each hour is then its
        # own peak, and relieving it is worth 150 against a cost of 110
        result = quiet(() -> solve_rd(peak_network(; period = 1), LPFFormulation,
                                      OPTIMIZER; redispatch = peak_setup()))

        @test nw_solution(result, 1)["edge"]["1"]["s_ovl"] ≈ 0.0 atol = 1e-6
        @test nw_solution(result, 2)["edge"]["1"]["s_ovl"] ≈ 0.0 atol = 1e-6
        @test result["objective"] ≈ 110 * 0.5 + 110 * 0.1 atol = 1e-4
    end

    @testset "the peak belongs to the first index of its period" begin
        nm = instantiate_model(peak_network(), RedispatchProblem, LPFFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => peak_setup()))

        # one variable per edge per period, registered where the period starts
        @test haskey(_HPM.var(nm; nw = 1), :s_ovl_peak)
        @test !haskey(_HPM.var(nm; nw = 2), :s_ovl_peak)
        @test JuMP.lower_bound(_HPM.var(nm, :s_ovl_peak, 1; nw = 1)) == 0.0
        @test !JuMP.has_upper_bound(_HPM.var(nm, :s_ovl_peak, 1; nw = 1))

        # and one row per index of the period, bounding the peak from below
        @test haskey(_HPM.registered_constraints(nm), (1, :cstr_edge_overload_peak, (1, 1)))
        @test haskey(_HPM.registered_constraints(nm), (1, :cstr_edge_overload_peak, (1, 2)))

        # and the solution reads it back under the same key
        quiet(() -> optimize_model!(nm, OPTIMIZER))
        peaks = solution_overload_peak(nm)
        @test length(peaks) == 1
        @test peaks[(1, 1)] ≈ 0.1 atol = 1e-6
    end

    @testset "a peak that is not priced is not written" begin
        # a plain per-energy price leaves the model exactly as it was
        nm = instantiate_model(peak_network(), RedispatchProblem, LPFFormulation;
                               ext = Dict{Symbol,Any}(:redispatch => Redispatch(; overload = 500.0)))
        @test !haskey(_HPM.var(nm; nw = 1), :s_ovl_peak)
        @test horizon_cost(nm) == 0.0

        # a hard rating writes neither, and so does a problem with no peak at all
        hard = instantiate_model(peak_network(), RedispatchProblem, LPFFormulation)
        @test horizon_cost(hard) == 0.0

        opf = quiet(() -> instantiate_model(case("case5"), OptimalPowerFlowProblem,
                                            LPFFormulation))
        @test horizon_cost(opf) == 0.0
        @test horizon_cost(opf, [1]) == 0.0
    end

    @testset "a peak charge needs periods to be worst over" begin
        err = try
            instantiate_model(radial_network(), RedispatchProblem, LPFFormulation;
                              ext = Dict{Symbol,Any}(:redispatch => peak_setup()))
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("`:time` dimension", err.msg)
    end

    @testset "a peak carries the probability of its state, not the length of an hour" begin
        # quarter hours in two contingencies of unequal probability: the weight of
        # a network index carries both, the weight of a period only the second
        dim = Dimension(:time => [Dict{Symbol,Any}(:weight => 0.25) for _ in 1:2],
                        :contingency => [Dict{Symbol,Any}(:weight => w) for w in (0.9, 0.1)])
        nm  = instantiate_model(radial_network(; dim), RedispatchProblem, LPFFormulation)

        for n in nw_ids(nm)
            p = dim_prop(nm, n, :contingency, :weight, 1.0)
            @test network_weight(nm, n) ≈ 0.25 * p
            @test period_weight(nm, n) ≈ p
            @test period_weight(nm, n, :contingency) ≈ 0.25
        end
    end
end

################################################################################
# The rolling horizon                                                          #
################################################################################

# The network below is the radial one above over a horizon, with a battery
# behind the constraint and a price that jumps in the last step. Every step needs
# 0.5 from behind the constraint, generator 1 comes down by 0.5 to give it, and
# the battery holds 0.4 it can spend in whichever step it likes.
#
#   with full information : 20 + 10(0.5) + 10(0.5) + 10(0.5) + 200(0.5 - 0.4) = 55
#   seeing one step ahead : 20 + 10(0.5 - 0.4) + 10(0.5) + 10(0.5) + 200(0.5) = 131
#
# the second being what it costs to spend a battery in the cheapest hour of the
# day because the expensive one is not yet visible.

const ROLLING_PRICES = [10.0, 10.0, 10.0, 200.0]

"a radial network over `length(prices)` steps whose expensive generator is priced per step"
function rolling_network(prices = ROLLING_PRICES; energy = 0.4, energy_final = NaN,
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

    return NetworkData(Network(I, E, U; dim); name = "rolling", s_base_mva = 100.0)
end

"the discharge of the battery at every time step of a result"
discharge(result, steps) = [nw_solution(result, n)["unit"]["4"]["p_dch"] for n in steps]


# Four hours behind the constraint, every one of them overloading by 0.5, and
# each pair of them a period. Relieving 1 pu costs 110 and has to be bought in
# both hours of a period before that period's peak moves at all, so at 50 per pu
# of peak nothing is relieved and each period simply pays 50(0.5) = 25.
function peak_rolling_network()
    dim = Dimension(:time => 4)
    dim_meta(dim, :time)[:period_length] = 2

    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 1.0, c = [0.0, 10.0]),
        2 => Generator(; id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 2, p_set = 1.0, q_set = 0.0))

    return NetworkData(Network(I, E, U; dim); name = "peak", s_base_mva = 100.0)
end

"a redispatch that prices only the worst overload of a period"
peak_only(per_peak = 50.0) =
    Redispatch(; overload = OverloadPrice(; c_ener = 0.0, c_peak = per_peak))

"an edge without physics whose one integer decides the shape of a model"
Base.@kwdef struct IntegerGate <: AbstractEdge
    id       ::Int
    terminals::Vector{Int}
    gate     ::NetworkQuantity{Int}
    status   ::NetworkQuantity{Bool} = true
    ext      ::Dict{Symbol,Any}      = Dict{Symbol,Any}()
end
_HPM.structure_gates(::IntegerGate) = (:gate,)

@testset "rolling horizon" begin

    @testset "a window is an ordinary data set over fewer coordinates" begin
        data = rolling_network()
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
        data = rolling_network(; extra_dims = (:contingency => 3,))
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
        data = rolling_network()

        @test_throws ArgumentError window(data, :scenario, 1:2)
        @test_throws ArgumentError window(data, :time, Int[])
        @test_throws ArgumentError window(data, :time, 3:5)
        @test_throws ArgumentError window(data, :time, 0:2)
    end

    @testset "a profile target follows its window" begin
        dim     = Dimension(:time => 4)
        profile = nw_vector(dim, [0.1, 0.2, 0.3, 0.4])
        net     = network(rolling_network())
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
        data = rolling_network()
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
        net  = network(rolling_network())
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
        data = rolling_network()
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
        net  = network(rolling_network())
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
            nm = instantiate_model(window(data, :time, n:n), RedispatchProblem, LPFFormulation)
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
            net = network(rolling_network([10.0, 40.0, 90.0]))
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

    @testset "a roll reuses its model across a limit that crosses ±π/2" begin
        # four different prices, so no window is tied and reuse and rebuild must agree
        prices = [10.0, 40.0, 90.0, 200.0]
        dim    = Dimension(:time => 4)
        net    = network(rolling_network(prices))
        net.unit[2] = Generator(; id = 2, node = 2, q_min = -5.0, q_max = 5.0, p_set = 0.0,
                                p_max = nw_vector(dim, [1.0, 2.0, 1.0, 2.0]),
                                c     = nw_vector(dim, :time, [[0.0, c] for c in prices]))
        data = NetworkData(Network(net.node, net.edge, net.unit; dim); name = "rolling",
                           s_base_mva = 100.0)

        built  = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        reused = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                      reuse = true))

        @test reused["objective"] ≈ built["objective"] rtol = 1e-7
        @test built["horizon"]["built"] == 4
        @test reused["horizon"]["built"] == 2               # the first window and the short last one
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

    @testset "one window is the whole problem" begin
        data = rolling_network()

        full = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        one  = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                 OPTIMIZER; horizon = 4, step = 4))

        @test length(one["horizon"]["window"]) == 1
        @test one["objective"] ≈ full["objective"] atol = 1e-6
        @test one["objective"] ≈ 55.0 atol = 1e-4          # worked out in this file
        for n in 1:4
            @test nw_solution(one, n)["unit"]["4"]["p_dch"] ≈
                  nw_solution(full, n)["unit"]["4"]["p_dch"] atol = 1e-5
        end
    end

    @testset "every time step is committed, whatever the window" begin
        data = rolling_network()

        for (horizon, step) in ((1, 1), (2, 1), (3, 1), (4, 1), (2, 2), (3, 2), (4, 4))
            result = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                       OPTIMIZER; horizon, step))
            @test result["termination_status"] == JuMP.LOCALLY_SOLVED
            @test sort(parse.(Int, collect(keys(result["solution"]["nw"])))) == [1, 2, 3, 4]

            # the committed steps of the windows partition the horizon exactly once
            committed = reduce(vcat, w["committed"] for w in result["horizon"]["window"])
            @test sort(committed) == [1, 2, 3, 4]
        end
    end

    @testset "a window builds the solution of the indices it commits" begin
        data = rolling_network()
        seen = Vector{Vector{Int}}()
        look = (nm, sol) -> push!(seen, sort(parse.(Int, collect(keys(sol["solution"]["nw"])))))

        result = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                   OPTIMIZER; horizon = 3, step = 1,
                                                   solution_processors = [look]))

        # four windows of 3, 3, 2 and 1 steps each commit their first step, and build only that
        @test seen == fill([1], 4)
        @test sort(parse.(Int, collect(keys(result["solution"]["nw"])))) == [1, 2, 3, 4]
    end

    @testset "a roll holds the report it was asked for" begin
        data = rolling_network()
        full = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                 OPTIMIZER; horizon = 2, step = 1))
        kept = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                 OPTIMIZER; horizon = 2, step = 1,
                                                 report = (; node = false)))
        also = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                    report = (; node = false)))
        held(result, n, family) = result["solution"]["nw"]["$n"][family]

        @test kept["objective"] ≈ full["objective"]
        for n in 1:4
            @test !isempty(held(full, n, "node"))
            @test isempty(held(kept, n, "node")) && isempty(held(also, n, "node"))
            for family in ("edge", "unit")
                @test sort(collect(keys(held(kept, n, family)))) == sort(collect(keys(held(full, n, family))))
            end
        end
    end

    @testset "a roll does not refuse a schedule the redispatch has moved the unit away from" begin
        base = rolling_network()
        net  = network(base)
        dim  = dimension(base)
        st   = units(net)[4]
        U    = Dict{Int,AbstractUnit}(units(net))
        U[4] = Storage(; (f => getfield(st, f) for f in fieldnames(Storage))...,
                       p_set = nw_vector(dim, :time, fill(0.1, 4)))
        data = NetworkData(Network(nodes(net), edges(net), U; dim); name = "scheduled", s_base_mva = 100.0)

        # as a whole the schedule is one the unit can follow: 0.4 held, 0.1 out every step
        @test scheduled_energy(data, 4).data ≈ [0.3, 0.2, 0.1, 0.0]
        @test check_storage(data) === nothing

        # a window that sees one step spends the battery in the first. The schedule that
        # is left is not one the unit can follow from what it holds, and the roll goes on
        # and pays for it as redispatch instead of refusing it
        result = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                   OPTIMIZER; horizon = 1, step = 1))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test sort(parse.(Int, collect(keys(result["solution"]["nw"])))) == [1, 2, 3, 4]
        @test discharge(result, 1:4)[1] > 0.3

        # a schedule the whole problem cannot follow is refused before the first window
        over = NetworkData(Network(nodes(net), edges(net),
                                   merge(U, Dict{Int,AbstractUnit}(4 => Storage(;
                                       (f => getfield(st, f) for f in fieldnames(Storage))...,
                                       p_set = nw_vector(dim, :time, fill(0.3, 4))))); dim);
                           name = "over", s_base_mva = 100.0)
        @test_throws ArgumentError solve_rolling_horizon(over, RedispatchProblem, LPFFormulation,
                                                         OPTIMIZER; horizon = 2, step = 1)
    end

    @testset "the lookahead is what stops a window from being myopic" begin
        data = rolling_network()
        objectives = map(1:4) do horizon
            quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                              OPTIMIZER; horizon, step = 1))["objective"]
        end

        # seeing one step ahead spends the battery in the cheapest hour of the day
        @test objectives[1] ≈ 131.0 atol = 1e-3
        # seeing all four is the full information optimum
        @test objectives[4] ≈ 55.0 atol = 1e-3
        # and no window ever beats it, because none of them knows more
        @test issorted(objectives; rev = true)
        @test all(o >= objectives[4] - 1e-6 for o in objectives)

        myopic = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                   OPTIMIZER; horizon = 1, step = 1))
        aware  = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                   OPTIMIZER; horizon = 4, step = 1))
        @test discharge(myopic, 1:4) ≈ [0.4, 0.0, 0.0, 0.0] atol = 1e-5
        @test discharge(aware,  1:4) ≈ [0.0, 0.0, 0.0, 0.4] atol = 1e-5
    end

    @testset "the state of charge is carried across the windows" begin
        data   = rolling_network()
        result = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                   OPTIMIZER; horizon = 2, step = 1))

        # each window started from the energy the previous one left behind, so the
        # trajectory is continuous across a boundary it never saw
        energy = 0.4
        for n in 1:4
            battery = nw_solution(result, n)["unit"]["4"]
            energy -= battery["p_dch"]
            @test battery["e_stor"] ≈ energy atol = 1e-5
            @test energy >= -1e-6
        end

        # and the battery never gave more than it held
        @test sum(discharge(result, 1:4)) ≤ 0.4 + 1e-6
    end

    @testset "the cycles a unit has turned are carried across the windows" begin
        # a full unit sells at 100 in the first step, as much as 0.1 pu·h of count lets it: 0.2 of
        # discharge. A window that forgets what the last one used sells another 0.2 at 90
        battery = Storage(; id = 3, node = 2, e_max = 0.5, e_init = 0.5, p_chg_max = 0.4, p_dch_max = 0.4,
                          k_cycl_max = 0.2)
        data    = price_network([100.0, 10.0, 90.0, 10.0]; extra = Dict{Int,AbstractUnit}(3 => battery))
        path(result) = [nw_solution(result, n)["unit"]["3"] for n in 1:4]

        for (horizon, step) in ((4, 4), (2, 2), (4, 2), (2, 1), (3, 1))
            result = quiet(() -> solve_rolling_horizon(data, OptimalPowerFlowProblem, LPFFormulation,
                                                       OPTIMIZER; horizon, step))
            units = path(result)
            @test sum(u["p_dch"] for u in units) ≈ 0.2 atol = 1e-5
            @test units[1]["p_dch"] ≈ 0.2 atol = 1e-5

            # whatever the cut, no 24 hours count more than the limit allows
            counted = [(u["p_chg"] + u["p_dch"]) / 2 for u in units]
            @test all(cumsum(counted) .<= 0.1 + 1e-5)
        end
    end

    @testset "initial_state hands on the cycles of the last 24 hours" begin
        battery = Storage(; id = 3, node = 2, e_max = 0.5, e_init = 0.5, p_chg_max = 0.4, p_dch_max = 0.4,
                          k_cycl_max = 0.2)
        data    = price_network([100.0, 10.0, 90.0, 10.0]; extra = Dict{Int,AbstractUnit}(3 => battery))
        nm      = instantiate_model(window(data, :time, 1:2), OptimalPowerFlowProblem, LPFFormulation)
        quiet(() -> optimize_model!(nm, OPTIMIZER))

        # one entry per step it saw, the hours of the step and what it counted, oldest first
        carried = initial_state(battery, nm, 2)
        @test first.(carried.e_cycl_init) == [1.0, 1.0]
        @test last.(carried.e_cycl_init) ≈ [0.1, 0.0] atol = 1e-5

        # only the last 24 hours are kept: three steps of twelve hours hand on two of them
        dim  = Dimension(:time => [Dict{Symbol,Any}(:duration => 12.0) for _ in 1:3])
        slow = Storage(; id = 3, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.05, p_dch_max = 0.05,
                       k_cycl_max = 0.8)
        nm   = instantiate_model(price_network([100.0, 10.0, 100.0]; dim, extra = Dict{Int,AbstractUnit}(3 => slow)),
                                 OptimalPowerFlowProblem, LPFFormulation)
        quiet(() -> optimize_model!(nm, OPTIMIZER))
        @test first.(initial_state(slow, nm, 3).e_cycl_init) == [12.0, 12.0]

        # a unit that has no limit has nothing to count, and carries only what it did
        free = Storage(; id = 3, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.05, p_dch_max = 0.05)
        @test isempty(initial_state(free, nm, 3).e_cycl_init)

        # what was carried into a window is carried on with what the window counted
        again = initial_state(Storage(; id = 3, node = 2, e_max = 0.5, e_init = 0.25, p_chg_max = 0.05,
                                      p_dch_max = 0.05, k_cycl_max = 0.8, e_cycl_init = [(24.0, 0.3)]), nm, 2)
        @test first.(again.e_cycl_init) == [12.0, 12.0]
    end

    @testset "the energy a generator has produced in a period is carried across the windows" begin
        roll(data, horizon, step) = quiet(() -> solve_rolling_horizon(
            data, OptimalPowerFlowProblem, LPFFormulation, OPTIMIZER; horizon, step))
        produced(result) = [nw_solution(result, n)["unit"]["1"]["p_gen"] for n in 1:4]
        whole(data) = quiet(() -> solve_model(data, OptimalPowerFlowProblem, LPFFormulation, OPTIMIZER))

        # 0.3 pu·h of the cheap generator a period out of a demand of 0.2 an hour, the dear one taking
        # the rest. Two days of two steps cost 0.3 * 10 + 0.1 * 200 each
        days = allocation_network(fill(10.0, 4), 0.3; period = 2)
        @test whole(days)["objective"] ≈ 2 * (0.3 * 10 + 0.1 * 200) atol = 1e-4

        # a window that cuts a day starts what is left of it, not the whole allowance again
        for (horizon, step) in ((2, 2), (3, 1), (4, 1), (3, 2), (2, 1))
            result = roll(days, horizon, step)
            @test result["objective"] ≈ whole(days)["objective"] atol = 1e-4
            p = produced(result)
            @test sum(p[1:2]) ≤ 0.3 + 1e-5
            @test sum(p[3:4]) ≤ 0.3 + 1e-5
        end

        # with no days the horizon is one period, however it is cut
        single = allocation_network(fill(10.0, 4), 0.3)
        @test whole(single)["objective"] ≈ 0.3 * 10 + 0.5 * 200 atol = 1e-4
        for (horizon, step) in ((2, 2), (4, 1), (2, 1))
            @test roll(single, horizon, step)["objective"] ≈ whole(single)["objective"] atol = 1e-4
        end

        # what a unit has produced is handed on as a state of the generator, and nothing else about it
        nm = instantiate_model(window(days, :time, 1:3), OptimalPowerFlowProblem, LPFFormulation)
        quiet(() -> optimize_model!(nm, OPTIMIZER))
        g       = units(network(days))[1]::Generator
        carried = initial_state(g, nm, 1)
        @test 0.0 <= carried.e_per_init <= 0.2 + 1e-6
        @test carried.e_per_max == g.e_per_max && carried.p_max == g.p_max
        @test initial_state(g, nm, 2).e_per_init ≈ 0.3 atol = 1e-5      # the whole day, produced
        @test initial_state(units(network(days))[2], nm, 1) === units(network(days))[2]

        # a window that carries on a day keeps what was produced of it, one that starts the next day starts
        # it with nothing, and a problem that starts part way through a day keeps what it was given
        U = merge(units(network(days)), Dict{Int,AbstractUnit}(1 => _HPM._with(g; e_per_init = 0.3)))
        given = NetworkData(Network(nodes(network(days)), edges(network(days)), U; dim = dimension(days));
                            name = "given", s_base_mva = 100.0)
        carries(coords) = units(network(window(given, :time, coords)))[1].e_per_init
        @test carries(1:4) == 0.3
        @test carries(2:4) == 0.3
        @test carries(3:4) == 0.0
    end

    @testset "initial_state is what a component carries, and only that" begin
        data = rolling_network()
        nm   = instantiate_model(window(data, :time, 1:2), RedispatchProblem, LPFFormulation)
        quiet(() -> optimize_model!(nm, OPTIMIZER))

        battery = units(network(data))[4]::Storage
        carried = initial_state(battery, nm, 1)

        @test carried isa Storage
        @test carried.e_init ≈ JuMP.value(_HPM.var(nm, :e_stor, 4; nw = 1))
        @test carried.e_init != battery.e_init
        # everything that is not state is left exactly as it was
        @test carried.node == battery.node
        @test carried.p_dch_max == battery.p_dch_max
        @test carried.e_max == battery.e_max

        # nothing else in the package carries anything
        @test initial_state(units(network(data))[1], nm, 1) === units(network(data))[1]
        @test initial_state(units(network(data))[3], nm, 1) === units(network(data))[3]
        @test initial_state(edges(network(data))[1], nm, 1) === edges(network(data))[1]
    end

    @testset "the roll leaves the data set it was given alone" begin
        data   = rolling_network()
        before = units(network(data))[4]::Storage

        quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                          OPTIMIZER; horizon = 2, step = 1))

        @test units(network(data))[4] === before
        @test units(network(data))[4].e_init == 0.4
    end

    @testset "it rolls any problem, not only a redispatch" begin
        data   = rolling_network()
        result = quiet(() -> solve_rolling_horizon(data, OptimalPowerFlowProblem,
                                                   LPFFormulation, OPTIMIZER;
                                                   horizon = 2, step = 1))

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test result["problem_type"] === OptimalPowerFlowProblem
        @test sort(parse.(Int, collect(keys(result["solution"]["nw"])))) == [1, 2, 3, 4]

        # the objective is the generation cost of the committed steps, not the
        # price of a redispatch
        @test result["objective"] > 0.0
    end

    @testset "the per-index cost is the objective, one index at a time" begin
        data = rolling_network()

        # the objective is nothing more than the weighted sum of these
        for P in (OptimalPowerFlowProblem, RedispatchProblem)
            nm = instantiate_model(data, P, LPFFormulation)
            @test sum(network_weight(nm, n) * network_cost(nm, n) for n in nw_ids(nm)) ==
                  JuMP.objective_function(nm.model)
        end

        # a power flow is a feasibility problem, so every index of it is free
        lf = instantiate_model(data, LoadFlowProblem, LPFFormulation)
        @test network_cost(lf, 1) == 0.0

        # and a problem type with no method says so rather than costing nothing
        bare = instantiate_model(data, AbstractDispatchProblem, LPFFormulation; build = false)
        err  = try
            network_cost(bare, 1)
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("no per-index cost", err.msg)
    end

    @testset "the roll says what it cannot do" begin
        data = rolling_network()
        flat = NetworkData(Network(deepcopy(nodes(network(data))), deepcopy(edges(network(data))),
                                   Dict{Int,AbstractUnit}(1 => Generator(; id = 1, node = 1),
                                                          3 => FixedLoad(; id = 3, node = 2, p_set = 0.1))))

        # a rolling horizon runs along `:time`, and says so where there is none
        err = try
            solve_rolling_horizon(flat, RedispatchProblem, LPFFormulation, OPTIMIZER; horizon = 2)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(":time", err.msg)

        @test_throws ArgumentError solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                         OPTIMIZER; horizon = 0)
        @test_throws ArgumentError solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                         OPTIMIZER; horizon = 2, step = 0)
        @test_throws ArgumentError solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                         OPTIMIZER; horizon = 2, step = 3)
        @test_throws ArgumentError solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                         OPTIMIZER; horizon = 9)
    end

    @testset "solve_rd rolls when it is given a horizon" begin
        data = rolling_network()

        direct  = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                    OPTIMIZER; horizon = 2, step = 1))
        through = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        @test through["objective"] ≈ direct["objective"] atol = 1e-6
        @test haskey(through, "horizon")

        # without one it is the single problem it has always been
        single = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))
        @test !haskey(single, "horizon")
        @test single["objective"] ≈ 55.0 atol = 1e-4

        # and the setup reaches the windows: watching no edge leaves the market
        # dispatch alone in every one of them
        none = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2,
                                    redispatch = Redispatch(; monitored = Int[])))
        @test none["objective"] ≈ 0.0 atol = 1e-5
        for n in 1:4
            @test nw_solution(none, n)["unit"]["1"]["p_gen"] ≈ 1.0 atol = 1e-5
        end
    end

    @testset "a warm start hands the overlap to the next window" begin
        data = rolling_network()

        # what a window keeps for its successor is the overlap and nothing else:
        # its first `step` time coordinates were committed and will not be asked
        # about again
        nm = instantiate_model(window(data, :time, 1:3), RedispatchProblem, LPFFormulation)
        quiet(() -> optimize_model!(nm, OPTIMIZER))
        kept = window_indices(data, :time, 1:3)

        values = _HPM._overlap_values(nm, kept, 1)
        @test all(n in (2, 3) for (n, _, _) in keys(values))     # source indices, not local
        @test (2, :p_gen, 1) in keys(values)
        @test values[(2, :p_gen, 1)] ≈ JuMP.value(_HPM.var(nm, :p_gen, 1; nw = 2))

        # the next window starts from them where the two overlap, and is left
        # alone where it is seeing a step for the first time
        next = instantiate_model(window(data, :time, 2:4), RedispatchProblem, LPFFormulation)
        _HPM._warm_start!(next, values, window_indices(data, :time, 2:4))

        @test JuMP.start_value(_HPM.var(next, :p_gen, 1; nw = 1)) ≈ values[(2, :p_gen, 1)]
        @test JuMP.start_value(_HPM.var(next, :p_gen, 1; nw = 2)) ≈ values[(3, :p_gen, 1)]
        @test JuMP.start_value(_HPM.var(next, :p_gen, 1; nw = 3)) ==
              unit(network(data), 1; nw = 4).p_set          # step 4 is new, so it keeps its own
    end

    @testset "a warm start changes the path, not the answer" begin
        # a price that differs at every step gives every window a single optimum,
        # and then where the solver starts cannot change where any of them ends
        data = rolling_network([10.0, 40.0, 90.0, 200.0])

        cold = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        warm = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                    warm_start = true))

        @test warm["objective"] ≈ cold["objective"] rtol = 1e-6
        for n in 1:4, key in ("p_dch", "e_stor")
            @test nw_solution(warm, n)["unit"]["4"][key] ≈
                  nw_solution(cold, n)["unit"]["4"][key] atol = 1e-5
        end

        # and it is off unless asked for
        plain = instantiate_model(window(data, :time, 1:2), RedispatchProblem, LPFFormulation)
        @test _HPM._warm_start!(plain, nothing, [1, 2]) === nothing
    end

    @testset "a tied window carries its tie-break into the roll" begin
        # `ROLLING_PRICES` is flat over the first three steps, so the early
        # windows have several answers that cost the same. Which one comes back
        # is committed, its state is carried on, and the rest of the roll follows
        # from it — so two rolls that differ only in where the solver started can
        # end up in different places, both of them correct.
        data = rolling_network()

        cold = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        warm = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                    warm_start = true))

        @test cold["termination_status"] == JuMP.LOCALLY_SOLVED
        @test warm["termination_status"] == JuMP.LOCALLY_SOLVED

        # both are feasible rolls: every step committed, the battery never
        # overdrawn, and neither beating what full information can do
        best = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER))["objective"]
        for result in (cold, warm)
            @test sort(parse.(Int, collect(keys(result["solution"]["nw"])))) == [1, 2, 3, 4]
            @test sum(discharge(result, 1:4)) ≤ 0.4 + 1e-6
            @test result["objective"] >= best - 1e-6
        end

        # this is a property of rolling a tied problem, not of the warm start:
        # the same data solved in one piece has one answer
        @test best ≈ 55.0 atol = 1e-3
    end

    @testset "a warm start survives a contingency dimension" begin
        # distinct prices again, so each window has one answer and the two rolls
        # are comparable, see the tied case above
        data = rolling_network([10.0, 40.0, 90.0, 200.0]; extra_dims = (:contingency => 2,))

        cold = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        warm = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                    warm_start = true))
        @test warm["objective"] ≈ cold["objective"] rtol = 1e-6

        # the hand-over is keyed by the source network index, so it lands on the
        # right contingency of the right hour rather than on the right local index
        nm = instantiate_model(window(data, :time, 1:2), RedispatchProblem, LPFFormulation)
        quiet(() -> optimize_model!(nm, OPTIMIZER))
        kept   = window_indices(data, :time, 1:2)
        values = _HPM._overlap_values(nm, kept, 1)

        for (n, key, idx) in keys(values)
            @test coordinates(data, n).time == 2       # only the overlapping hour
        end
        @test length(unique(coordinates(data, n).contingency for (n, _, _) in keys(values))) == 2
    end

    @testset "each window is built in a model of its own" begin
        # distinct prices, so the windows are not tied and two rolls that took
        # different paths are comparable, see the tied case above
        data = rolling_network([10.0, 40.0, 90.0, 200.0])
        plain = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))

        # `new_model` is a constructor, called once per window
        built  = Ref(0)
        result = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                      new_model = () -> (built[] += 1; JuMP.Model())))
        @test built[] == length(result["horizon"]["window"]) == 4
        @test result["objective"] ≈ plain["objective"] rtol = 1e-6

        # handing it a model rather than a constructor would give every window the
        # same one, so it is refused rather than silently shared
        err = try
            solve_rolling_horizon(data, RedispatchProblem, LPFFormulation, OPTIMIZER;
                                  horizon = 2, jump_model = JuMP.Model())
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("new_model", err.msg)

        # a direct model carries its own optimizer and reaches the same answer
        direct = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                      new_model = () -> begin
                                          m = JuMP.direct_model(Ipopt.Optimizer())
                                          JuMP.set_silent(m)
                                          m
                                      end))
        @test direct["termination_status"] == JuMP.LOCALLY_SOLVED
        @test direct["objective"] ≈ result["objective"] rtol = 1e-6
    end

    @testset "reuse and warm_start do not change the answer, in any combination" begin
        # distinct prices, so every window has one answer and the rolls are
        # comparable, see the tied case above
        data = rolling_network([10.0, 40.0, 90.0, 200.0])

        for F in (LPFFormulation, IVRFormulation)
            built = quiet(() -> solve_rd(data, F, OPTIMIZER; horizon = 2, step = 1))

            # `reuse` speaks to the building and `warm_start` to the solving, so
            # they compose — and each of the four has to reach the same place.
            # The hand-over takes a different route under `reuse`, within one
            # model rather than between two, which is why all four are checked
            for reuse in (false, true), warm_start in (false, true)
                (reuse || warm_start) || continue
                result = quiet(() -> solve_rd(data, F, OPTIMIZER; horizon = 2, step = 1,
                                              reuse, warm_start))

                @test result["termination_status"] == built["termination_status"]
                @test result["objective"] ≈ built["objective"] rtol = 1e-6
                for n in 1:4, key in ("p_gen", "p_gen_up", "p_gen_dn")
                    @test nw_solution(result, n)["unit"]["2"][key] ≈
                          nw_solution(built, n)["unit"]["2"][key] atol = 1e-5
                end
                # the battery carried its state across the windows either way
                @test nw_solution(result, 4)["unit"]["4"]["e_stor"] ≈
                      nw_solution(built, 4)["unit"]["4"]["e_stor"] atol = 1e-5
            end

            # one model served the windows that had the same shape; the short one
            # at the end has fewer indices and cannot
            reused = quiet(() -> solve_rd(data, F, OPTIMIZER; horizon = 2, step = 1,
                                          reuse = true))
            @test reused["horizon"]["built"] < built["horizon"]["built"]
        end
    end

    @testset "a priced overload survives a roll on one model" begin
        # relieving a per unit costs the dear generator plus the cheap one it
        # displaces, so 20, 50, 100 and 210 across the four steps. A price of 150
        # sits between the last two, which makes the battery worth a different
        # amount in every step — a price that tied two of them would leave the
        # roll a choice, and then reuse and rebuild could differ while both were
        # right, see the tied window above
        data = rolling_network([10.0, 40.0, 90.0, 200.0])
        rd   = Redispatch(; overload = 150.0)

        for F in (LPFFormulation, IVRFormulation)
            built = quiet(() -> solve_rd(data, F, OPTIMIZER;
                                         horizon = 2, step = 1, redispatch = rd))
            @test built["termination_status"] == JuMP.LOCALLY_SOLVED

            reused = quiet(() -> solve_rd(data, F, OPTIMIZER; horizon = 2, step = 1,
                                          redispatch = rd, reuse = true, warm_start = true))
            @test reused["objective"] ≈ built["objective"] rtol = 1e-6
            for n in 1:4
                @test nw_solution(reused, n)["edge"]["1"]["s_ovl"] ≈
                      nw_solution(built, n)["edge"]["1"]["s_ovl"] atol = 1e-5
            end

            # one model really did serve several windows
            @test reused["horizon"]["built"] < built["horizon"]["built"]
        end

        # only the dearest step is worth overloading, which is the whole point:
        # the roll reports a violation there instead of paying 210 to avoid it
        priced = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                      horizon = 2, step = 1, redispatch = rd))
        @test sum(nw_solution(priced, n)["edge"]["1"]["s_ovl"] for n in 1:4) > 1e-4
    end

    @testset "a roll groups its steps the way the problem did" begin
        # four steps in two days: a window cut from hours 2 to 3 straddles the
        # boundary, and has to keep the days the problem stated rather than
        # renumber its own
        data = rolling_network([10.0, 40.0, 90.0, 200.0])
        dim_meta(dimension(data), :time)[:period_length] = 2

        @test period_ids(data, 1) == [1, 2]
        @test period_ids(data, 3) == [3, 4]

        w = window(data, :time, 2:3)
        @test period_id(w, 1) == 1 && period_id(w, 2) == 2
        @test period_ids(w, 1) == [1]
        @test period_ids(w, 2) == [2]

        # the roll still reaches the answer it reaches without any grouping,
        # since nothing in this problem is written per period yet
        grouped = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                       horizon = 2, step = 1))
        plain   = quiet(() -> solve_rd(rolling_network([10.0, 40.0, 90.0, 200.0]),
                                       LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        @test grouped["objective"] ≈ plain["objective"] rtol = 1e-6
    end

    @testset "a model is rebuilt where the shape changes" begin
        # the branch is unlimited at the third step, which writes no rating there
        # and so gives that window a different shape, see `same_structure`
        dim  = Dimension(:time => 6)
        net  = network(rolling_network([10.0, 40.0, 90.0, 200.0, 30.0, 60.0]))
        net.edge[1] = Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1,
                             s_max = nw_vector(dim, [0.5, 0.5, Inf, 0.5, 0.5, 0.5]))
        data = NetworkData(Network(net.node, net.edge, net.unit; dim))

        built  = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1))
        reused = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER; horizon = 2, step = 1,
                                      reuse = true))

        @test reused["objective"] ≈ built["objective"] rtol = 1e-6
        # it did reuse, but not blindly: the windows spanning the unlimited step
        # forced a rebuild rather than being updated into the wrong shape
        @test 1 < reused["horizon"]["built"] < built["horizon"]["built"]
    end

    @testset "update_model! refuses data of another shape" begin
        data = rolling_network()
        nm   = instantiate_model(window(data, :time, 1:2), RedispatchProblem, LPFFormulation)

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
        data = rolling_network()
        nm   = instantiate_model(window(data, :time, 1:2), RedispatchProblem, LPFFormulation)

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

    @testset "the result reports what each window covered" begin
        data   = rolling_network()
        result = quiet(() -> solve_rolling_horizon(data, RedispatchProblem, LPFFormulation,
                                                   OPTIMIZER; horizon = 3, step = 1))
        windows = result["horizon"]["window"]

        @test result["horizon"]["horizon"] == 3
        @test result["horizon"]["step"] == 1
        @test length(windows) == 4

        @test [w["first"] for w in windows] == [1, 2, 3, 4]
        @test [w["last"]  for w in windows] == [3, 4, 4, 4]   # the tail sees less ahead
        @test [w["committed"] for w in windows] == [[1], [2], [3], [4]]

        # a window's own objective prices its lookahead too, so it is not the
        # committed cost and the two are reported apart
        @test all(haskey(w, "objective") for w in windows)
        @test result["solve_time"] ≈ sum(w["solve_time"] for w in windows)
    end

    @testset "a roll pays for the periods it closes whole" begin
        # solved in one piece the two periods cost 25 each
        whole = quiet(() -> solve_rd(peak_rolling_network(), LPFFormulation, OPTIMIZER;
                                     redispatch = peak_only()))
        @test whole["objective"] ≈ 50.0 atol = 1e-4

        # a window that sees a whole period and commits it reports the same
        rolled = quiet(() -> solve_rd(peak_rolling_network(), LPFFormulation, OPTIMIZER;
                                      redispatch = peak_only(), horizon = 2, step = 2))
        @test rolled["horizon"]["closed"] == 2
        @test rolled["objective"] ≈ 50.0 atol = 1e-4
    end

    @testset "a roll that never closes a period charges none of it, and says so" begin
        # committing one hour of a two hour period closes nothing: the peak is in
        # every window's own objective and in none of the cost the roll reports,
        # which is the honest answer — a peak is not a rate and cannot be prorated
        rolled = @test_logs (:warn,) match_mode = :any solve_rd(
            peak_rolling_network(), LPFFormulation, OPTIMIZER;
            redispatch = peak_only(), horizon = 2, step = 1)

        @test rolled["horizon"]["closed"] == 0
        @test rolled["objective"] ≈ 0.0 atol = 1e-4

        # nothing warns where there is no peak to leave unpriced
        @test rolled["termination_status"] == JuMP.LOCALLY_SOLVED
        quiet(() -> solve_rd(peak_rolling_network(), LPFFormulation, OPTIMIZER;
                             redispatch = Redispatch(; overload = 500.0),
                             horizon = 2, step = 1))
    end


    # The battery starts on 0.4 and is asked to hand back 0.2, so only half of it
    # is spendable — and, being unable to charge, it can only spend it once. The
    # dear step is the last, which is where it goes:
    #
    #   20 + 10(0.5) + 10(0.5) + 10(0.5) + 200(0.5 - 0.2) = 95
    @testset "only the window that closes the horizon carries the energy target" begin
        whole = quiet(() -> solve_rd(rolling_network(; energy_final = 0.2),
                                     LPFFormulation, OPTIMIZER))
        @test whole["objective"] ≈ 95.0 atol = 1e-4
        @test nw_solution(whole, 4)["unit"]["4"]["e_stor"] ≈ 0.2 atol = 1e-6

        # rolled with the whole horizon in view, the roll reproduces it exactly:
        # the three windows that do not reach the end hold their energy rather
        # than being asked to arrive at 0.2 three times over
        rolled = quiet(() -> solve_rd(rolling_network(; energy_final = 0.2),
                                      LPFFormulation, OPTIMIZER; horizon = 4, step = 1))
        @test rolled["objective"] ≈ 95.0 atol = 1e-4
        @test discharge(rolled, 1:3) ≈ [0.0, 0.0, 0.0] atol = 1e-6
        @test discharge(rolled, 4:4) ≈ [0.2] atol = 1e-6
        @test nw_solution(rolled, 4)["unit"]["4"]["e_stor"] ≈ 0.2 atol = 1e-6
    end

    @testset "a lookahead too short to see a target can walk past it" begin
        # two steps of lookahead cannot see the dear step, so the first window
        # spends the battery in the cheap one — and the window that does carry
        # the target is then asked for energy that is gone. The fix is a longer
        # lookahead, not a target pinned into every window: that is the stitching
        # this package has `initial_state` instead of.
        rolled = solve_rd(rolling_network(; energy_final = 0.2), LPFFormulation, OPTIMIZER;
                          horizon = 2, step = 2)

        @test rolled["termination_status"] != JuMP.LOCALLY_SOLVED
    end

end
