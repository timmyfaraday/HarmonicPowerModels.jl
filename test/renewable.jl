################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/renewable.jl                                                          #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

# A renewable is the generator whose output is given and whose only action is to
# give some of it up, at a price per level. Every number below is worked out by
# hand on a one node system, so nothing a component does can hide behind the
# network: a generator that is free to move within `[0, 5]` at 10 per per unit,
# a load of 0.4, and a renewable of 1.0 that can only be used or curtailed.

"""
A one node system with a generator of capability `[0, pmax]` at a linear
`price`, a load of `pd`, and the units `extra` adds.
"""
function ren_node(; dim::Dimension = Dimension(), pd = 0.4, pmax = 5.0, price = 10.0,
                    extra::Dict{Int,AbstractUnit} = Dict{Int,AbstractUnit}())
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0))
    E = Dict{Int,AbstractEdge}()
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = pmax, q_min = -5.0, q_max = 5.0,
                       c = [0.0, price]),
        2 => FixedLoad(; id = 2, node = 1, p_set = pd, q_set = 0.0))
    merge!(U, extra)

    return NetworkData(Network(I, E, U; dim); name = "renewable", s_base_mva = 100.0)
end

"a one node system whose third unit is `unit`"
ren_node(unit::AbstractUnit; kwargs...) =
    ren_node(; kwargs..., extra = Dict{Int,AbstractUnit}(3 => unit))

"""
Two nodes and a branch that carries 0.5, with the renewable behind it and the load
and the generator in front of it. The market runs the renewable flat out, which the
branch cannot carry, and relieving that costs the renewable what it gives up and the
generator what it replaces it with. With `parallel` there is a second branch, taken
out of service by the second contingency.
"""
function ren_line(renewable::AbstractUnit; dim::Dimension = Dimension(), parallel::Bool = false,
                  market = 0.0)
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5))
    parallel && (E[2] = Branch(; id = 2, terminals = [1, 2], r = 0.0, x = 0.1, s_max = 0.5,
                               status = nw_vector(dim, (n, c) -> n == 1)))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = market, c = [0.0, 10.0]),
        2 => FixedLoad(; id = 2, node = 1, p_set = 1.0, q_set = 0.0),
        3 => renewable)

    return NetworkData(Network(I, E, U; dim); name = "renewable line", s_base_mva = 100.0)
end

const REN_HIGHS = JuMP.optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)

@testset "renewable" begin

    @testset "it is a registered generator" begin
        @test Renewable <: AbstractGenerator
        @test Renewable in unit_types()
        @test component_types()["Renewable"] === Renewable
    end

    @testset "it has no action until a price is given" begin
        r = Renewable(; id = 1, node = 1, p_set = 1.0)

        @test isempty(r.c_curt)
        @test isempty(r.p_curt_max)
        @test r.status == true

        # a level without a limit of its own is limited by the output itself
        r = Renewable(; id = 1, node = 1, p_set = 1.0, c_curt = [100.0, 500.0])
        @test r.p_curt_max == [Inf, Inf]

        # `Inf` is a limit like any other
        @test Renewable(; id = 1, node = 1, p_set = 1.0, c_curt = [100.0, 500.0],
                          p_curt_max = [0.3, Inf]) isa Renewable
    end

    @testset "what no model can use is refused" begin
        make(; kwargs...) = Renewable(; id = 1, node = 1, p_set = 1.0, kwargs...)

        # the output is a non-negative number
        @test_throws ArgumentError make(p_set = -0.1)
        @test_throws ArgumentError make(p_set = Inf)
        @test_throws ArgumentError make(p_set = NaN)
        @test_throws ArgumentError make(q_set = Inf)
        @test_throws ArgumentError make(q_min = 0.5, q_max = -0.5)
        @test_throws ArgumentError make(q_min = NaN)

        # a price is a cost, finite, and the levels come cheap to dear: curtailing
        # the dear level first would never be what a price list means
        @test_throws ArgumentError make(c_curt = [-1.0])
        @test_throws ArgumentError make(c_curt = [Inf])
        @test_throws ArgumentError make(c_curt = [500.0, 100.0])
        @test make(c_curt = [100.0, 100.0]) isa Renewable          # equal is not descending

        # one limit per level, none negative, none above the output
        @test_throws ArgumentError make(c_curt = [100.0, 500.0], p_curt_max = [0.3])
        @test_throws ArgumentError make(c_curt = [100.0], p_curt_max = [-0.1])
        @test_throws ArgumentError make(c_curt = [100.0], p_curt_max = [NaN])
        @test_throws ArgumentError make(c_curt = [100.0], p_curt_max = [1.2])
        @test_throws ArgumentError make(p_curt_max = [0.3])        # a limit of no level

        # the output may vary over the index, and the limit is held to it everywhere
        dim = Dimension(:time => 3)
        @test_throws ArgumentError make(p_set = nw_vector(dim, :time, [1.0, 0.2, 1.0]),
                                        c_curt = [100.0], p_curt_max = [0.5])
        @test make(p_set = nw_vector(dim, :time, [1.0, 0.2, 1.0]),
                   c_curt = [100.0], p_curt_max = [Inf]) isa Renewable

        # and the number of levels does not
        @test_throws ArgumentError make(
            c_curt = nw_vector(dim, (n, c) -> n == 2 ? [100.0] : [100.0, 500.0]))
    end

    @testset "a power flow curtails nothing" begin
        for F in (IVRFormulation, LPFFormulation)
            r  = Renewable(; id = 3, node = 1, p_set = 0.3, c_curt = [500.0])
            nm = instantiate_model(ren_node(r), LoadFlowProblem, F)

            @test !haskey(_HPM.var(nm), :p_curt)
            @test isempty(filter(k -> k[2] === :cstr_unit_limit,
                                 collect(keys(_HPM.registered_constraints(nm)))))

            # and holds the output, at the reference node too, where it never closes
            # the balance: the generator does, with what the renewable leaves
            result = quiet(() -> solve_lf(ren_node(r), F, OPTIMIZER))
            sol    = nw_solution(result, 1)["unit"]
            @test sol["3"]["p_gen"]  ≈ 0.3 atol = 1e-6
            @test sol["3"]["p_unit"] ≈ 0.3 atol = 1e-6
            @test sol["1"]["p_gen"]  ≈ 0.1 atol = 1e-6
            @test !haskey(sol["3"], "p_curt")
        end
    end

    @testset "a power flow holds the reactive output at q_set" begin
        r      = Renewable(; id = 3, node = 1, p_set = 0.3, q_set = 0.1)
        result = quiet(() -> solve_lf(ren_node(r), IVRFormulation, OPTIMIZER))
        sol    = nw_solution(result, 1)["unit"]

        @test sol["3"]["q_gen"] ≈ 0.1 atol = 1e-6
        @test sol["1"]["q_gen"] ≈ -0.1 atol = 1e-6              # the generator closes it
    end

    @testset "what it cannot place is curtailed at the price" begin
        r      = Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [500.0])
        result = solve_opf(ren_node(r), LPFFormulation, OPTIMIZER)

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED ||
              result["termination_status"] == JuMP.OPTIMAL

        sol = nw_solution(result, 1)["unit"]
        @test sol["3"]["p_gen"]    ≈ 0.4 atol = 1e-6            # all the load, free of charge
        @test sol["3"]["p_unit"]   ≈ 0.4 atol = 1e-6
        @test sol["3"]["p_curt"]   ≈ 0.6 atol = 1e-6            # the rest is given up
        @test sol["3"]["p_curt_1"] ≈ 0.6 atol = 1e-6
        @test sol["1"]["p_gen"]    ≈ 0.0 atol = 1e-6            # the generator never starts

        # 500 · 0.6 of curtailment, and nothing for the 0.4 that was used
        @test result["objective"] ≈ 300.0 atol = 1e-4
    end

    @testset "it is used in full where there is room for it" begin
        r      = Renewable(; id = 3, node = 1, p_set = 0.3, c_curt = [500.0])
        result = solve_opf(ren_node(r), LPFFormulation, OPTIMIZER)

        sol = nw_solution(result, 1)["unit"]
        @test sol["3"]["p_curt"] ≈ 0.0 atol = 1e-6
        @test sol["3"]["p_gen"]  ≈ 0.3 atol = 1e-6
        @test sol["1"]["p_gen"]  ≈ 0.1 atol = 1e-6              # the generator fills the gap

        # 10 · 0.1 of generation
        @test result["objective"] ≈ 1.0 atol = 1e-4
    end

    @testset "curtailment goes through the levels cheap to dear" begin
        r      = Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [100.0, 500.0],
                             p_curt_max = [0.3, Inf])
        result = solve_opf(ren_node(r), LPFFormulation, OPTIMIZER)

        sol = nw_solution(result, 1)["unit"]
        @test sol["3"]["p_curt_1"] ≈ 0.3 atol = 1e-6            # the cheap level to its limit
        @test sol["3"]["p_curt_2"] ≈ 0.3 atol = 1e-6            # then the dear one for the rest
        @test sol["3"]["p_curt"]   ≈ 0.6 atol = 1e-6
        @test sol["3"]["p_gen"]    ≈ 0.4 atol = 1e-6

        # 100 · 0.3 plus 500 · 0.3
        @test result["objective"] ≈ 180.0 atol = 1e-4

        # as a share of the output the limits are the same ones
        ratio = parse_tables(
            node = (id = [1], type = ["REF"], v_magn_set = [1.0]),
            edge = (id = Int[], component = String[], terminals = Vector{Int}[]),
            unit = (id        = [1, 2, 3],
                    component = ["Generator", "FixedLoad", "Renewable"],
                    node      = [1, 1, 1],
                    p_max     = [5.0, missing, missing],
                    q_min     = [-5.0, missing, missing],
                    q_max     = [5.0, missing, missing],
                    p_set     = [missing, 0.4, 1.0],
                    q_set     = [missing, 0.0, missing],
                    c         = [[0.0, 10.0], missing, missing],
                    c_curt    = [missing, missing, [100.0, 500.0]],
                    f_curt    = [missing, missing, [0.3, 0.7]]))
        @test units(network(ratio))[3].p_curt_max ≈ [0.3, 0.7]
        @test solve_opf(ratio, LPFFormulation, OPTIMIZER)["objective"] ≈ 180.0 atol = 1e-4
    end

    @testset "the levels are bounded variables, and a row where one can overshoot" begin
        r  = Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [100.0, 500.0],
                         p_curt_max = [0.3, Inf])
        nm = instantiate_model(ren_node(r), OptimalPowerFlowProblem, LPFFormulation)

        # a limit that is `Inf` follows the output, so every level has a bound
        @test JuMP.lower_bound(_HPM.var(nm, :p_curt, (3, 1))) == 0.0
        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (3, 1))) == 0.3
        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (3, 2))) == 1.0

        # two levels can add up to more than there is, so they share a row
        @test (1, :cstr_unit_limit, 3) in keys(_HPM.registered_constraints(nm))

        # one cannot
        one = instantiate_model(
            ren_node(Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [500.0])),
            OptimalPowerFlowProblem, LPFFormulation)
        @test JuMP.upper_bound(_HPM.var(one, :p_curt, (3, 1))) == 1.0
        @test isempty(filter(k -> k[2] === :cstr_unit_limit,
                             collect(keys(_HPM.registered_constraints(one)))))

        # and the objective stays linear
        @test JuMP.objective_function_type(nm.model) == JuMP.AffExpr
    end

    @testset "an unbounded level follows the output over the index" begin
        dim = Dimension(:time => 2)
        r   = Renewable(; id = 3, node = 1, c_curt = [500.0],
                          p_set = nw_vector(dim, :time, [1.0, 0.2]))
        nm  = instantiate_model(ren_node(r; dim), OptimalPowerFlowProblem, LPFFormulation)

        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (3, 1); nw = 1)) == 1.0
        @test JuMP.upper_bound(_HPM.var(nm, :p_curt, (3, 1); nw = 2)) == 0.2
    end

    @testset "a unit out of service has no levels" begin
        off = Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [500.0], status = false)
        on  = Renewable(; id = 4, node = 1, p_set = 1.0, c_curt = [500.0])
        nm  = instantiate_model(
            ren_node(; extra = Dict{Int,AbstractUnit}(3 => off, 4 => on)),
            OptimalPowerFlowProblem, LPFFormulation)

        @test haskey(_HPM.var(nm, :p_curt), (4, 1))
        @test !haskey(_HPM.var(nm, :p_curt), (3, 1))
    end

    @testset "the reactive output is free within its limits, and costs nothing" begin
        r  = Renewable(; id = 3, node = 1, p_set = 1.0, q_min = -0.2, q_max = 0.2,
                         c_curt = [500.0])
        nm = instantiate_model(ren_node(r), OptimalPowerFlowProblem, IVRFormulation)

        @test JuMP.lower_bound(_HPM.var(nm, :q_gen, 3)) == -0.2
        @test JuMP.upper_bound(_HPM.var(nm, :q_gen, 3)) == 0.2

        # a linearized formulation has none
        lin = instantiate_model(ren_node(r), OptimalPowerFlowProblem, LPFFormulation)
        @test !haskey(_HPM.var(lin), :q_gen)

        result = quiet(() -> solve_opf(ren_node(r), IVRFormulation, OPTIMIZER))
        @test result["objective"] ≈ 300.0 atol = 1e-3
        @test nw_solution(result, 1)["unit"]["3"]["p_curt"] ≈ 0.6 atol = 1e-4
    end

    @testset "what it costs is what it gives up, in both problems" begin
        r  = Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [100.0, 500.0],
                         p_curt_max = [0.3, Inf])
        nm = instantiate_model(ren_node(r), OptimalPowerFlowProblem, LPFFormulation)

        @test JuMP.coefficient(dispatch_cost(nm, Renewable, 3; nw = 1),
                               _HPM.var(nm, :p_curt, (3, 1))) ≈ 100.0
        @test JuMP.coefficient(dispatch_cost(nm, Renewable, 3; nw = 1),
                               _HPM.var(nm, :p_curt, (3, 2))) ≈ 500.0

        # it has no market schedule to move away from, so every per unit it gives up
        # is the intervention itself
        rd = instantiate_model(ren_line(r), RedispatchProblem, LPFFormulation)
        @test JuMP.coefficient(redispatch_cost(rd, Renewable, 3; nw = 1),
                               _HPM.var(rd, :p_curt, (3, 2))) ≈ 500.0

        # and one that curtails nothing costs nothing
        free = instantiate_model(ren_node(Renewable(; id = 3, node = 1, p_set = 1.0)),
                                 OptimalPowerFlowProblem, LPFFormulation)
        @test dispatch_cost(free, Renewable, 3; nw = 1) == 0.0
    end

    @testset "a redispatch curtails what the branch cannot carry" begin
        r      = Renewable(; id = 3, node = 2, p_set = 1.0, c_curt = [20.0])
        result = quiet(() -> solve_rd(ren_line(r), LPFFormulation, OPTIMIZER;
                                      redispatch = Redispatch(; monitored = [1])))

        sol = nw_solution(result, 1)["unit"]
        @test sol["3"]["p_curt"]   ≈ 0.5 atol = 1e-6            # half of it cannot get out
        @test sol["1"]["p_gen_up"] ≈ 0.5 atol = 1e-6            # and the generator replaces it

        # the market ran the renewable flat out, curtailing is moving down, and the
        # renewable has no way up
        @test sol["3"]["p_gen_mkt"] == 1.0
        @test sol["3"]["p_gen_dn"] ≈ 0.5 atol = 1e-6
        @test sol["3"]["p_gen_up"] == 0.0

        # 20 · 0.5 of curtailment plus 10 · 0.5 of the generator moving up
        @test result["objective"] ≈ 15.0 atol = 1e-4
    end

    @testset "a preventive curtailment holds across the contingencies" begin
        dim = Dimension(:contingency => 2)
        r   = Renewable(; id = 3, node = 2, p_set = 1.0, c_curt = [20.0])
        data = ren_line(r; dim, parallel = true)

        nm = instantiate_model(data, RedispatchProblem, LPFFormulation)
        @test redispatch_controls(nm, Renewable) == (:p_curt,)

        # the volume of every level is what is held
        @test (:unit, (3, 1), :p_curt, 2) in held_controls(nm)
        @test (:unit, (3, 1), :p_curt, 1) ∉ held_controls(nm)

        # preventive: one curtailment serves both states, so what the outage needs
        # is curtailed in the base case too, and paid for in both
        preventive = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                          redispatch = Redispatch(; monitored = [1, 2])))
        @test nw_solution(preventive, 1)["unit"]["3"]["p_curt"] ≈
              nw_solution(preventive, 2)["unit"]["3"]["p_curt"] atol = 1e-6
        @test nw_solution(preventive, 2)["unit"]["3"]["p_curt"] ≈ 0.5 atol = 1e-6
        @test preventive["objective"] ≈ 15.0 atol = 1e-4        # 15 in each of two states, half each

        # corrective: only the state that needs it curtails, and only it pays
        corrective = quiet(() -> solve_rd(data, LPFFormulation, OPTIMIZER;
                                          redispatch = Redispatch(; monitored = [1, 2],
                                                                    control = :corrective)))
        @test nw_solution(corrective, 1)["unit"]["3"]["p_curt"] ≈ 0.0 atol = 1e-6
        @test nw_solution(corrective, 2)["unit"]["3"]["p_curt"] ≈ 0.5 atol = 1e-6
        @test corrective["objective"] ≈ 7.5 atol = 1e-4
        @test corrective["objective"] < preventive["objective"]
    end

    @testset "a renewable that is lost is a measure only if it has levels" begin
        dim = Dimension(:contingency => 2)
        lost(; kw...) = Renewable(; id = 3, node = 2, p_set = 1.0,
                                    status = nw_vector(dim, (n, c) -> n == 1), kw...)

        # one that has none holds nothing, so there is nothing for an outage to break
        @test instantiate_model(ren_line(lost(); dim, parallel = true), RedispatchProblem,
                                LPFFormulation) isa NetworkModel

        # one that has some is a preventive measure it cannot take in the state it is lost in
        @test_throws ArgumentError instantiate_model(
            ren_line(lost(c_curt = [20.0]); dim, parallel = true), RedispatchProblem, LPFFormulation)
    end

    @testset "a levelled curtailment is held level by level" begin
        dim = Dimension(:contingency => 2)
        r   = Renewable(; id = 3, node = 2, p_set = 1.0, c_curt = [10.0, 30.0],
                          p_curt_max = [0.2, Inf])
        nm  = instantiate_model(ren_line(r; dim, parallel = true), RedispatchProblem,
                                LPFFormulation)

        @test (:unit, (3, 1), :p_curt, 2) in held_controls(nm)
        @test (:unit, (3, 2), :p_curt, 2) in held_controls(nm)
    end

    @testset "it is what a generator that can only back off is, to the cent" begin
        # a renewable is a generator with nothing below it, which is the system an
        # operator would have written without this type; both have to agree
        avail = [1.0, 0.8, 0.5, 0.2, 0.0, 0.6]
        load  = [0.4, 0.5, 0.9, 0.4, 0.3, 0.2]
        dim   = Dimension(:time => length(avail))
        nws   = nw_vector(dim, :time, load)

        ren = Renewable(; id = 3, node = 1, c_curt = [40.0],
                          p_set = nw_vector(dim, :time, avail))
        emu = Generator(; id = 3, node = 1, p_min = 0.0, q_min = -5.0, q_max = 5.0,
                          p_max = nw_vector(dim, :time, avail),
                          c = nw_vector(dim, (n, c) -> [40.0 * avail[n], -40.0]))

        solve(unit) = solve_opf(ren_node(unit; dim, pd = nws), LPFFormulation, REN_HIGHS)
        a, b = solve(ren), solve(emu)

        @test a["termination_status"] == JuMP.OPTIMAL
        @test b["termination_status"] == JuMP.OPTIMAL
        @test a["objective"] ≈ b["objective"] rtol = 1e-9

        # 40 · (0.6 + 0.3 + 0.4) of curtailment plus 10 · (0.4 + 0.2 + 0.3) of generation
        @test a["objective"] ≈ 61.0 atol = 1e-6

        for n in 1:length(avail)
            @test nw_solution(a, n)["unit"]["3"]["p_gen"] ≈
                  nw_solution(b, n)["unit"]["3"]["p_gen"] atol = 1e-7
            @test nw_solution(a, n)["unit"]["3"]["p_curt"] ≈
                  avail[n] - nw_solution(b, n)["unit"]["3"]["p_gen"] atol = 1e-7
        end
    end

    @testset "a redispatch of it is a redispatch of a generator that can only back off" begin
        avail = [1.0, 0.8, 0.4, 0.5]
        dim   = Dimension(:time => length(avail))
        rd    = Redispatch(; monitored = [1])

        ren = Renewable(; id = 3, node = 2, c_curt = [20.0],
                          p_set = nw_vector(dim, :time, avail))
        emu = Generator(; id = 3, node = 2, p_min = 0.0, q_min = -5.0, q_max = 5.0,
                          p_set = nw_vector(dim, :time, avail),
                          p_max = nw_vector(dim, :time, avail),
                          c = [0.0], c_up = 0.0, c_dn = 20.0)

        # the generator behind the branch is the market's answer to the same profile
        market = nw_vector(dim, :time, 1.0 .- avail)
        a = solve_rd(ren_line(ren; dim, market), LPFFormulation, REN_HIGHS; redispatch = rd)
        b = solve_rd(ren_line(emu; dim, market), LPFFormulation, REN_HIGHS; redispatch = rd)

        @test a["termination_status"] == JuMP.OPTIMAL
        @test a["objective"] ≈ b["objective"] rtol = 1e-9

        # (20 + 10) · (0.5 + 0.3) at the two steps that overload the branch
        @test a["objective"] ≈ 24.0 atol = 1e-6
    end

    @testset "a roll updates its curtailment in place" begin
        avail = [1.0, 0.8, 0.4, 0.5]
        dim   = Dimension(:time => length(avail))
        rd    = Redispatch(; monitored = [1])
        ren   = Renewable(; id = 3, node = 2, c_curt = [10.0, 20.0], p_curt_max = [0.2, Inf],
                            p_set = nw_vector(dim, :time, avail))
        data  = ren_line(ren; dim, market = nw_vector(dim, :time, 1.0 .- avail))

        # no step couples to another, so a window of two committing one is the whole problem,
        # whether each is built or the first is updated into the next
        whole  = solve_rd(data, LPFFormulation, REN_HIGHS; redispatch = rd)
        built  = solve_rd(data, LPFFormulation, REN_HIGHS; redispatch = rd, horizon = 2, step = 1)
        reused = solve_rd(data, LPFFormulation, REN_HIGHS; redispatch = rd, horizon = 2, step = 1,
                          reuse = true)

        # 10 · 0.2 + 20 · 0.3 of curtailment and 10 · 0.5 of the generator at the first step,
        # 10 · 0.2 + 20 · 0.1 and 10 · 0.3 at the second
        @test whole["objective"] ≈ 13.0 + 7.0 atol = 1e-6
        @test built["objective"] ≈ whole["objective"] rtol = 1e-9
        @test reused["objective"] ≈ whole["objective"] rtol = 1e-9
        @test reused["horizon"]["built"] < built["horizon"]["built"]
    end

    @testset "a ratio is read as a share of the output" begin
        node = (id = [1], type = ["REF"], v_magn_set = [1.0])
        edge = (id = Int[], component = String[], terminals = Vector{Int}[])
        unit = (id        = [1, 2, 3],
                component = ["Generator", "FixedLoad", "Renewable"],
                node      = [1, 1, 1],
                p_set     = [missing, 0.4, 1.0],
                c_curt    = [missing, missing, [100.0, 500.0]],
                f_curt    = [missing, missing, [0.3, 0.7]])

        net = network(parse_tables(; node, edge, unit))
        @test units(net)[3].p_curt_max ≈ [0.3, 0.7]

        # a share of an output that varies is a limit that varies with it
        data = parse_tables(; node, edge, unit,
            dimension = (name = fill("time", 2), coordinate = [1, 2]),
            profile   = (family = fill("unit", 2), id = fill(3, 2), field = fill("p_set", 2),
                         nw = [1, 2], value = [1.0, 0.5]))
        dim = dimension(data)
        r   = units(network(data))[3]
        @test nw_value(dim, r.p_curt_max, 1) ≈ [0.3, 0.7]
        @test nw_value(dim, r.p_curt_max, 2) ≈ [0.15, 0.35]

        # one way of giving the limit at a time
        both = merge(unit, (p_curt_max = [missing, missing, [0.3, Inf]],))
        @test_throws ArgumentError parse_tables(; node, edge, unit = both)

        # and only a type that has a share to give it to
        wrong = merge(unit, (f_curt = [[0.3], missing, missing],))
        @test_throws ArgumentError parse_tables(; node, edge, unit = wrong)
    end

    @testset "a storage unit reads what a renewable pays to give up" begin
        lossy(; kw...) = Storage(; id = 4, node = 1, e_max = 0.5, e_init = 0.0, p_chg_max = 0.2,
                                   p_dch_max = 0.2, η_chg = 0.9, η_dch = 0.9, kw...)
        built(r; kw...) = instantiate_model(
            ren_node(; dim = Dimension(:time => 2),
                       extra = Dict{Int,AbstractUnit}(3 => r, 4 => lossy(; kw...))),
            OptimalPowerFlowProblem, LPFFormulation)

        # a node that pays to have energy taken off, and a lossy battery that pays
        # nothing to cycle, which is the case the warning is for
        @test_logs (:warn, r"storage 4") match_mode = :any built(
            Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [100.0, 500.0]))

        # a renewable that has no price takes nothing off, and one with no output has nothing to
        @test_logs min_level = Logging.Warn built(Renewable(; id = 3, node = 1, p_set = 1.0))
        @test_logs min_level = Logging.Warn built(
            Renewable(; id = 3, node = 1, p_set = 0.0, c_curt = [500.0]))

        # a battery paid 45 to cycle is covered by a price of 100 (the line is 21), not by one of 500
        # (105.6): the second level is reached only where the first cannot take all of the output
        @test_logs min_level = Logging.Warn built(
            Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [100.0, 500.0]); c_dch = 50.0)
        @test_logs (:warn, r"storage 4") match_mode = :any built(
            Renewable(; id = 3, node = 1, p_set = 1.0, c_curt = [100.0, 500.0], p_curt_max = [0.3, Inf]);
            c_dch = 50.0)
    end

    @testset "the dearest level a renewable can reach" begin
        dearest(r) = _HPM._dearest_level(r.c_curt, r.p_curt_max, r.p_set)
        make(; kw...) = Renewable(; id = 1, node = 1, kw...)

        @test dearest(make(p_set = 1.0, c_curt = [100.0, 500.0], p_curt_max = [0.3, Inf])) == 500.0
        @test dearest(make(p_set = 1.0, c_curt = [100.0, 500.0], p_curt_max = [0.3, 0.7])) == 500.0

        # a level that takes all there is leaves the dearer ones idle, as does an output of zero
        @test dearest(make(p_set = 1.0, c_curt = [100.0, 500.0])) == 100.0
        @test dearest(make(p_set = 1.0, c_curt = [100.0, 500.0], p_curt_max = [1.0, Inf])) == 100.0
        @test dearest(make(p_set = 0.0, c_curt = [500.0])) == 0.0
        @test dearest(make(p_set = 1.0)) == 0.0

        # over the network index a level counts if it is reached at any of them
        dim = Dimension(:time => 2)
        @test dearest(make(p_set = nw_vector(dim, :time, [0.1, 1.0]), c_curt = [100.0, 500.0],
                           p_curt_max = [0.1, Inf])) == 500.0
        @test dearest(make(p_set = nw_vector(dim, :time, [0.1, 0.1]), c_curt = [100.0, 500.0],
                           p_curt_max = [0.1, Inf])) == 100.0
    end
end
