################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/solution_tables.jl                                                    #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

# `solution_tables` is a view over the same kind of `result` every other test
# file already solves for, so this file solves nothing new: it reuses
# `radial_network` and `meshed_network` from `rd.jl` and `star_network` from
# `multiterminal.jl`, and checks the tidy tables they turn into rather than the
# numbers themselves — those are already covered where the fixtures live.
# `meshed_network` carries a phase shifter, which only a dispatch problem can
# solve, so it is posed as an `solve_opf` here rather than a `solve_lf`.

@testset "solution tables" begin

    @testset "a plain load flow: shapes and always-present columns" begin
        data   = radial_network()
        result = quiet(() -> solve_lf(data, LPFFormulation, OPTIMIZER))
        tables = solution_tables(data, result)

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED

        # 2 nodes, 1 edge with 2 terminals, 3 units (2 generators, 1 load)
        @test length(tables.node.id) == 2
        @test length(tables.edge.id) == 2
        @test length(tables.unit.id) == 3

        @test issubset([:id, :name, :type, :v_magn, :v_angl], propertynames(tables.node))
        @test issubset([:id, :name, :type, :terminal, :node, :p_term], propertynames(tables.edge))
        @test issubset([:id, :name, :type, :node, :p_unit], propertynames(tables.unit))

        @test tables.node.type == ["REF", "PQ"]

        # a linearized solve never carries reactive power or current: the columns
        # they would need are not merely `missing` here, they are not there at all
        @test :q_term  ∉ propertynames(tables.edge)
        @test :i_term_real ∉ propertynames(tables.edge)
        @test :q_unit  ∉ propertynames(tables.unit)
    end

    @testset "a generator and a load leave different columns behind" begin
        data   = radial_network()
        result = quiet(() -> solve_lf(data, LPFFormulation, OPTIMIZER))
        tables = solution_tables(data, result)

        @test only(tables.unit.p_gen[tables.unit.id .== 1]) isa Real
        @test only(tables.unit.p_set[tables.unit.id .== 3]) isa Real

        # `p_gen` is a real column here — some unit does carry it — so the load's
        # entry is `missing`, not simply absent; likewise `p_set` for a generator
        @test ismissing(only(tables.unit.p_gen[tables.unit.id .== 3]))
        @test ismissing(only(tables.unit.p_set[tables.unit.id .== 1]))
    end

    @testset "an IVR solve carries what a linearized one cannot" begin
        data   = radial_network()
        result = quiet(() -> solve_lf(data, IVRFormulation, OPTIMIZER))
        tables = solution_tables(data, result)

        @test issubset([:q_term, :i_term_real, :i_term_imag], propertynames(tables.edge))
        @test issubset([:q_unit, :i_unit_real, :i_unit_imag], propertynames(tables.unit))
    end

    @testset "an edge with more than two terminals gets one row per terminal" begin
        data   = star_network()
        result = quiet(() -> solve_lf(data, IVRFormulation, OPTIMIZER))
        tables = solution_tables(data, result)

        @test length(tables.node.id) == 3
        @test length(tables.unit.id) == 3

        # one edge, three terminals: three rows, not one
        @test length(tables.edge.id) == 3
        @test all(==(1), tables.edge.id)
        @test tables.edge.terminal == [1, 2, 3]
        @test tables.edge.node     == [1, 2, 3]
    end

    @testset "every dimension becomes its own column" begin
        data   = meshed_network(; dim = Dimension(:contingency => 2))
        result = quiet(() -> solve_opf(data, LPFFormulation, OPTIMIZER))
        tables = solution_tables(data, result)

        @test result["termination_status"] == JuMP.LOCALLY_SOLVED

        # 3 nodes and 3 units over 2 network indices, 3 edges of 2 terminals each
        @test length(tables.node.id) == 6
        @test length(tables.unit.id) == 6
        @test length(tables.edge.id) == 12

        @test :contingency in propertynames(tables.node)
        @test sort(unique(tables.node.contingency)) == [1, 2]
        @test count(==(1), tables.node.contingency) == 3
        @test count(==(2), tables.node.contingency) == 3
    end

    @testset "a transformer's tap is flattened, a plain branch has none" begin
        data   = meshed_network()
        result = quiet(() -> solve_opf(data, LPFFormulation, OPTIMIZER))
        tables = solution_tables(data, result)

        # the linearized formulation carries the tap as a magnitude and an angle,
        # not as the real/imaginary pair the current based one needs to stay
        # polynomial — see `solution_edge!` in `transformer.jl`
        @test issubset([:tap_t_magn, :tap_t_angl], propertynames(tables.edge))

        shifter = tables.edge.type .== "Transformer"
        branch  = tables.edge.type .== "Branch"
        @test count(shifter) == 2      # one transformer, two terminals
        @test count(branch)  == 4      # two branches, two terminals each

        @test all(!ismissing, tables.edge.tap_t_magn[shifter])
        @test all(ismissing,  tables.edge.tap_t_magn[branch])
    end
end
