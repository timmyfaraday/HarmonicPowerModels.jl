################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/dispatch.jl                                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

@testset "problem and formulation dispatch" begin

    @testset "the type hierarchies" begin
        @test LoadFlowProblem          <: AbstractPowerFlowProblem <: AbstractProblemType
        @test OptimalPowerFlowProblem  <: AbstractDispatchProblem  <: AbstractProblemType
        @test RedispatchProblem        <: AbstractDispatchProblem
        @test IVRFormulation           <: AbstractCurrentFormulation <: AbstractACFormulation
        @test ACPFormulation           <: AbstractPowerFormulation   <: AbstractACFormulation
        @test LPFFormulation           <: AbstractLinearizedFormulation      <: AbstractFormulationType

        # every tag is abstract, so an extension package can specialise it
        @test isabstracttype(LoadFlowProblem)
        @test isabstracttype(IVRFormulation)
    end

    @testset "the model carries both types" begin
        data = quiet(() -> parse_file(case("case5")))
        nm   = instantiate_model(data, LoadFlowProblem, IVRFormulation)

        @test nm isa NetworkModel{LoadFlowProblem,IVRFormulation}
        @test problem_type(nm) === LoadFlowProblem
        @test formulation_type(nm) === IVRFormulation
        @test nw_ids(nm) == [1]
        @test nw_id_default(nm) == 1
    end

    @testset "the implemented combinations" begin
        @test (LoadFlowProblem, IVRFormulation) in implemented_models()
        @test (OptimalPowerFlowProblem, IVRFormulation) in implemented_models()
        @test (RedispatchProblem, IVRFormulation) in implemented_models()
    end

    @testset "an unsupported combination reports what is available" begin
        data = quiet(() -> parse_file(case("case5")))

        err = try
            instantiate_model(data, LoadFlowProblem, ACPFormulation)
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("no model builder", err.msg)
        @test occursin("ACPFormulation", err.msg)
        @test occursin("LoadFlowProblem with IVRFormulation", err.msg)

        err = try
            instantiate_model(data, RedispatchProblem, ACRFormulation)
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("ACRFormulation", err.msg)
        @test occursin("RedispatchProblem with IVRFormulation", err.msg)
    end

    @testset "the problem type changes the model" begin
        data = quiet(() -> parse_file(case("case5")))
        lf   = instantiate_model(data, LoadFlowProblem, IVRFormulation)
        opf  = instantiate_model(data, OptimalPowerFlowProblem, IVRFormulation)

        # a load flow leaves the voltage unbounded and fixes the generator setpoints
        @test !JuMP.has_upper_bound(_HPM.var(lf, :v_real, 1))
        @test JuMP.is_fixed(_HPM.var(lf, :p_gen, 1))

        # a dispatch problem bounds the voltage and the generator power instead
        @test JuMP.has_upper_bound(_HPM.var(opf, :v_real, 1))
        @test JuMP.upper_bound(_HPM.var(opf, :v_real, 1)) == node(opf, 1).v_magn_max
        @test !JuMP.is_fixed(_HPM.var(opf, :p_gen, 1))
        @test JuMP.upper_bound(_HPM.var(opf, :p_gen, 1)) ≈ unit(opf, 1).p_max

        # the PV magnitude setpoint exists only in a load flow, the limits only in a dispatch
        @test haskey(_HPM.con(lf), :cstr_node_voltage_setpoint)
        @test !haskey(_HPM.con(lf), :cstr_node_voltage_limit)
        @test haskey(_HPM.con(opf), :cstr_node_voltage_limit)
        @test !haskey(_HPM.con(opf), :cstr_node_voltage_setpoint)

        @test JuMP.objective_function(lf.model) == JuMP.AffExpr(0.0)
        @test JuMP.objective_function(opf.model) != JuMP.AffExpr(0.0)
    end
end
