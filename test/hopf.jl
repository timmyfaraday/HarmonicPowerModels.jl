################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic optimal power flow against v0.3.0                      #
################################################################################

# The industrial case of the harmonic optimal power flow paper, without
# transformer magnetisation, minimizing the voltage distortion of bus 6 as
# v0.3.0 `solve_hopf` with `bus_id = 6` does. The active filter cancels the
# distortion, so the objective is zero in both versions. The reactive power of
# the filter at the fundamental does not enter the objective and is not
# determined, so the fundamental voltages are equal to v0.3.0 only up to that
# freedom, about 1e-4 pu.

"v0.3.0: the fundamental voltage of bus 6"
const INDUSTRIAL_V6_V030 = complex(0.3801682940743759, -0.892268888602351)

@testset "harmonic optimal power flow" begin

    @testset "industrial case against v0.3.0" begin
        H      = [1, 3, 5, 7, 9, 13]
        c      = zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")))
        data   = quiet(() -> harmonic_data(c; harmonics = H))
        result = solve_hopf(data, OPTIMIZER; objective = VoltageDistortion([6]))
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test result["objective"] ≈ 0.0 atol = 1e-10

        v(n, i) = (s = nw_solution(result, n)["node"]["$i"]; complex(s["v_real"], s["v_imag"]))
        @test v(1, 0) ≈ 1.0 atol = 1e-6
        @test v(1, 6) ≈ INDUSTRIAL_V6_V030 atol = 1e-3
        @test all(n -> abs(v(n, 6)) <= 1e-6, 2:length(H))
    end

    @testset "the generation cost is the default objective" begin
        c      = zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")))
        data   = quiet(() -> harmonic_data(c; harmonics = [1, 5, 7]))
        nm     = instantiate_model(data, HarmonicOptimalPowerFlowProblem, HarmonicIVRFormulation)
        @test _HPM.harmonic_objective(nm) isa GenerationCost
        @test JuMP.objective_sense(nm.model) == JuMP.MIN_SENSE
    end
end
