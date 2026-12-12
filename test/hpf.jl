################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
################################################################################

@testset "Harmonic Power Flow" begin

    @testset "Two-Bus Example" begin
        # Example considering a harmonic power flow for a two-bus example 
        # network taken from:
        # > Harmonic Optimal Power Flow with Transformer Excitation by F. Geth 
        #   and T. Van Acker, pg. 7, § IV.A.

        # read-in data
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/two_bus_example_hpf.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true

        # set the formulation
        form = PMs.IVRPowerModel

        # define the set of considered harmonics
        H=[1, 3]

        # build the harmonic data
        hdata = HPM.replicate(data, H=H)

        # power flow
        results_pf = PowerModels.solve_pf_iv(data, form, solver_nlp)
        @test results_pf["termination_status"] == LOCALLY_SOLVED
        @test isapprox(results_pf["objective"], 0; atol = 1e0)
        @test isapprox(results_pf["solution"]["bus"]["2"]["vr"],  0.96628746; atol = 1e-3)
        @test isapprox(results_pf["solution"]["bus"]["2"]["vi"], -0.02400000; atol = 1e-3)
        
        results_hpf = HPM.solve_hpf(hdata, form, solver_nlp)

        @test results_hpf["termination_status"] == LOCALLY_SOLVED
        @test isapprox(results_hpf["objective"], 0; atol = 1e0)
        @test isapprox(results_hpf["solution"]["nw"]["1"]["bus"]["2"]["vr"],  0.96628746; atol = 1e-3)
        @test isapprox(results_hpf["solution"]["nw"]["1"]["bus"]["2"]["vi"], -0.02400000; atol = 1e-3)
        @test isapprox(results_hpf["solution"]["nw"]["3"]["bus"]["2"]["vr"], -0.01608323; atol = 1e-3)
        @test isapprox(results_hpf["solution"]["nw"]["3"]["bus"]["2"]["vi"], -0.01660243; atol = 1e-3)

    end
end
