################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/powermodels.jl                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
################################################################################

# lf.jl, lpf.jl and opf.jl check against PowerModels.jl v0.21 values frozen at
# the commit they were written; nothing there would catch this package's own
# numerics drifting away from PowerModels.jl's actual, current behaviour. This
# file re-solves case14 with PowerModels.jl itself, live, alongside those —
# not instead of them, since a fast, dependency-free regression check and a
# live cross-check against another implementation answer different questions.

@testset "PowerModels.jl cross-check" begin
    PowerModels.silence()

    @testset "load flow (IVR) matches a live ACP power flow" begin
        nmb = quiet(() -> solve_lf(case("case14"), IVRFormulation, OPTIMIZER))
        pm  = PowerModels.solve_ac_pf(case("case14"), OPTIMIZER)
        sol = nw_solution(nmb)

        for (i, bus) in pm["solution"]["bus"]
            @test sol["node"][i]["v_magn"] ≈ bus["vm"] atol = 1e-6
            @test sol["node"][i]["v_angl"] ≈ bus["va"] atol = 1e-5
        end
    end

    @testset "optimal power flow (IVR) matches a live IVR solve" begin
        nmb = quiet(() -> solve_opf(case("case14"), IVRFormulation, OPTIMIZER))
        pm  = PowerModels.solve_opf(case("case14"), PowerModels.IVRPowerModel, OPTIMIZER)

        @test nmb["objective"] ≈ pm["objective"] rtol = 1e-6
    end

    @testset "optimal power flow (LPF) matches a live DC solve" begin
        nmb = quiet(() -> solve_opf(case("case14"), LPFFormulation, OPTIMIZER))
        pm  = PowerModels.solve_dc_opf(case("case14"), OPTIMIZER)

        @test nmb["objective"] ≈ pm["objective"] rtol = 1e-6
    end

    # case14 has ratios and no shift; case5 has both, on the windings of a
    # transformer that is a T here and a π there. PowerModels.jl's own current
    # based model has no row for a shifted branch, so the reference is its ACP.
    @testset "a transformer that shifts the phase matches a live ACP solve" begin
        nmb = quiet(() -> solve_opf(case("case5"), IVRFormulation, OPTIMIZER))
        pm  = PowerModels.solve_opf(case("case5"), PowerModels.ACPPowerModel, OPTIMIZER)

        @test nmb["objective"] ≈ pm["objective"] rtol = 1e-6

        nmb = quiet(() -> solve_lf(case("case5"), IVRFormulation, OPTIMIZER))
        pm  = PowerModels.solve_ac_pf(case("case5"), OPTIMIZER)

        for (i, bus) in pm["solution"]["bus"]
            @test nw_solution(nmb)["node"][i]["v_magn"] ≈ bus["vm"] atol = 1e-6
            @test nw_solution(nmb)["node"][i]["v_angl"] ≈ bus["va"] atol = 1e-5
        end
    end
end
