################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic power flow against v0.3.0                              #
################################################################################

# The reference values are the solution of v0.3.0 `solve_hpf` on the same case,
# with `zero_sequence_fallback = true`, i.e., the stand-ins written here. The
# model is the same, so the values are pinned to the solver tolerance.

"v0.3.0: the voltage of bus 2 at h = 1 and h = 3, and the load current at h = 1 it withdraws"
const TWO_BUS_V030 = (v1 = complex(0.9662874649827079, -0.023999999999999997),
                      v3 = complex(-0.01608322729890827, -0.016602431299264645),
                      i1 = complex(4.085626750864607, -2.1712535017292147))

@testset "harmonic power flow" begin

    @testset "two-bus case against v0.3.0" begin
        c      = zero_sequence_standins!(read_case(hpm_case("two_bus_example_hpf")))
        data   = quiet(() -> harmonic_data(c; harmonics = [1, 3]))
        result = solve_hpf(data, OPTIMIZER)
        @test result["termination_status"] == JuMP.LOCALLY_SOLVED
        @test result["objective"] ≈ 0.0 atol = 1e-8

        v(n, i) = (s = nw_solution(result, n)["node"]["$i"]; complex(s["v_real"], s["v_imag"]))
        i(n, u) = (s = nw_solution(result, n)["unit"]["$u"]; complex(s["i_unit_real"], s["i_unit_imag"]))

        @test v(1, 1) ≈ 1.0 atol = 1e-8
        @test v(2, 1) ≈ 0.0 atol = 1e-8
        @test v(1, 2) ≈ TWO_BUS_V030.v1 atol = 1e-7
        @test v(2, 2) ≈ TWO_BUS_V030.v3 atol = 1e-7

        ld = only(units_where(data, FixedLoad, _ -> true)).id
        hs = only(units_where(data, HarmonicSource, _ -> true)).id
        @test -i(1, ld) ≈ TWO_BUS_V030.i1 atol = 1e-6
        # the spectrum, 0.2 at h = 3, in phase with the fundamental current
        @test i(2, hs) ≈ 0.2 * i(1, ld) atol = 1e-8

        # the harmonic voltage is the transfer impedance times the injection
        fp = fundamental_point(data, OPTIMIZER)
        tz = transfer_impedances(harmonics_only(data), fp)
        @test tz.sources == [hs]
        z  = tz.Z[3][findfirst(==(2), tz.nodes), 1]
        @test v(2, 2) ≈ z * i(2, hs) atol = 1e-7
        @test real(z) > 0
        @test tz.Z[3][findfirst(==(1), tz.nodes), 1] == 0          # the clean bus
    end
end
