################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the magnetising current of a transformer core                       #
################################################################################

# The core data are those of the industrial case of the harmonic optimal power
# flow paper, see examples/hopf.

const _B⁺ = [0.144, 0.200, 0.260, 0.328, 0.400, 0.504, 0.600, 0.695, 1.528, 1.716,
             1.776, 1.816, 1.828, 1.832, 1.845, 1.856, 1.860]
const _H⁺ = [3.000, 4.000, 5.000, 6.000, 7.000, 8.000, 9.000, 10.00, 20.00, 30.00,
             40.00, 50.00, 60.00, 70.00, 80.00, 90.00, 100.0]
const POWERCORE = BHCurve(vcat(-reverse(_B⁺), 0.0, _B⁺), vcat(-reverse(_H⁺), 0.0, _H⁺))

"the cores of the four transformers of the industrial case, `xfmr` rows 1 to 4"
industrial_cores(nbr::Int) = [
    TransformerExcitation(; transformer = nbr + 1, bh = POWERCORE, l_core = 11.4, a_core = 0.5,   n_turns = 500),
    TransformerExcitation(; transformer = nbr + 2, bh = POWERCORE, l_core = 8.0,  a_core = 0.2,   n_turns = 300),
    TransformerExcitation(; transformer = nbr + 3, bh = POWERCORE, l_core = 3.1,  a_core = 0.07,  n_turns = 240),
    TransformerExcitation(; transformer = nbr + 4, bh = POWERCORE, l_core = 1.0,  a_core = 0.001, n_turns = 240)]

@testset "transformer excitation" begin

    @testset "a B-H curve passes through its points and is monotone" begin
        @test all(POWERCORE(b) ≈ h for (b, h) in zip(_B⁺, _H⁺))
        @test POWERCORE(0.0) == 0.0 && POWERCORE(-0.4) ≈ -7.0
        bs = range(-2.0, 2.0; length = 801)
        @test all(diff(POWERCORE.(bs)) .>= 0)
        @test_throws ArgumentError BHCurve([0.0, 1.0], [1.0, 0.0])
    end

    @testset "the magnetising current of a core at one per unit" begin
        core = industrial_cores(0)[1]
        i    = magnetising_current(core, 155.0, 100.0, [1], [1.0, 0.0], 1:7)
        # inductive at the fundamental, odd harmonics only, a symmetric curve
        @test abs(real(i[1])) <= 1e-12 * abs(i[1]) && imag(i[1]) < 0
        @test all(abs.(i[[2, 4, 6]]) .<= 1e-12 * abs(i[1]))
        @test abs(i[3]) > 0 && abs(i[5]) > 0
        # turning the excitation turns the fundamental current with it
        j = magnetising_current(core, 155.0, 100.0, [1], [0.0, 1.0], [1])
        @test j[1] ≈ im * i[1] rtol = 1e-9
    end

    @testset "a fixed magnetising admittance by default" begin
        c    = zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")))
        nbr  = length(c["branch"])
        core = industrial_cores(nbr)
        data = quiet(() -> harmonic_data(c; harmonics = [1, 3, 5], excitations = core))
        dim  = dimension(data)
        tf   = edges(network(data))[nbr + 1]
        # bus 1, winding 1 of the first transformer, is a 155 kV bus of a 100 MVA case
        b1   = imag(only(magnetising_current(core[1], 155.0, data.s_base_mva, [1], [1.0, 0.0], [1])))
        @test nw_value(dim, tf.b_mgnt, 1) ≈ b1
        @test nw_value(dim, tf.b_mgnt, 3) ≈ b1 / 5
        @test _HPM.magnetising(data) isa FixedMagnetising && isempty(_HPM.excitations(data))

        # without an excitation there is none, as in v0.3.0
        data = quiet(() -> harmonic_data(c; harmonics = [1, 3, 5]))
        @test nw_value(dim, edges(network(data))[nbr + 1].b_mgnt, 1) == 0.0
    end

    @testset "a voltage-dependent magnetising current" begin
        @test_throws ArgumentError VoltageDependentMagnetising([1, 3])
        @test_throws ArgumentError VoltageDependentMagnetising([5])

        H    = [1, 3, 5, 7, 9, 13]
        c    = zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")))
        nbr  = length(c["branch"])
        data = quiet(() -> harmonic_data(c; harmonics = H, excitations = industrial_cores(nbr),
                                         magnetising = VoltageDependentMagnetising([1, 5])))
        @test nw_value(dimension(data), edges(network(data))[nbr + 1].b_mgnt, 1) == 0.0

        # Ipopt may stop at its acceptable tolerance here: the core of the fourth
        # transformer runs far past the end of its curve, see examples/hopf
        nm     = instantiate_model(data, HarmonicPowerFlowProblem, HarmonicIVRFormulation)
        result = optimize_model!(nm, OPTIMIZER)
        @test result["termination_status"] in (JuMP.LOCALLY_SOLVED, JuMP.ALMOST_LOCALLY_SOLVED)

        # at the fundamental the current is what the core draws at its own voltage,
        # turned to the frame of the node of winding 1
        e      = nbr + 1
        value(key, n) = JuMP.value(_HPM.var(nm, key, e; nw = n))
        frame(n) = _HPM._ratio(nw_component(dimension(data), edges(network(data))[e], n)) *
                   complex(value(:v_star_real, n), value(:v_star_imag, n))
        x      = [real(frame(1)), imag(frame(1)), real(frame(3)), imag(frame(3))]   # h = 1 and h = 5
        im1    = complex(value(:i_mgnt_real, 1), value(:i_mgnt_imag, 1))
        @test im1 ≈ only(magnetising_current(industrial_cores(nbr)[1], 155.0, data.s_base_mva,
                                             [1, 5], x, [1])) rtol = 1e-6
        @test 0.5e-4 < abs(im1) < 1e-2

        result = solve_hopf(data, OPTIMIZER; objective = VoltageDistortion([6]))
        @test result["termination_status"] in (JuMP.LOCALLY_SOLVED, JuMP.ALMOST_LOCALLY_SOLVED)
    end
end
