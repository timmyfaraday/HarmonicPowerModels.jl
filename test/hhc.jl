################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the deterministic hosting capacity on a fixed fundamental           #
################################################################################

"the magnitudes a hosting capacity result decided, keyed by order and source"
hhc_magnitudes(res) = Dict((sol["h"], parse(Int, u)) => s["i_unit_magn"]
                           for sol in values(res["solution"]["nw"])
                           for (u, s) in sol["unit"] if s["type"] == "HarmonicSource")

"the complex voltage of node `i` at the index of order `h` of a hosting capacity result"
function hhc_voltage(res, h, i)
    sol = only(s for s in values(res["solution"]["nw"]) if s["h"] == h)["node"]["$i"]
    return complex(sol["v_real"], sol["v_imag"])
end

@testset "hosting capacity" begin
    H    = [1, 3, 5, 7, 9, 13]
    data = quiet(() -> harmonic_data(zero_sequence_standins!(read_case(hpm_case("industrial_network_hhc")));
                                     harmonics = H))
    fp   = fundamental_point(data, OPTIMIZER)

    @testset "the fundamental point and the harmonics" begin
        clean = only(i for (i, nd) in nodes(network(data)) if get(nd.ext, :clean, false))
        @test abs(fp.v[clean]) ≈ node(network(data), clean; nw = 1).v_magn_set atol = 1e-8
        @test !isempty(fp.i_term) && !isempty(fp.i_unit)

        hd = harmonics_only(data)
        @test [harmonic_order(hd, n) for n in nw_ids(hd)] == H[2:end]
        @test_throws ArgumentError fundamental_id(hd, 1)
    end

    principles = (MaximumEfficiency(), AbsoluteEquality(), Maximin(), KalaiSmorodinsky())
    results    = Dict(p => solve_hhc(data, OPTIMIZER, fp; principle = p) for p in principles)

    @testset "every principle solves" begin
        for p in principles
            # Ipopt stops at its acceptable tolerance on the degenerate equalities of some principles
            @test results[p]["termination_status"] in (JuMP.LOCALLY_SOLVED, JuMP.ALMOST_LOCALLY_SOLVED)
            @test all(>=(-1e-8), values(hhc_magnitudes(results[p])))
        end
    end

    @testset "the principles share the capacity as they say" begin
        m(p) = hhc_magnitudes(results[p])
        hs   = H[2:end]
        us   = sort!(unique(last.(collect(keys(m(MaximumEfficiency()))))))

        # maximum efficiency hosts the most
        @test all(p -> results[p]["objective"] <= results[MaximumEfficiency()]["objective"] + 1e-6,
                  (AbsoluteEquality(),))
        @test results[MaximumEfficiency()]["objective"] ≈ sum(values(m(MaximumEfficiency()))) atol = 1e-8
        # absolute equality: one magnitude per order
        for h in hs
            @test all(u -> m(AbsoluteEquality())[(h, u)] ≈ m(AbsoluteEquality())[(h, first(us))], us)
        end
        # maximin: the objective is the smallest magnitude per order
        @test results[Maximin()]["objective"] ≈ sum(minimum(m(Maximin())[(h, u)] for u in us) for h in hs) atol = 1e-6
        # Kalai-Smorodinsky: one share of the maximum of every source per order
        hd    = harmonics_only(data)
        ext   = Dict{Symbol,Any}(:fundamental => fp, :principle => KalaiSmorodinsky(),
                                 :angle_reference => LocalAngle())
        m_max = _HPM._principle_data(KalaiSmorodinsky(), hd, OPTIMIZER, ext)[:i_magn_max]
        for n in nw_ids(hd)
            h = harmonic_order(hd, n)
            k = [m(KalaiSmorodinsky())[(h, u)] / m_max[(u, n)] for u in us if m_max[(u, n)] > 1e-6]
            @test all(≈(first(k); atol = 1e-3), k)
        end
    end

    @testset "the limits hold around the fundamental point" begin
        res = results[MaximumEfficiency()]
        tol = 1e-6
        for lim in limits(data)
            lim isa VoltageRMSLimit || lim isa VoltageTHDLimit || continue
            v1 = abs2(fp.v[lim.node])
            vh = sum(abs2(hhc_voltage(res, h, lim.node)) for h in H[2:end])
            lim isa VoltageRMSLimit && @test v1 + vh <= lim.v_max^2 + tol
            lim isa VoltageTHDLimit && @test vh <= lim.thd_max^2 * v1 + tol
        end
    end

    @testset "a source draws its magnitude at the angle of its reference" begin
        res = solve_hhc(data, OPTIMIZER, fp; angle_reference = GlobalAngle())
        @test res["termination_status"] == JuMP.LOCALLY_SOLVED
        for sol in values(res["solution"]["nw"]), (u, s) in sol["unit"]
            s["type"] == "HarmonicSource" || continue
            n  = only(n for n in nw_ids(data) if harmonic_order(data, n) == sol["h"])
            θ  = unit(network(data), parse(Int, u); nw = n).i_angl_set
            @test complex(s["i_unit_real"], s["i_unit_imag"]) ≈ -s["i_unit_magn"] * cis(θ) atol = 1e-8
        end
    end

    @testset "what a hosting capacity problem refuses" begin
        hopf = quiet(() -> harmonic_data(zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")));
                                         harmonics = [1, 3, 5]))
        @test_throws ArgumentError solve_hhc(hopf, OPTIMIZER, fundamental_point(hopf, OPTIMIZER))
    end
end
