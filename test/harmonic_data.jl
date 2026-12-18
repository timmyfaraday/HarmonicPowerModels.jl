################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic data of a case, against v0.3.0                         #
################################################################################

"the path of a harmonic case in the test data"
hpm_case(name::String) = joinpath(@__DIR__, "data", "hpm", "$name.m")

"the v0.3.0 reference of a harmonic case, see test/data/v030/README.md"
v030(name::String) = TOML.parsefile(joinpath(@__DIR__, "data", "v030", "$name.toml"))

"the harmonic orders the v0.3.0 reference holds"
const H_V030 = [1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 15]

"""
    zero_sequence_standins!(case)

Write the positive-sequence data into the zero-sequence columns of a case, as
v0.3.0 did with `zero_sequence_fallback = true`: the branch columns `r0`, `x0`
and `b0`, the generator columns `rsc0` and `xsc0`, and an earthed bus shunt.
"""
function zero_sequence_standins!(case::Dict{String,Any})
    for r in get(case, "branch", Dict{String,Any}[])
        r["r0"], r["x0"], r["b0"] = r["r"], r["x"], r["b"]
    end
    for r in get(case, "gen_sc", Dict{String,Any}[])
        r["rsc0"], r["xsc0"] = r["rsc"], r["xsc"]
    end
    if !haskey(case, "bus_harmonics")
        case["bus_harmonics"] = [Dict{String,Any}() for _ in case["bus"]]
    end
    for r in case["bus_harmonics"]
        r["shunt_earthed"] = 1
    end
    return case
end

"the units of `data` of type `T` for which `pred` holds"
units_where(data, T, pred) = [u for u in values(units(network(data))) if u isa T && pred(u)]

"the edges of `data` for which `pred` holds"
edges_where(data, pred) = [e for e in values(edges(network(data))) if pred(e)]

"whether the complex ratio of angle `a` equals `tr + j ti`"
same_ratio(a, tr, ti) = isapprox(cis(a), complex(tr, ti); atol = 1e-12)

@testset "harmonic data" begin

    @testset "case reader" begin
        case = read_case(hpm_case("two_bus_example_hpf"))
        @test case["baseMVA"] == 1.0
        @test length(case["bus"]) == 2
        @test case["bus"][1]["type"] == 4
        # rows of `bus_harmonics` end at a line break, a text cell holds a comma
        @test length(case["bus_harmonics"]) == 2
        @test case["bus_harmonics"][2]["nh_3"] == 0.2
        @test case["bus_harmonics"][2]["standard"] == "IEC61000-2-4:2002, Cl. 2"
        @test case["gencost"][1]["cost"] == [0.11, 5.0, 0.0]

        case = read_case(hpm_case("industrial_network_hopf"))
        @test case["xfmr"][1]["vg"] == "Yd11"
        @test case["xfmr"][3]["xe2"] == 0.0000063
        @test case["filter"][1]["a/p"] == "a"

        @test_throws ArgumentError read_case(joinpath(@__DIR__, "data", "nothing.m"))
    end

    @testset "harmonic dimension" begin
        dim = harmonic_dimension([1, 3, 5])
        @test dim_length(dim) == 3
        @test harmonic_order(dim, 2) == 3
        @test harmonic_sequence(dim, 2) isa ZeroSequence
        @test harmonic_sequence(dim, 3) isa NegativeSequence
        @test harmonic_sequence(7) isa PositiveSequence
        @test is_fundamental(dim, 1) && !is_fundamental(dim, 3)
        @test_throws ArgumentError harmonic_dimension([3, 5])
        @test_throws ArgumentError harmonic_dimension([1, 5, 3])
    end

    @testset "line models" begin
        row = Dict{String,Any}("fbus" => 1, "tbus" => 2, "r" => 0.01, "x" => 0.1, "b" => 0.2)
        @test all(line_parameters(LumpedLine(), row, 5, PositiveSequence()) .≈ (0.01 * sqrt(5), 0.5, 0.0, 1.0))
        @test_throws ArgumentError line_parameters(LumpedLine(), row, 3, ZeroSequence())
        # the shunt conductance of the row stays at every order
        @test line_parameters(LumpedLine(), merge(row, Dict("g" => 1e-4)), 5, PositiveSequence())[3] == 1e-4
        @test line_parameters(ScaledLine(LumpedLine(); g = 2.0), merge(row, Dict("g" => 1e-4)), 5,
                              PositiveSequence())[3] == 2e-4
        # the exact π-section tends to the lumped one for a short line
        r, x, g, b = line_parameters(ExactPiLine(), row, 1, PositiveSequence())
        @test isapprox(r, 0.01; rtol = 1e-2) && isapprox(x, 0.1; rtol = 1e-2) && isapprox(b, 0.2; rtol = 1e-2)
        # and differs where the line is long at the harmonic
        r, x, g, b = line_parameters(ExactPiLine(), row, 25, PositiveSequence())
        @test !isapprox(x, 2.5; rtol = 1e-2)
    end

    @testset "missing zero-sequence data" begin
        case = read_case(hpm_case("industrial_network_hopf"))
        # no triplen harmonic, no zero-sequence data needed
        @test quiet(() -> harmonic_data(case; harmonics = [1, 5, 7])) isa NetworkData
        @test_throws ArgumentError quiet(() -> harmonic_data(case; harmonics = [1, 3]))
    end

    @testset "a star point of a three-winding unit" begin
        # the Dy11 transformer 5-6 with bus 5 a star point: its delta winding
        # passes zero-sequence current to bus 5, so its equivalent is a
        # transformer between both nodes instead of a shunt at bus 6
        case = zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")))
        case["bus_harmonics"][findfirst(b -> Int(b["bus_i"]) == 5, case["bus"])]["star_point"] = 1
        data = quiet(() -> harmonic_data(case; harmonics = [1, 3, 5]))
        e    = length(case["branch"]) + 3
        @test isempty(units_where(data, Shunt, u -> get(u.ext, :zero_sequence_of, 0) == e))
        tw = only(edges_where(data, ed -> get(ed.ext, :zero_sequence_of, 0) == e))
        @test tw.terminals == [5, 6]
    end

    @testset "components over the harmonics" begin
        case = zero_sequence_standins!(read_case(hpm_case("industrial_network_hopf")))
        data = quiet(() -> harmonic_data(case; harmonics = [1, 3, 5]))
        net  = network(data)
        dim  = dimension(data)

        # the clean bus is a reference node at zero voltage at the harmonics
        nd = node(net, 0; nw = 2)
        @test nd.type == REF && nd.v_magn_set == 0.0
        @test node(net, 0; nw = 1).v_magn_set == 1.0
        @test node(net, 2; nw = 1).type == PQ && node(net, 2; nw = 3).type == PQ
        # an ideal source at the fundamental, held at its setpoint, and the sink of
        # the harmonic currents that reach it at the harmonics
        @test node(net, 0; nw = 1).v_magn_min == node(net, 0; nw = 1).v_magn_max == 1.0
        sink = only(units_where(data, IdealSource, u -> get(u.ext, :clean_of, nothing) == 0))
        @test !is_active(dim, sink, 1) && is_active(dim, sink, 2)

        # loads at the fundamental, their harmonic sources at the harmonics
        ld = only(units_where(data, FixedLoad, u -> u.node == 6))
        hs = only(units_where(data, HarmonicSource, u -> u.node == 6))
        @test is_active(dim, ld, 1) && !is_active(dim, ld, 3)
        @test !is_active(dim, hs, 1) && is_active(dim, hs, 3)
        @test nw_value(dim, hs.i_magn_prop, 3) == 0.45 && hs.host == ld.id
        # a bus with `source = 0` keeps its load, without a harmonic source
        quiet_case = deepcopy(case)
        quiet_case["bus_harmonics"][findfirst(r -> Int(r["bus_i"]) == 6, quiet_case["bus"])]["source"] = 0
        quiet_data = quiet(() -> harmonic_data(quiet_case; harmonics = [1, 3, 5]))
        @test isempty(units_where(quiet_data, HarmonicSource, u -> u.node == 6))
        @test length(units_where(quiet_data, FixedLoad, u -> u.node == 6)) == 1

        # a shunt reactor is a shunt filter without capacitance
        quiet_case["shunt_filter"] = [Dict{String,Any}("bus" => 6, "r" => 0.0, "xl" => 2.0, "xc" => 0.0)]
        reactor = only(units_where(quiet(() -> harmonic_data(quiet_case; harmonics = [1, 3, 5])), Shunt,
                                   u -> get(u.ext, :source_id, nothing) == ("shunt_filter", 1)))
        @test nw_value(dim, reactor.b, 3) ≈ -1 / (5 * 2.0)

        # the active filter
        @test length(units_where(data, ActiveFilter, _ -> true)) == 1

        # Yd11 with an unearthed star has no zero-sequence equivalent, Dy11 with an
        # earthed star is a shunt at its star side, Yy0 unearthed is open
        nbr = length(case["branch"])
        @test !is_active(dim, edges(net)[nbr + 1], 2) && is_active(dim, edges(net)[nbr + 1], 3)
        twins = units_where(data, Shunt, u -> get(u.ext, :zero_sequence_of, 0) > 0)
        @test sort([u.ext[:zero_sequence_of] for u in twins]) == [nbr + 3, nbr + 4]
        @test all(u -> is_active(dim, u, 2) && !is_active(dim, u, 1) && !is_active(dim, u, 3), twins)

        # every branch and transformer winding with a rating has a current limit
        lim = filter(l -> l isa CurrentRMSLimit, limits(data))
        @test count(l -> occursin("transformer $(nbr + 3)", l.name), lim) == 2
        tw = only(filter(l -> l.name == "transformer $(nbr + 3), terminal 2", lim))
        @test UnitCurrent(only(u.id for u in twins if u.ext[:zero_sequence_of] == nbr + 3)) in tw.terms
        # a harmonic island is held by its shunts and fed by its harmonic sources,
        # it needs no reference node and no anchor
        @test check_islands(data) === nothing
        @test all(n -> isempty(_HPM.anchor_nodes(net, n)), 2:3)
        @test node(net, 0; nw = 3).v_magn_max == 0.0

        @test any(l -> l isa VoltageTHDLimit && l.node == 6, limits(data))
        @test !any(l -> l isa VoltageTHDLimit && l.node == 0, limits(data))
    end

    @testset "against v0.3.0: $name" for name in ("two_bus_example_hpf", "industrial_network_hhc",
                                                 "industrial_network_hopf", "30bus_network_hhc",
                                                 "objective_hhc")
        ref  = v030(name)
        case = zero_sequence_standins!(read_case(hpm_case(name)))
        data = quiet(() -> harmonic_data(case; harmonics = H_V030))
        net  = network(data)
        dim  = dimension(data)
        nbr  = length(get(case, "branch", ()))
        gen_imp = haskey(case, "gen_imp")

        for nwref in ref["network"]
            h = nwref["h"]
            n = only(n for n in nw_ids(dim) if harmonic_order(dim, n) == h)
            zs = nwref["sequence"] == "zero"
            v3 = zs ? nwref["zero_sequence_view"] : nwref

            # branches and transformer branches: the π-section at h
            for br3 in get(v3, "branch", [])
                e  = br3["index"]
                ed = edge(net, e; nw = n)
                if br3["status"] == 0
                    @test !is_active(dim, edges(net)[e], n)
                    continue
                end
                @test is_active(dim, edges(net)[e], n)
                @test ed.r[1] ≈ br3["r"] atol = 1e-12
                @test ed.x[1] ≈ br3["x"] atol = 1e-12
                @test sum(ed.b_shnt) ≈ br3["b_fr"] + br3["b_to"] atol = 1e-12
                if ed isa Transformer
                    @test ed.t_magn[1] ≈ br3["tap"]
                    @test same_ratio(ed.t_angl[1], cos(br3["shift"]), sin(br3["shift"]))
                end
            end

            # bus shunts
            for sh3 in get(v3, "shunt", [])
                startswith(get(sh3, "key", ""), "xfmr_zs_") && continue
                sh = only(units_where(data, Shunt, u -> get(u.ext, :source_id, nothing) == sh3["bus"]))
                sh = nw_component(dim, sh, n)
                @test sh.g ≈ sh3["gs"] atol = 1e-12
                @test sh.b ≈ sh3["bs"] atol = 1e-12
            end

            # the subtransient shunt of a generator, which v0.4.0 scales also
            # where the case gives an admittance in `gen_imp`
            if h > 1 && !gen_imp
                for g3 in get(v3, "gen", [])
                    (g3["gsc"] == 0 && g3["bsc"] == 0) && continue
                    sh = only(units_where(data, Shunt, u -> haskey(u.ext, :subtransient_of) &&
                                                            units(net)[u.ext[:subtransient_of]].ext[:source_id] == g3["index"]))
                    sh = nw_component(dim, sh, n)
                    @test sh.g ≈ g3["gsc"] atol = 1e-12
                    @test sh.b ≈ g3["bsc"] atol = 1e-12
                end
            end

            # harmonic sources: the spectrum where the case gives it, the reference angle
            if h > 1
                for ld3 in get(nwref, "load", [])
                    hs = nw_component(dim, only(units_where(data, HarmonicSource, u -> u.node == ld3["bus"])), n)
                    row = case["bus_harmonics"][findfirst(r -> r["bus_i"] == ld3["bus"], case["bus"])]
                    haskey(row, "nh_$h") && @test hs.i_magn_prop ≈ ld3["multiplier"]
                    @test hs.i_angl_set ≈ deg2rad(get(ld3, "ref_angle", 0.0)) atol = 1e-12
                end
            end

            # transformer records
            for x3 in get(nwref, "xfmr", [])
                e  = nbr + x3["index"]
                if !zs
                    tf = edge(net, e; nw = n)
                    @test tf.r ≈ [x3["r1"], x3["r2"]] atol = 1e-12
                    @test tf.x[1] ≈ x3["xsc"] atol = 1e-12
                    @test tf.g_mgnt ≈ x3["gsh"] atol = 1e-12
                    @test same_ratio(tf.t_angl[1], x3["tr"], x3["ti"])
                    continue
                end
                @test !is_active(dim, edges(net)[e], n)
                key = "xfmr_zs_$(x3["index"])"
                x0 = [x for x in get(v3, "xfmr", []) if x["index"] == x3["index"]]
                s0 = [s for s in get(v3, "shunt", []) if get(s, "key", "") == key]
                tw = edges_where(data, ed -> get(ed.ext, :zero_sequence_of, 0) == e)
                su = units_where(data, Shunt, u -> get(u.ext, :zero_sequence_of, 0) == e)
                if !isempty(x0)
                    t0 = edge(net, only(tw).id; nw = n)
                    @test sum(t0.r) ≈ only(x0)["r1"] + only(x0)["r2"] atol = 1e-12
                    @test sum(t0.x) ≈ only(x0)["xsc"] atol = 1e-12
                    @test same_ratio(t0.t_angl[1], only(x0)["tr"], only(x0)["ti"])
                elseif !isempty(s0)
                    # v0.3.0 left the core conductance out of this path, which v0.4.0
                    # puts in parallel with the delta winding: a relative difference
                    # of the order of gsh times the delta leakage, below 2e-3 here
                    s = nw_component(dim, only(su), n)
                    @test complex(s.g, s.b) ≈ complex(only(s0)["gs"], only(s0)["bs"]) rtol = 2e-3
                else
                    @test isempty(tw) && isempty(su)
                end
            end
        end
    end
end
