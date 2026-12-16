@testset "Cardinal $name physical model" for (name, count, form, kv) in (
    ("ieee9", 6, "O230-F", 230.0), ("ieee39", 34, "O345-F", 345.0))
    s = study("cases/$name-physical.toml")
    source = study("cases/$name.toml")
    p = nominal_point(s.box)
    branches = sort(collect(keys(s.details)))
    b = first(branches)
    @test length(s.box) == 10
    @test length(s.details) == count
    @test all(k -> s.branches[k].zy === s.branches[b].zy, branches)
    spec = specification("Cardinal")
    q = coordinates(s.families.ACSR, (;), (;))
    recipe = construction(spec, q, q.lay_inner, q.lay_outer)
    @test recipe.steel_courses == (6,)
    @test recipe.aluminum_lays == (13, 13, 12)
    for da in (-1.0, 1.0), ds in (-1.0, 1.0), inner in (10.0, 16.0),
        middle in (10.0, 16.0), outer in (10.0, 14.0), steel in (16.0, 26.0)
        point = merge(q,
            (d_aluminium = da, d_steel = ds, lay_inner = inner,
                lay_middle = middle, lay_outer = outer, lay_steel = steel))
        result = realize(spec, point, q)
        @test spec.mass.lower <= result.mass <= spec.mass.upper
        @test spec.diameter.lower <= result.diameter <= spec.diameter.upper
        conductor = design(spec.family, spec, point, s.mat; realized = result)
        @test 2r_ex(conductor.outer) ≈ result.diameter rtol = 1e-12
    end
    # Independent course and placement declaration from the candidate study.
    # HPM parent 3566606. LCM 59cc3f232. Reference run November 7, 2026.
    steel = metal(s.mat.s1a, s.mat.reference; rho = q.rho_steel, mu_r = q.mu_steel)
    aluminum = metal(s.mat.al1, s.mat.reference; rho = q.rho_aluminium)
    conductor = @design "Cardinal-reference" begin
        @terminal :core begin
            stranded(steel; shape = Circular(0.00338 / 2),
                n = (1, 6), lay = LayRatio(21),
                boundary = Circular(3 * 0.00338 / 2), tag = :steel)
            wires(aluminum; shape = Circular(0.00338 / 2), n = 12,
                lay = LayRatio(13), tag = :inner)
            wires(aluminum; shape = Circular(0.00338 / 2), n = 18,
                lay = LayRatio(13), tag = :middle)
            wires(aluminum; shape = Circular(0.00338 / 2), n = 24,
                lay = LayRatio(12), tag = :outer)
        end
    end
    wire = specification("GW-7x3.15")
    shield = design(wire.family, wire, coordinates(s.families.O230, (;), (;)), s.mat)
    reference_system = build(CableSystem,
        [conductor, conductor, conductor, shield, shield],
        [Placement(-10.0, 30 - 20 / 3), Placement(0.0, 30 - 20 / 3),
            Placement(10.0, 30 - 20 / 3), Placement(-3.25, 37.5 - 20 / 3),
            Placement(3.25, 37.5 - 20 / 3)];
        connections = [[:core => 1], [:core => 2], [:core => 3], [:core => 0], [:core => 0]],
        id = "transmission-reference", line_length = 1.0)
    reference = circuit_model(
        Dict(1 => (
            problem = (point, f) -> LineParametersProblem(reference_system,
                homogeneous(rho = s.families.EARTH.rho.nominal,
                    eps_r = s.families.EARTH.eps.nominal); frequencies = [f]),
            len = 1.0, zbase = 1.0)),
        CoaxialFormulation(transposition = true),
        s.box)
    for f in (50.0, 250.0, 350.0, 550.0, 650.0)
        actual = s.branches[b].zy(p, f)
        expected = reference.branches[1].zy(p, f)
        for sequence in (:zero, :positive, :negative), quantity in (:z, :y)

            @test actual[sequence][quantity] ≈ expected[sequence][quantity] rtol = 1e-12
        end
    end
    v = s.branches[b].zy(p, 50.0).positive
    # Reference: scan.jl cases/ieee9-physical.toml with LCM 0.1.0, December 12, 2026.
    @test v.z ≈ 6.0257307261221535e-5 + 0.00043576813663780785im rtol = 1e-12
    @test imag(v.y) ≈ 2.63646271566996e-9 rtol = 1e-12
    for k in branches
        br = source.case["branch"][k]
        detail = s.details[k]
        zbase = kv^2 / source.case["baseMVA"]
        @test detail.len == br["length_m"]
        pi = pi_section(s, k, p, 1)
        expected = exact_pi(v.z, v.y, detail.len, zbase)
        @test pi.r ≈ expected.r rtol = 1e-12
        @test pi.x ≈ expected.x rtol = 1e-12
        @test pi.b ≈ expected.b rtol = 1e-12
        @test abs(real(v.z) * detail.len / (br["r"] * zbase) - 1) < 0.2
        @test abs(imag(v.z) * detail.len / (br["x"] * zbase) - 1) < 0.2
        expected_rating = name == "ieee39" && k == 31 ? br["rateA"] :
                          sqrt(3) * kv * s.config.ratings.Cardinal.current_A / 1000
        @test s.case["branch"][k]["rateA"] ≈ expected_rating
    end
    for (k, br) in enumerate(source.case["branch"])
        k in branches && continue
        @test s.case["branch"][k] == br
    end
    test_solved(s)
    if name == "ieee39"
        @test Set(k
        for k in branches if !haskey(getproperty(s.config.branches, Symbol(k)), :rating)) ==
              Set([31])
        @test Set(k for k in branches
                  if terminal_current(s, k) > sqrt(3) * kv * s.config.ratings.Cardinal.current_A /
                                              (1000s.case["baseMVA"] * 0.9)) == Set([31])
        @test within_ratings(s)
    end
end
