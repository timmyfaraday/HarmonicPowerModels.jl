################################################################################
# examples/rhhc-variants/study.jl                                              #
# The network side of the studies: a case file or scenario with the declared   #
# transformers, generators, star points, ratings and LCM lines, as HPM data,   #
# its fundamental operating point, the random angles of its units and the      #
# robust hosting capacity over its box.                                        #
#                                                                              #
# Changes to the input data, all declared per case: the vector groups,         #
# earthing and earthing impedances of the transformers, the zero-sequence      #
# impedance of the generators (an open zero sequence is xsc0 = Inf), the star  #
# points of three-winding units, the current ratings of the LCM branches and,  #
# for the exact model, the nominal 50 Hz positive-sequence π-section of every  #
# LCM branch at the fundamental (its series conductance aside: a case row has  #
# none). The scenario's dispatch is kept on the edited network.                #
################################################################################
# v0.4.0 - ported from the v0.3 network models (ExactPiModel, ScaledBranchModel) #
#          to UncertainLines, the pce dictionary to AngleUncertainty, moment   #
#          models and chance bounds                                            #
################################################################################

"the row of bus `i` in a table of `case` aligned with its `bus` table"
bus_index(case, i) = findfirst(b -> Int(b["bus_i"]) == i, case["bus"])
"the `bus_harmonics` row of bus `i`, created where the case has none"
function harmonics_row(case, i)
    haskey(case, "bus_harmonics") ||
        (case["bus_harmonics"] = [Dict{String, Any}() for _ in case["bus"]])
    return case["bus_harmonics"][bus_index(case, i)]
end
base_kv(case, i) = Float64(case["bus"][bus_index(case, i)]["baseKV"])

# The declared vector groups, earthing and earthing impedances [Ω, written in pu].
# A declared vector group makes the branch a transformer in HPM, see `harmonic_data`,
# also where its ratio is 1 and its angle 0 (e.g., IEEE30 branches 13, 14 and 16).
function transformers(rows, case)
    for (name, row) in pairs(rows)
        id = parse(Int, string(name))
        id <= length(case["branch"]) || error("declared transformer branch $id is absent")
        br = case["branch"][id]
        (Int(br["fbus"]), Int(br["tbus"])) == (row.f_bus, row.t_bus) ||
            error("transformer $id does not join declared buses $(row.f_bus)–$(row.t_bus)")
        br["vg"] = row.vg
        br["gnd1"], br["gnd2"] = row.gnd1, row.gnd2
        zb1 = base_kv(case, row.f_bus)^2 / case["baseMVA"]
        zb2 = base_kv(case, row.t_bus)^2 / case["baseMVA"]
        br["re1"], br["xe1"] = row.re1_ohm / zb1, row.xe1_ohm / zb1
        br["re2"], br["xe2"] = row.re2_ohm / zb2, row.xe2_ohm / zb2
    end
    return rows
end

# The declared zero-sequence impedance of the generators, `gen_sc` row by gen row.
# A generator whose zero sequence is open does not earth: `xsc0 = Inf`.
function generators(rows, case)
    for (name, row) in pairs(rows)
        k = parse(Int, string(name))
        k <= length(case["gen"]) || error("declared generator $k is absent")
        sc = case["gen_sc"][k]
        sc["rsc0"], sc["xsc0"] = get(row, :zero_sequence_open, false) ? (0.0, Inf) :
                                 (row.rsc0, row.xsc0)
    end
    return rows
end

# MATPOWER route comments remain the source of lengths, in meters after decoding.
# A converted network is a case file whose branch table carries a `length_m` column.
function source_network(config, ipopt)
    source = config.network
    source.kind == "scenario" && return ieee30_scenario(source.scenario, ipopt)
    file = normpath(joinpath(STUDIES, source.file))
    case = read_case(file)
    if source.kind == "matpower"
        text = read(file, String)
        table = match(r"mpc\.branch\s*=\s*\[(.*?)\];"s, text)
        for (id, line) in enumerate(filter(
            l -> !isempty(strip(l)) && !startswith(strip(l), "%"),
            split(table.captures[1], '\n')))
            route = match(r"(?:[lL]\s*=\s*|[,;]\s*)([0-9.]+)\s*km", line)
            if route !== nothing
                case["branch"][id]["length_m"] = 1e3parse(Float64, route.captures[1])
            end
        end
    end
    return (; case, fp = nothing)
end

function route_length(b, br, kv, zbase, config)
    row = getproperty(config.branches, Symbol(b))
    haskey(row, :length_m) && return route_length(row.length_m)
    if haskey(row, :route)
        return getproperty(config.routes, Symbol(row.route)).length_m
    end
    get(br, "length_m", 0.0) > 0 && return br["length_m"]
    haskey(br, "cable_km") && return 1e3br["cable_km"]
    config.network.kind == "scenario" && return 1e3br["x"] * zbase / OHL_X[kv]
    error("LCM branch $b has no route length in its source data")
end

# Fixed values and bounded records supply the nominal length in meters.
route_length(len::Real) = len
route_length(row::NamedTuple) = row.value

# A bounded branch length reads its coordinate in meters.
route_length(len::Real, b::Int) = len
route_length(row::NamedTuple, b::Int) = Base.Fix2(getproperty, Symbol("length_", b))

# The harmonic units are loads by their v0.3.0 id: the loaded buses in bus
# order, as PowerModels numbered them, or the table `load_order` of a converted
# network, the bus of every load by id.
load_buses(case) = haskey(case, "load_order") ? [Int(r["bus"]) for r in case["load_order"]] :
                   loaded_buses(case)
harmonic_units(count::Integer, case) = load_buses(case)[1:count]
harmonic_units(ids::Tuple, case) = load_buses(case)[sort(collect(ids))]

"""
    circuit_branches(branches, formulation, box)

The LCM circuit of every branch of `branches`, a record `(problem, coordinates,
len, zbase)` per branch, as `(zy, len, zbase)` with `zy(p, f[, sequence])` the
sequence impedance [Ω/m] and admittance [S/m] at the point `p` and the frequency
`f` [Hz]. Branches with the same problem function share one circuit and its
table of solves.
"""
function circuit_branches(branches, formulation, box)
    circuits = IdDict{Function, Any}()
    return Dict(b => (zy = get!(() -> LCMX.Circuit(br.problem, formulation, box,
                                    get(br, :coordinates, keys(nominal_point(box)))),
                          circuits, br.problem),
                      len = br.len, zbase = br.zbase)
                for (b, br) in branches)
end

"the circuits of `branches` as a model with a `branches` field, see [`circuit_branches`](@ref)"
circuit_model(branches, formulation, box) = (; branches = circuit_branches(branches, formulation, box))

"""
    per_length_lines(box, branches; f1)

The [`UncertainLines`](@ref) of `branches`, `(zy, len, zbase)` per branch: the
exact π-section of a `PerLengthLine` at every point of `box`.
"""
per_length_lines(box, branches; f1) = UncertainLines(box,
    p -> Dict(b => PerLengthLine((f, s) -> br.zy(p, f, s),
                                 br.len isa Function ? br.len(p) : br.len, br.zbase; f1)
              for (b, br) in branches))

"""
    scaled_lines(box, classes)

The [`UncertainLines`](@ref) of the lumped lines of `classes`, `branch => class`,
with the resistance, reactance and susceptance scaled by the coordinates
`kR_<class>`, `kL_<class>` and `kC_<class>` of `box`, 1 where `box` has none.
"""
function scaled_lines(box, classes)
    k(p, name, c) = Float64(get(p, Symbol(name, "_", c), 1.0))
    return UncertainLines(box,
        p -> Dict(b => ScaledLine(LumpedLine(); r = k(p, "kR", c), x = k(p, "kL", c),
                                  b = k(p, "kC", c))
                  for (b, c) in classes))
end

"the moment model of a case: the expansion, the exact moments or, without recombination, the worst case"
function moment_model(config)
    moments = get(config, :moments, "pce")
    moments in ("pce", "exact") || throw(ArgumentError("moments must be pce or exact"))
    get(config, :recombination, true) || return WorstCaseMoments()
    return moments == "exact" ? ExactMoments() : ExpansionMoments()
end

"the chance bound of a case, `bound` at risk `epsilon`"
function chance_bound(config)
    config.bound in ("gaussian", "cantelli") ||
        throw(ArgumentError("bound must be gaussian or cantelli"))
    return config.bound == "gaussian" ? GaussianBound(config.epsilon) :
           CantelliBound(config.epsilon)
end

"""
    angle_uncertainty(config, units)

The random angles of the harmonic sources `units`, in load order, from the
tables of `pce_params.jl`: the diode bridge of Table III, the thyristor bridge
of Table IV, or a mix of both, alternating by load order. Without recombination
an order the tables lack has a point support, which the worst case ignores.
"""
function angle_uncertainty(config, units)
    recombination = get(config, :recombination, true)
    hs = collect(config.harmonics)
    span(T, h) = !recombination && !haskey(T["harmonics"], h) ? (0.0, 0.0) :
                 Tuple(Float64.(Tuple(T["harmonics"][h])))
    shape(T) = (Float64(T["alpha_hat"]), Float64(T["beta_hat"]))
    population = get(config, :population, "diode")
    population == "thyristor" &&
        return AngleUncertainty(; support = Dict(h => span(PCE_PARAMS_THYRISTOR, h) for h in hs),
                                shape = shape(PCE_PARAMS_THYRISTOR))
    support = Dict(h => span(PCE_PARAMS, h) for h in hs)
    population == "diode" && return AngleUncertainty(; support, shape = shape(PCE_PARAMS))
    kind = Dict(u => (iseven(i) ? PCE_PARAMS_THYRISTOR : PCE_PARAMS) for (i, u) in enumerate(units))
    return AngleUncertainty(; support, shape = shape(PCE_PARAMS),
                            unit_support = Dict((u, h) => span(kind[u], h) for u in units for h in hs),
                            unit_shape = Dict(u => shape(kind[u]) for u in units))
end

"""
    dispatch!(case, fp, source)

Write the generator setpoints of `fp`, the operating point of the case `source`
at the fundamental, into the `gen` rows of `case`, an edit of `source` with the
same generators: `Pg`, `Qg` [MW, MVAr] and `Vg` [pu], and the voltage of their
buses, `Vm` [pu] and `Va` [deg]. A power flow of the edited
network then keeps the dispatch, as v0.3.0's power flow kept the dispatch of the
scenario.
"""
function dispatch!(case, fp, source)
    data = harmonic_data(source; harmonics = [1])
    for (u, g) in units(network(data))
        g isa Generator && haskey(fp.i_unit, u) || continue
        row = case["gen"][g.ext[:source_id]]
        v   = fp.v[g.node]
        S   = v * conj(fp.i_unit[u]) * case["baseMVA"]
        row["Pg"], row["Qg"], row["Vg"] = real(S), imag(S), abs(v)
        # the power flow holds a PV or reference node at the bus `Vm`, not the gen `Vg`
        bus = case["bus"][bus_index(case, Int(row["bus"]))]
        bus["Vm"], bus["Va"] = abs(v), rad2deg(angle(v))
    end
    return case
end

function study(path; all_coordinates = false)
    get(ENV, "SHHC_UNIT", "diode") == "diode" ||
        throw(ArgumentError("SHHC_UNIT must be unset or diode for these studies"))
    file = isfile(path) ? abspath(path) : joinpath(STUDIES, path)
    return study(file, record(case_rows(file)); all_coordinates)
end

# Resolve complete top-level records through a case's base chain.
function case_rows(file, ancestors = ())
    file in ancestors && throw(ArgumentError("cyclic case inheritance at $file"))
    rows = TOML.parsefile(file)
    haskey(rows, "base") || return rows
    name = rows["base"]
    basename(name) == name && !endswith(name, ".toml") ||
        throw(ArgumentError("base must name a case without a path or extension"))
    base = case_rows(joinpath(STUDIES, "cases", name * ".toml"), (ancestors..., file))
    return merge(base, rows)
end

function study(file, config; all_coordinates = false)
    # the angle tables are fixed when pce_params.jl is loaded: a case that needs the
    # refitted tables up to the 25th harmonic must run with SHHC_HMAX=25
    tables = get(config, :angle_tables, "h13")
    tables in ("h13", "h25") || throw(ArgumentError("angle_tables must be h13 or h25"))
    (tables == "h25") == SHHC_H25 || throw(ArgumentError(
        "angle_tables = \"$tables\" needs SHHC_HMAX=$(tables == "h25" ? "25" : "13") (or unset)"))
    recombination = get(config, :recombination, true)
    if haskey(config, :population)
        config.population in ("diode", "thyristor", "mix") ||
            throw(ArgumentError("population must be diode, thyristor or mix"))
        recombination || throw(ArgumentError("population requires recombination"))
        all(
            h -> haskey(PCE_PARAMS["harmonics"], h) &&
                 haskey(PCE_PARAMS_THYRISTOR["harmonics"], h),
            config.harmonics) ||
            throw(ArgumentError("population requires Table III and IV harmonic orders"))
    end
    # the robust hosting capacity of HPM is the absolute equality, as in every case
    get(config, :principle, "absolute equality") == "absolute equality" ||
        throw(ArgumentError("solve_rhhc solves the absolute equality only"))
    if haskey(config, :factor_data)
        source_file = joinpath(STUDIES, config.source_case)
        physical = record(case_rows(source_file))
        inherited = Base.structdiff(config,
            (; factor_data = nothing, source_case = nothing,
                classes = nothing, box = nothing, box_names = nothing, model = nothing))
        source = study(source_file, merge(physical, inherited); all_coordinates)
        return study(file, config, source)
    end
    mat = readrecord(joinpath(STUDIES, "data", "materials.toml"))
    records = readrecord(config)
    families = records.families
    box = parameterbox(config.box, families,
        all_coordinates ? Tuple(string.(keys(config.box))) : config.box_names,
        get(config, :branches, (;)))
    ipopt = optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0, "sb" => "yes")
    conic = optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
    source, scenario_fp = source_network(config, ipopt)
    case = deepcopy(source)
    transformers(get(config, :transformers, (;)), case)
    for bus in get(config, :star_points, ())
        bus_index(case, bus) === nothing && error("declared star point $bus is absent")
        harmonics_row(case, bus)["star_point"] = 1
    end
    generators(get(config, :generators, (;)), case)
    bindings = (;
        (k => (; (n => Symbol(v) for (n, v) in pairs(b))...)
    for (k, b) in pairs(get(config, :bindings, (;))))...)
    definitions = Dict{Tuple{String, String}, Function}()
    details = Dict{Int, NamedTuple}()
    branches = Dict{Int, NamedTuple}()
    for (name, row) in pairs(get(config, :branches, (;)))
        b = parse(Int, string(name))
        br = case["branch"][b]
        kv = base_kv(case, Int(br["fbus"]))
        zbase = kv^2 / case["baseMVA"]
        len = route_length(b, br, kv, zbase, config)
        if haskey(row, :rating)
            rating = getproperty(config.ratings, Symbol(row.rating))
            br["rateA"] = sqrt(3) * kv * rating.current_A / 1000      # MVA
        end
        key = (row.spec, row.formation)
        if !haskey(definitions, key)
            spec = specification(row.spec, row.formation, records)
            definitions[key] = problem(
                spec, families, formation(row.formation), mat, bindings)
        end
        spec = specification(row.spec, row.formation, records)
        layout = formation(row.formation)
        names = (spec.family_name, :EARTH,
            (haskey(layout, :structure) ? (layout.structure,) : ())...)
        # Generated member records identify a circuit's equivalent coordinates.
        declared = if haskey(records, :dataset)
            Tuple(n
            for n in keys(nominal_point(box))
            if haskey(records.dataset.coordinates, n) &&
                any(m -> m.circuit == row.spec * "/" * row.formation,
                    getproperty(records.dataset.coordinates, n).members))
        else
            Tuple(n
            for n in keys(nominal_point(box))
            if any(family -> n in values(get(bindings, family, (;))), names))
        end
        branches[b] = (problem = definitions[key],
            coordinates = declared,
            len = haskey(row, :length_m) ? route_length(row.length_m, b) : len,
            zbase = zbase)
        details[b] = (branch = b, f_bus = Int(br["fbus"]), t_bus = Int(br["tbus"]), kv = kv,
            spec = row.spec, formation = row.formation, coordinates = declared, len = len,
            circuit = row.spec * "/" * row.formation,
            source_x = br["x"] * zbase / (len / 1e3),
            source_c = br["b"] / (2π * config.f1 * zbase * (len / 1e3)))
    end
    circuits = Dict{Int, NamedTuple}()
    if config.model == "exact"
        circuits = circuit_branches(branches, CoaxialFormulation(transposition = true), box)
        lines = per_length_lines(box, circuits; f1 = config.f1)
        # the fundamental takes the nominal positive-sequence π-section of every
        # LCM branch, its series conductance aside: a case row has none
        for (b, model) in lines.lines(nominal_point(box))
            row = case["branch"][b]
            row["r"], row["x"], _, row["b"] = line_parameters(model, row, 1, PositiveSequence())
        end
    elseif config.model == "scaled"
        classes = Dict(b => Symbol(name) for (name, ids) in pairs(config.classes) for b in ids)
        lines = scaled_lines(box, classes)
    else
        throw(ArgumentError("model must be exact or scaled"))
    end
    loads = harmonic_units(config.units, case)
    all(i -> i in loaded_buses(case), loads) ||
        error("harmonic unit is absent from the source load table")
    st = source_study(case, loads; harmonics = [1; collect(config.harmonics)],
        line_models = lines.lines(nominal_point(box)))
    # the fundamental: the scenario's dispatch on the study's network, or the power flow
    scenario_fp === nothing || dispatch!(st.case, scenario_fp, source)
    fp = fundamental_point(harmonic_data(st.case; harmonics = [1]), ipopt;
        problem = HarmonicPowerFlowProblem)
    angles = angle_uncertainty(config, st.units)
    ids = unique(b -> details[b].circuit, sort(collect(keys(details))))
    lcm = config.model == "exact" ? Tuple(unique(circuits[b].zy for b in ids)) : ()
    return (; file, config, mat, families, box, branches = circuits, lines, details,
        case = st.case, data = st.data, fp, units = st.units, bus = st.bus, angles,
        moments = moment_model(config), bound = chance_bound(config), ipopt, conic, lcm)
end

"the [`RobustSetup`](@ref) of the study `s`, over `lines`, its own by default"
robust_setup(s; lines = s.lines) = RobustSetup(s.data, s.fp, s.angles, lines;
    moments = s.moments, angle_reference = LocalAngle(), bound = s.bound)

"the robust hosting capacity of the study `s` over `lines`, its own by default"
robust(s; lines = s.lines, kwargs...) = solve_rhhc(robust_setup(s; lines), s.conic; kwargs...)

"""
    pi_section(s, b, p, h, sequence = PositiveSequence()) -> (; r, x, g, b)

The π-section of branch `b` of the study `s` at the point `p` of its box and the
order `h`, in per unit: the series resistance and reactance and the total shunt
conductance and susceptance.
"""
pi_section(s, b, p, h, sequence = PositiveSequence()) = NamedTuple{(:r, :x, :g, :b)}(
    line_parameters(s.lines.lines(p)[b], s.case["branch"][b], Int(h), sequence))

"the branches of the study `s` that have a line model of its own"
uncertain_branches(s) = sort(collect(keys(s.lines.lines(nominal_point(s.box)))))

"the uncertain lines of `s` held at the nominal point: a box of zero width"
function nominal_lines(s)
    box = s.box
    box0 = ParameterBox(box.names, box.nominal, box.nominal, box.nominal, box.scale)
    return UncertainLines(box0, s.lines.lines)
end

"the stochastic hosting capacity of the study `s` at the nominal point, by the robust method on a box of zero width"
nominal_capacity(s; kwargs...) = robust(s; lines = nominal_lines(s), nbackground = 0,
    vertices = false, corners = false, kwargs...)

function circuits(s)
    ids = sort(collect(keys(s.details)))
    return unique(b -> s.details[b].circuit, ids)
end

function header(io, s)
    println(io, "git commit: ", readchomp(`git -C $STUDIES rev-parse HEAD`))
    println(io,
        "LCM version: ", pkgversion(LineCableModels))
    println(io, "case: ", relpath(s.file, dirname(dirname(STUDIES))))
    println(io, "threads: ", Threads.nthreads(), "; solver: Clarabel")
    println(io,
        "angle tables: ",
        SHHC_H25 ? "refitted up to the 25th harmonic (SHHC_HMAX=25)" :
        "up to the 13th harmonic",
        "; moments: ",
        nameof(typeof(s.moments)))
end

function declarations(io, s)
    isempty(get(s.config, :transformers, (;))) && return
    println(io, "Transformer vector groups are applied to tapped branches.")
    println(io, "HPM applies winding earthing in the zero sequence.")
    for (id, row) in sort(collect(pairs(s.config.transformers)); by = x -> parse(Int, string(first(x))))
        zb1 = base_kv(s.case, row.f_bus)^2 / s.case["baseMVA"]
        zb2 = base_kv(s.case, row.t_bus)^2 / s.case["baseMVA"]
        println(io, "branch ", id, " (", row.f_bus, "–", row.t_bus, "): vg=", row.vg,
            " gnd1=", row.gnd1, " gnd2=", row.gnd2,
            " re1=", row.re1_ohm / zb1, " xe1=", row.xe1_ohm / zb1,
            " re2=", row.re2_ohm / zb2, " xe2=", row.xe2_ohm / zb2, " [pu]")
        println(io, row.note)
        haskey(row, :resistance_note) && println(io, row.resistance_note)
    end
end

function factor_values(values, p, family)
    kR, kL, kC = (get(p, Symbol("k", name, "_", family), 1.0) for name in ("R", "L", "C"))
    return (z = complex(kR * real(values.z), kL * imag(values.z)),
        y = complex(real(values.y), kC * imag(values.y)))
end

# The circuit `original` at its `nominal` point, its sequences scaled by the
# family factors of `p`: `(p, f)` gives every sequence, `(p, f, sequence)` one.
function factor_callable(original, nominal, family)
    return (p, f, sequences...) -> begin
        isempty(sequences) && return (;
            (name => factor_values(value, p, family)
             for (name, value) in pairs(original(nominal, f)))...)
        return factor_values(original(nominal, f, only(sequences)), p, family)
    end
end

function study(file, config, source)
    dataset = readrecord(joinpath(STUDIES, config.factor_data))
    declarations = (;
        (name => (nominal = row.nominal, lower = row.lower,
             upper = row.upper, scale = row.scale)
    for (name, row) in pairs(dataset.coordinates))...)
    box = parameterbox(declarations, source.families, config.box_names, get(config, :branches, (;)))
    return study(file, config, source, box)
end

# A factor level keeps the source's network, operating point and angles: its
# lines are the source's circuits at their nominal point, scaled by the factors,
# or the lumped lines of its classes, scaled.
function study(file, config, source, box)
    classes = Dict(b => Symbol(name) for (name, ids) in pairs(config.classes) for b in ids)
    if config.model == "exact"
        p = nominal_point(source.box)
        branches = Dict(b => (zy = factor_callable(row.zy, p, classes[b]),
                            len = row.len isa Function ? row.len(p) : row.len, zbase = row.zbase)
        for (b, row) in source.branches)
        lines = per_length_lines(box, branches; f1 = config.f1)
    else
        branches = Dict{Int, NamedTuple}()
        lines = scaled_lines(box, classes)
    end
    return merge(source, (; file, config, box, branches, lines))
end

"the number of LCM solves of the study `s`: the sum of its circuits' table sizes"
lcm_solves(s) = sum((length(c.sequences) for c in s.lcm); init = 0)
