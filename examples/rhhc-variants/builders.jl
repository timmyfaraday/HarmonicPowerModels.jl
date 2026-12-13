using HarmonicPowerModels, LineCableModels, Ipopt, Clarabel
using Printf, LinearAlgebra, TOML
import LineCableModels.Commons: nominal
import HarmonicPowerModels.JuMP: optimizer_with_attributes

const STUDIES = @__DIR__
const LCMX = Base.get_extension(HarmonicPowerModels, :HarmonicPowerModelsLineCableModelsExt)
const METHOD = (difference_step = 1e-4, zero_band = 1e-6,
    subdivision_depth = 6, sharing_tolerance = 1e-10,
    verification_samples = 4096, admission_threshold = 1e-3,
    interior_starts = (corners = true, center = true),
    interior_tolerance = 1e-10, interior_iterations = 32)
include(joinpath(STUDIES, "..", "shhc", "pce_params.jl"))
include(joinpath(STUDIES, "..", "shhc", "ieee30_scenarios.jl"))
BLAS.set_num_threads(1)

# Decode each TOML record once. The files keep the quantities and their citations.
record(x) = x
record(x::AbstractVector) = Tuple(record(v) for v in x)
function record(x::AbstractDict)
    haskey(x, "value") && !haskey(x, "lower") && !haskey(x, "upper") &&
        return record(x["value"])
    return (; (Symbol(k) => record(v) for (k, v) in x)...)
end
readrecord(path) = record(TOML.parsefile(path))

function metal(row, reference; rho = row.rho,
        mu_r = get(row, :mu_r, reference.mu_r), temperature = reference.temperature)
    return Material(:conductor,
        rho * (1 + row.alpha * (temperature - reference.temperature)),
        get(row, :eps_r, reference.eps_r), mu_r, reference.temperature, row.alpha)
end
function dielectric(row; eps_r = row.eps_r)
    Material(:insulator, row.rho, eps_r; tan_delta = get(row, :tan_delta, 0.0))
end
semiconductor(row) = Material(:semicon, row.rho, row.eps_r)

"""
    equivalent(source::CableDesign)

Build plain tubes and annular layers from the public LCM blueprint of `source`.
Keep terminal names and materials. Radii are in meters. This path serves designs
with one concentric assembly at the origin and no helical dielectric correction.
"""
function equivalent(source::CableDesign)
    blueprint = make_blueprint(source)
    length(blueprint.positions) == 1 && only(blueprint.positions) == (0, 0) ||
        error("equivalent design needs one assembly at the origin")
    parts = AbstractCablePart[]
    for (k, (r_in, r_ex)) in enumerate(zip(blueprint.r_in, blueprint.r_ex))
        shape = iszero(r_in) ? Circular(r_ex) : Tubular(r_in, r_ex)
        push!(parts, Terminal(source.terminals[k].name,
            Region(Symbol("tube_", k), shape, blueprint.material[k])))
        for l in blueprint.dielectric_ranges[k]
            push!(parts, Region(Symbol("layer_", l),
                Tubular(blueprint.dielectric_r_in[l], blueprint.dielectric_r_ex[l]),
                blueprint.dielectric_material[l]))
        end
    end
    return build(CableDesign, source.id, parts...)
end

function specification(name)
    row = readrecord(joinpath(STUDIES, "data", "specs", name * ".toml"))
    return merge(row, (
        family = Val(Symbol(row.family)), family_name = Symbol(row.family), name = name))
end

function formation(name)
    row = readrecord(joinpath(STUDIES, "data", "formations", name * ".toml"))
    haskey(row, :structure) && (row = merge(row, (structure = Symbol(row.structure),)))
    return merge(row,
        (name = name, kind = Val(Symbol(row.kind)),
            reference = Val(Symbol(get(row, :reference, "support")))))
end

function coordinates(family, bindings, p)
    return (;
        (k => (haskey(bindings, k) ? get(p, getproperty(bindings, k), row.nominal) :
          row.nominal)
    for (k, row) in pairs(family))...)
end

# A signed normalized coordinate selects each product's registered interval.
function interpolate(row, coordinate)
    width = coordinate < zero(coordinate) ? row.nominal - row.lower :
            row.upper - row.nominal
    return row.nominal + coordinate * width
end

function design(::Val{:TOM}, spec, q, mat; temperature = q.theta)
    aluminum = metal(mat.tom_aluminium, mat.reference; temperature)
    copper = metal(mat.tom_copper, mat.reference; temperature)
    semicon = semiconductor(mat.tom_semicon)
    xlpe = dielectric(mat.tom_xlpe; eps_r = q.eps_xlpe)
    pe = dielectric(mat.tom_pe)
    return @design "TOM-630" begin
        @terminal :core begin
            core(aluminum; r = q.r_core)
        end
        screen(semicon; t = spec.t_sc1, tag = :semicon_inner)
        insulation(xlpe; t = q.t_xlpe)
        screen(semicon; t = spec.t_sc2, tag = :semicon_outer)
        @terminal :sheath begin
            sheath(copper; t = spec.t_tube)
        end
        jacket(pe; t = spec.t_jkt)
    end
end

function design(::Val{:U33}, spec, q, mat; temperature = q.theta)
    radius = interpolate(spec.d_c, q.d_c) / 2
    aluminum = metal(mat.aluminium, mat.reference;
        rho = interpolate(spec.R20, q.R20) * π * radius^2, temperature)
    copper = metal(mat.copper, mat.reference; rho = q.rho_copper, temperature)
    inner = semiconductor(merge(mat.semicon_inner, (
        rho = q.rho_inner, eps_r = q.eps_semicon)))
    outer = semiconductor(merge(mat.semicon_outer, (
        rho = q.rho_outer, eps_r = q.eps_semicon)))
    xlpe = dielectric(merge(mat.xlpe, (rho = q.rho_xlpe, tan_delta = q.tand_xlpe)); eps_r = q.eps)
    pvc = dielectric(merge(mat.pvc, (rho = q.rho_jacket, eps_r = q.eps_jacket)))
    inner_thickness = interpolate(spec.t_sc1, q.t_sc1)
    screen_radius = radius + inner_thickness + q.t_ins + q.t_sc2
    tube = sqrt(screen_radius^2 + q.rho_copper / (π * q.Rscreen)) - screen_radius
    thickness = interpolate(spec.t_jkt, q.t_jkt) + q.d_wire - tube
    return @design "U33" begin
        @terminal :core begin
            core(aluminum; r = radius)
        end
        screen(inner; t = inner_thickness, tag = :semicon_inner)
        insulation(xlpe; t = q.t_ins)
        screen(outer; t = q.t_sc2, tag = :semicon_outer)
        @terminal :sheath begin
            sheath(copper; t = tube)
        end
        jacket(pvc; t = thickness)
    end
end

# Candidate study MV cables use a solid core and an equal-area copper screen tube.
# The jacket fills the difference between the wire envelope and the tube.
function design(::Union{Val{:U36}, Val{:U11}}, spec, q, mat; temperature = q.theta)
    radius = q.d_c / 2
    aluminum = metal(mat.aluminium, mat.reference;
        rho = q.R20 * π * radius^2, temperature)
    copper = metal(mat.copper, mat.reference; rho = q.rho_copper, temperature)
    inner = Material(:semicon, q.rho_inner, q.eps_semicon)
    outer = Material(:semicon, q.rho_outer, q.eps_semicon)
    xlpe = Material(:insulator, q.rho_ins, q.eps; tan_delta = q.tand)
    protection = Material(:insulator, q.rho_jacket, q.eps_jacket)
    screen_radius = radius + q.t_sc1 + q.t_ins + q.t_sc2
    area = spec.screen_count * π * q.d_wire^2 / 4
    tube = sqrt(screen_radius^2 + area / π) - screen_radius
    return @design spec.name begin
        @terminal :core begin
            core(aluminum; r = radius)
        end
        screen(inner; t = q.t_sc1, tag = :semicon_inner)
        insulation(xlpe; t = q.t_ins)
        screen(outer; t = q.t_sc2, tag = :semicon_outer)
        @terminal :sheath begin
            sheath(copper; t = tube)
        end
        jacket(protection; t = q.t_jkt + q.d_wire - tube)
    end
end

# Variant: round copper core with the Milliken DC resistance.
function design(::Val{:U155}, spec, q, mat; temperature = q.theta)
    radius = q.d_c / 2
    conductor = metal(mat.copper, mat.reference;
        rho = q.R20 * π * radius^2, temperature)
    copper = metal(mat.copper, mat.reference; rho = q.rho_copper, temperature)
    inner = Material(:semicon, q.rho_inner, q.eps_semicon)
    outer = Material(:semicon, q.rho_outer, q.eps_semicon)
    xlpe = Material(:insulator, q.rho_ins, q.eps; tan_delta = q.tand)
    protection = Material(:insulator, q.rho_jacket, q.eps_jacket)
    screen_radius = radius + q.t_sc1 + q.t_ins + q.t_sc2
    area = spec.screen_count * π * q.d_wire^2 / 4
    tube = sqrt(screen_radius^2 + area / π) - screen_radius
    return @design spec.name begin
        @terminal :core begin
            core(conductor; r = radius)
        end
        screen(inner; t = q.t_sc1, tag = :semicon_inner)
        insulation(xlpe; t = q.t_ins)
        screen(outer; t = q.t_sc2, tag = :semicon_outer)
        @terminal :sheath begin
            sheath(copper; t = tube)
        end
        jacket(protection; t = q.t_jkt + q.d_wire - tube)
    end
end

# The coaxial formulation needs one concentric assembly per cable.
# Variant: three unscreened single cores replace the NYY multicore construction.
function design(::Val{:NYY}, spec, q, mat; temperature = q.theta)
    radius = q.d_c / 2
    copper = metal(mat.copper, mat.reference;
        rho = q.R20 * π * radius^2, temperature)
    pvc = Material(:insulator, q.rho_ins, q.eps; tan_delta = q.tand)
    protection = Material(:insulator, q.rho_jacket, q.eps_jacket)
    return @design spec.name begin
        @terminal :core begin
            core(copper; r = radius)
        end
        insulation(pvc; t = q.t_ins)
        jacket(protection; t = q.t_jkt)
    end
end

# A concentric strand has 1 + 3k(k + 1) wires and spans 2k + 1 diameters.
strandspan(count) = 2 * ((isqrt(12count - 3) - 3) ÷ 6) + 1

"""
    construction(spec, q, inner, outer)

Resolve the steel course counts and the dimensionless steel and aluminum lay ratios.
Keep the supplied effective inner and outer aluminum lays unchanged.
"""
function construction(spec, q, inner, outer)
    steel_courses = Tuple(6i for i in 1:((strandspan(spec.n_steel) - 1) ÷ 2))
    steel_lays = accumulate(min,
        Tuple(i == 1 ? q.lay_steel : q.lay_steel_outer for i in eachindex(steel_courses)))
    aluminum_lays = Tuple(i == length(spec.courses) ? outer :
                          i == 1 ? inner : min(q.lay_middle, inner)
    for i in eachindex(spec.courses))
    return (; steel_courses, steel_lays, aluminum_lays)
end

"""
    construction(spec, q, reference, da, ds, inner, outer)

Compute mass in kg/m, metal area in square meters and outside
diameter in meters from the supplied wire diameters. Each component mass scales
with wire area and the ratio of its summed helical wire lengths to their nominal values.
The caller supplies the effective inner and outer aluminum lays unchanged.
"""
function construction(spec, q, reference, da, ds, inner, outer)
    recipe = construction(spec, q, inner, outer)
    nominal_lays = (i == length(spec.courses) ? reference.lay_outer :
                    i == 1 ? reference.lay_inner : reference.lay_middle
    for i in eachindex(spec.courses))
    aluminum = spec.mass_al *
               sum(n * sqrt(1 + (π / lay)^2)
    for (n, lay) in zip(spec.courses, recipe.aluminum_lays)) /
               sum(n * sqrt(1 + (π / lay)^2)
    for (n, lay) in zip(spec.courses, nominal_lays))
    steel = spec.mass_st *
            (1 + sum(
        (n * sqrt(1 + (π / lay)^2)
        for (n, lay) in zip(recipe.steel_courses, recipe.steel_lays)); init = 0.0)) /
            (1 + sum(
        (n * sqrt(1 + (π / (i == 1 ? reference.lay_steel : reference.lay_steel_outer))^2)
        for (i, n) in enumerate(recipe.steel_courses));
        init = 0.0))
    # The six-wire aluminum course needs a center circle at least one wire diameter across.
    core_diameter = first(spec.courses) == 6 ? max(strandspan(spec.n_steel) * ds, da) :
                    strandspan(spec.n_steel) * ds
    diameter = core_diameter + 2length(spec.courses) * da
    mass = aluminum * (da / spec.d_aluminium.nominal)^2 +
           steel * (ds / spec.d_steel.nominal)^2
    area = π * (spec.n_aluminium * da^2 + spec.n_steel * ds^2) / 4
    return (;
        da, ds, inner = first(recipe.aluminum_lays), outer = last(recipe.aluminum_lays),
        diameter, mass, area)
end

# EN 50182:2001 5.4 and 5.7.3 constrain diameter and mass jointly.
function realize(spec, q, reference)
    inner = min(q.lay_inner, spec.n_steel > 7 ?
                             min(q.lay_steel, q.lay_steel_outer) : q.lay_steel)
    outer = min(q.lay_outer, inner,
        length(spec.courses) > 2 ? q.lay_middle : inner)
    da = interpolate(spec.d_aluminium, q.d_aluminium)
    ds = interpolate(spec.d_steel, q.d_steel)
    physical = construction(spec, q, reference, da, ds, inner, outer)
    factor = one(da + ds)
    if !(spec.diameter.lower <= physical.diameter <= spec.diameter.upper &&
         spec.mass.lower <= physical.mass <= spec.mass.upper)
        low = zero(factor)
        high = factor
        for _ in 1:100
            trial = (low + high) / 2
            a = spec.d_aluminium.nominal + trial * (da - spec.d_aluminium.nominal)
            d = spec.d_steel.nominal + trial * (ds - spec.d_steel.nominal)
            physical = construction(spec, q, reference, a, d, inner, outer)
            if spec.diameter.lower <= physical.diameter <= spec.diameter.upper &&
               spec.mass.lower <= physical.mass <= spec.mass.upper
                low = trial
            else
                high = trial
            end
        end
        factor = low
        # The converged feasible point lies on one diameter or mass limit.
        a0 = spec.d_aluminium.nominal + factor * (da - spec.d_aluminium.nominal)
        d0 = spec.d_steel.nominal + factor * (ds - spec.d_steel.nominal)
        physical = construction(spec, q, reference, a0, d0, inner, outer)
        limits = ((:diameter, spec.diameter.lower), (:diameter, spec.diameter.upper),
            (:mass, spec.mass.lower), (:mass, spec.mass.upper))
        active = argmin(map(limits) do (quantity, bound)
            abs(nominal(getproperty(physical, quantity)) - bound) / abs(bound)
        end)
        quantity, bound = limits[active]
        delta_a = nominal(da) - spec.d_aluminium.nominal
        delta_d = nominal(ds) - spec.d_steel.nominal
        if quantity === :diameter
            slope = 2length(spec.courses) * delta_a + strandspan(spec.n_steel) * delta_d
        else
            # Mass is A*a^2 + S*d^2 at fixed lays. Evaluate its two
            # coefficients on plain inputs, then differentiate analytically.
            q0, ref0 = map(nominal, q), map(nominal, reference)
            i0, o0 = nominal(inner), nominal(outer)
            A = construction(spec, q0, ref0, 1.0, 0.0, i0, o0).mass
            S = construction(spec, q0, ref0, 0.0, 1.0, i0, o0).mass
            slope = 2A * nominal(a0) * delta_a + 2S * nominal(d0) * delta_d
        end
        correction = (getproperty(physical, quantity) - bound) / slope
        factor -= correction - nominal(correction)
        da = spec.d_aluminium.nominal + factor * (da - spec.d_aluminium.nominal)
        ds = spec.d_steel.nominal + factor * (ds - spec.d_steel.nominal)
    end
    return merge(construction(spec, q, reference, da, ds, inner, outer), (; factor))
end

"""
    effective(kind, spec, q, reference, structure, row)

Map family inputs to the values consumed by a circuit design. For ACSR, keep the
realized construction and phase temperature in degrees Celsius as separate values.
"""
effective(kind, spec, q, reference, structure, row) = (; q, reference, structure)
function effective(::Val{:ACSR}, spec, q, reference, structure, row)
    temperature = haskey(row, :structure) ? max(q.theta, structure.ambient) : q.theta
    return (; q, reference, structure, temperature, realized = realize(spec, q, reference))
end

"""
    physical_inputs(spec, families, layout, bindings, p)

Resolve a source point and apply the construction and temperature maps once.
Return a record of effective values and earth inputs.
"""
function physical_inputs(spec, families, layout, bindings, p)
    family = getproperty(families, spec.family_name)
    q = coordinates(family, get(bindings, spec.family_name, (;)), p)
    reference = coordinates(family, (;), (;))
    structure = haskey(layout, :structure) ?
                coordinates(getproperty(families, layout.structure), get(bindings, layout.structure, (;)), p) :
                layout
    ground = coordinates(families.EARTH, get(bindings, :EARTH, (;)), p)
    return physical_inputs(spec.family, spec,
        effective(spec.family, spec, q, reference, structure, layout), ground)
end

"""
    effective_problem(spec, physical, layout, mat, f)

Build a problem from effective construction values at frequency `f` in hertz.
The design path consumes the realized construction and phase temperature.
"""
function effective_problem(spec, physical, layout, mat, f)
    conductor, positions = arrangement(spec.family, spec, physical, layout, mat)
    circuit = system(positions.kind, conductor, positions)
    soil = homogeneous(rho = physical.ground.rho, eps_r = physical.ground.eps)
    return LineParametersProblem(circuit, soil;
        temperature = mat.reference.temperature, frequencies = [f])
end

function design(::Val{:ACSR}, spec, q, mat; temperature = q.theta, realized)
    steel = metal(mat.s1a, mat.reference; rho = q.rho_steel, mu_r = q.mu_steel, temperature)
    aluminum = metal(mat.al1, mat.reference; rho = q.rho_aluminium, temperature)
    da, ds = realized.da, realized.ds
    recipe = construction(spec, q, realized.inner, realized.outer)
    core_diameter = first(spec.courses) == 6 ? max(strandspan(spec.n_steel) * ds, da) :
                    strandspan(spec.n_steel) * ds
    core = stranded(steel; shape = Circular(ds / 2),
        n = (1, recipe.steel_courses...), lay = LayRatio.((q.lay_steel, recipe.steel_lays...)),
        boundary = Circular(core_diameter / 2), tag = :steel)
    courses = Tuple(wires(aluminum; shape = Circular(da / 2), n = count,
                        lay = LayRatio(lay), tag = Symbol("aluminium_", i))
    for (i, (count, lay)) in enumerate(zip(spec.courses, recipe.aluminum_lays)))
    return build(CableDesign, "ACSR", Terminal(:core, Stack(core, courses...)))
end

function design(::Val{:O132}, spec, q, mat; temperature = q.ambient)
    steel = metal(mat.s1a, mat.reference; rho = q.rho_steel, mu_r = q.mu_steel, temperature)
    return @design spec.name begin
        @terminal :core begin
            stranded(steel; shape = Circular(q.diameter / 2), n = (1, spec.count - 1),
                lay = LayRatio(q.lay), boundary = Circular(strandspan(spec.count) *
                                                         q.diameter / 2))
        end
    end
end

centre(::Val{:centre}, row, spacing) = Placement(0.0, -row.depth)
centre(::Val{:lower}, row, spacing) = Placement(0.0, -row.depth + spacing / (2sqrt(3)))

function system(::Val{:trefoil}, conductor, row)
    spacing = 2r_ex(conductor.outer)
    positions = trefoil(conductor; spacing, at = centre(row.reference, row, spacing))
    return build(CableSystem, fill(conductor, 3), positions;
        connections = [[:core => k, :sheath => 0] for k in 1:3], id = "trefoil", line_length = 1.0)
end

function system(::Val{:unscreened}, conductor, row)
    spacing = 2r_ex(conductor.outer)
    positions = trefoil(conductor; spacing, at = centre(row.reference, row, spacing))
    return build(CableSystem, fill(conductor, 3), positions;
        connections = [[:core => k] for k in 1:3], id = "trefoil", line_length = 1.0)
end

function system(::Val{:overhead}, conductor, row)
    # The parabolic span's mean height is support height minus two thirds of the sag.
    positions = [Placement(x, h - (2 / 3) * row.phase_sag)
                 for (x, h) in zip(row.phase_x, row.phase_height)]
    if !haskey(row, :earth_wire)
        return build(CableSystem, fill(conductor, 3), positions;
            connections = [[:core => k] for k in 1:3], id = row.name, line_length = 1.0)
    end
    append!(positions,
        [Placement(x, h - (2 / 3) * row.shield_sag)
         for (x, h) in zip(row.shield_x, row.shield_height)])
    count = length(positions) - 3
    return build(CableSystem, vcat(fill(conductor, 3), fill(row.shield, count)), positions;
        connections = vcat([[:core => k] for k in 1:3], fill([:core => 0], count)),
        id = row.name, line_length = 1.0)
end

function problem(spec, families, row, mat, bindings)
    layout = haskey(row, :earth_wire) ?
             merge(row, (shield_spec = specification(row.earth_wire),)) : row
    return (p, f) -> effective_problem(spec,
        physical_inputs(spec, families, layout, bindings, p), layout, mat, f)
end

# The register uses a level parabolic span and small elastic and thermal strains.
function sag(span, mass, area, modulus, expansion, reference, theta, theta0, gravity)
    load = mass * gravity
    tension0 = load * span^2 / (8reference)
    low = zero(theta + modulus + reference)
    high = zero(low) + span
    for _ in 1:100
        value = (low + high) / 2
        tension = load * span^2 / (8value)
        residual = 8(value^2 - reference^2) / (3span^2) -
                   (tension - tension0) / (modulus * area) - expansion * (theta - theta0)
        if residual > 0
            high = value
        else
            low = value
        end
    end
    x0 = (low + high) / 2
    tension = load * span^2 / (8x0)
    residual = 8(x0^2 - reference^2) / (3span^2) -
               (tension - tension0) / (modulus * area) - expansion * (theta - theta0)
    residual_x = 16x0 / (3span^2) + load * span^2 / (8modulus * area * x0^2)
    correction = residual / residual_x
    return x0 - (correction - nominal(correction))
end

function arrangement(::Val{:TOM}, spec, q, reference, structure, row, mat)
    return design(spec.family, spec, q, mat), row
end

function arrangement(::Val{:U33}, spec, q, reference, structure, row, mat)
    return design(spec.family, spec, q, mat), merge(row, (depth = q.depth,))
end

function arrangement(kind, spec, physical, row, mat)
    return arrangement(
        kind, spec, physical.q, physical.reference, physical.structure, row, mat)
end

function arrangement(
        ::Union{Val{:U36}, Val{:U11}, Val{:U155}}, spec, q, reference, structure, row, mat)
    return design(spec.family, spec, q, mat), merge(row, (depth = q.depth,))
end

function arrangement(::Val{:NYY}, spec, q, reference, structure, row, mat)
    return design(spec.family, spec, q, mat),
    merge(row, (depth = q.depth, kind = Val(:unscreened)))
end

function arrangement(::Val{:ACSR}, spec, physical, row, mat)
    (; q, structure, temperature, realized) = physical
    conductor = design(spec.family, spec, q, mat; temperature, realized)
    haskey(row, :structure) || return conductor, row
    phase_sag = sag(structure.span, realized.mass, realized.area,
        get(spec, :E, q.E) * 1e9, get(spec, :expansion, q.expansion),
        structure.phase_sag, temperature, structure.reference_theta, structure.gravity)
    haskey(row, :earth_wire) || return conductor, merge(row, (; phase_sag))
    wire = row.shield_spec
    shield = design(wire.family, wire, structure, mat)
    wire_area = π * structure.diameter^2 / 4
    wire_mass = structure.density * wire_area *
                (1 + (wire.count - 1) * sqrt(1 + (π / structure.lay)^2))
    shield_sag = sag(structure.span, wire_mass, wire.count * wire_area, structure.E * 1e9,
        structure.expansion, structure.shield_sag, structure.ambient,
        structure.reference_theta, structure.gravity)
    return conductor, merge(row, (; phase_sag, shield_sag, shield))
end

# The scan uses three earthwire copies as phases to check their DC resistance.
function arrangement(::Val{:O132}, spec, q, reference, structure, row, mat)
    conductor = design(spec.family, spec, q, mat)
    return conductor,
    merge(row, (phase_sag = structure.phase_sag,
        shield_sag = structure.shield_sag, shield = conductor))
end

function parameterbox(rows, families, names, branches)
    for (name, row) in pairs(branches)
        haskey(row, :route) && haskey(row, :length_m) &&
            throw(ArgumentError("branch $name declares both route and length_m"))
    end
    entries = map(names) do text
        name = Symbol(text)
        row = getproperty(rows, name)
        values = haskey(row, :family) ?
                 getproperty(getproperty(families, Symbol(row.family)),
            Symbol(row.coordinate)) : row
        return name =>
            (values.nominal, values.lower, values.upper,
                Symbol(get(values, :scale, "linear") == "registered" ? "linear" :
                       get(values, :scale, "linear")))
    end
    lengths = (Symbol("length_", name) =>
                   (len.value, len.lower, len.upper, :linear)
    for (name, row) in sort(collect(pairs(branches)); by = x -> parse(Int, string(first(x))))
    if haskey(row, :length_m)
    for len in (row.length_m,) if len isa NamedTuple)
    return ParameterBox(entries..., lengths...)
end

"""
    equivalent_values(source, kind)

Describe plain-tube equivalents by positive radial widths in meters, operating
DC resistances in ohms per meter, and material properties. The widths reconstruct
the blueprint radii. Contact formations retain their geometric spacing law.
"""
function equivalent_values(source::LineParametersProblem, kind)
    rows = Pair{String, Float64}[]
    formulation = CoaxialFormulation(transposition = true)
    for (k, design) in enumerate(source.system.designs)
        blueprint = make_blueprint(design)
        for (i, (r_in, r_ex, material)) in
            enumerate(zip(blueprint.r_in, blueprint.r_ex, blueprint.material))
            prefix = "cable.$k.tube.$i."
            i == 1 && push!(rows, prefix * "hole" => r_in)
            push!(rows, prefix * "width" => r_ex - r_in)
            rho = formulation.resistivity(material, source.temperature)
            push!(rows, prefix * "resistance" => rho / (π * (r_ex^2 - r_in^2)))
            push!(rows, prefix * "mu_r" => material.mu_r)
        end
        for (i, (r_in, r_ex, material)) in enumerate(zip(blueprint.dielectric_r_in,
            blueprint.dielectric_r_ex, blueprint.dielectric_material))
            prefix = "cable.$k.layer.$i."
            push!(rows, prefix * "width" => r_ex - r_in)
            for field in (:rho, :eps_r, :mu_r, :tan_delta)
                push!(rows, prefix * string(field) => getproperty(material, field))
            end
        end
    end
    append!(rows, placement_values(kind, source))
    length(source.earth.layers) == 2 || error("equivalent values need homogeneous earth")
    for field in (:rho, :eps_r, :mu_r)
        push!(rows, "earth.$field" => getproperty(last(source.earth.layers), field))
    end
    return rows
end

function placement_values(::Val{:trefoil}, source)
    conductor = first(source.system.designs)
    relative = trefoil(conductor; spacing = 2support(conductor.outer))
    center = first(source.system.placements) * inv(first(relative))
    return ["formation.x" => center.x, "formation.y" => center.y]
end
function placement_values(::Val{:overhead}, source)
    return ["cable.$k.$field" => getproperty(p, field)
            for (k, p) in enumerate(source.system.placements) for field in (:x, :y)]
end

"""
    equivalent(source, values, kind)

Reconstruct plain tubes and annular layers from `equivalent_values`. Tube
resistivity equals DC resistance times metal area at the operating temperature.
Keep the source connections and formation, with its equivalent placement inputs.
"""
function equivalent(source::LineParametersProblem, values::AbstractDict, kind)
    mat = (reference = (temperature = source.temperature,),)
    designs = [design(Val(:equivalent), specification(conductor, k, values), (;), mat)
               for (k, conductor) in enumerate(source.system.designs)]
    positions = equivalent_positions(kind, source, designs, values)
    connections = [[design.terminals[row.terminal].name => row.connection
                    for row in source.system.terminals if row.cable == k]
                   for (k, design) in enumerate(source.system.designs)]
    circuit = build(CableSystem, designs, positions; connections,
        id = source.system.id, line_length = source.system.line_length)
    soil = homogeneous(rho = values["earth.rho"], eps_r = values["earth.eps_r"],
        mu_r = values["earth.mu_r"])
    return LineParametersProblem(circuit, soil;
        temperature = source.temperature, frequencies = source.frequencies)
end

function equivalent_positions(::Val{:trefoil}, source, designs, values)
    conductor = first(designs)
    return trefoil(conductor; spacing = 2support(conductor.outer),
        at = Placement(values["formation.x"], values["formation.y"]))
end
function equivalent_positions(::Val{:overhead}, source, designs, values)
    return [Placement(values["cable.$k.x"], values["cable.$k.y"])
            for k in eachindex(designs)]
end

"""
    readrecord(config::NamedTuple)

Read the physical families and, for a generated equivalent case, its coordinate
records. Keep the physical families available to the unchanged catalogue checks.
"""
function readrecord(config::NamedTuple)
    families = (;
        (Symbol(splitext(name)[1]) =>
             readrecord(joinpath(STUDIES, "data", "families", name))
    for name in sort(readdir(joinpath(STUDIES, "data", "families")))
    if endswith(name, ".toml"))...)
    haskey(config, :equivalent_data) || return (; families)
    dataset = readrecord(joinpath(STUDIES, config.equivalent_data))
    for (name, coordinate) in pairs(dataset.coordinates)
        family = Symbol(coordinate.family)
        declaration = (nominal = coordinate.nominal, lower = coordinate.lower,
            upper = coordinate.upper, scale = coordinate.scale)
        rows = merge(getproperty(families, family), NamedTuple{(name,)}((declaration,)))
        families = merge(families, NamedTuple{(family,)}((rows,)))
    end
    return (; families, dataset)
end

function specification(name, placement, records)
    haskey(records, :dataset) || return specification(name)
    row = getproperty(records.dataset.circuits, Symbol(name * "/" * placement))
    return merge(row, (;
        family = Val(:equivalent), family_name = Symbol(row.family_name), name))
end

"""
    interpolate(row, coordinates::NamedTuple)

Resolve a generated physical member from its signed coordinate, or keep its
nominal value when the member has no admitted coordinate.
"""
function interpolate(row, coordinates::NamedTuple)
    return haskey(row, :coordinate) ?
           interpolate(row, getproperty(coordinates, Symbol(row.coordinate))) : row.nominal
end

physical_inputs(kind, spec, physical, ground) = merge(physical, (; ground))
function physical_inputs(::Val{:equivalent}, spec, physical, ground)
    return merge(physical,
        (ground = (rho = interpolate(spec.earth.rho, ground),
            eps = interpolate(spec.earth.eps, ground)),))
end

function specification(original::Material{T, K}) where {T, K}
    return (; kind = string(K), T0 = original.T0, alpha = original.alpha,
        rho_thermal = original.rho_thermal, theta_max = original.theta_max,
        sigma_solar = original.sigma_solar)
end

"""
    specification(source::CableDesign, cable, values)

Describe the public blueprint as tube and layer declarations. Physical members
are nominal records until the generator attaches their admitted coordinates.
"""
function specification(source::CableDesign, cable, values)
    blueprint = make_blueprint(source)
    parts = NamedTuple[]
    for (i, material) in enumerate(blueprint.material)
        prefix = "cable.$cable.tube.$i."
        part = merge(specification(material),
            (; key = "tube.$i", terminal = string(source.terminals[i].name),
                width = (nominal = values[prefix * "width"],),
                resistance = (nominal = values[prefix * "resistance"],),
                mu_r = (nominal = values[prefix * "mu_r"],),
                eps_r = (nominal = material.eps_r,),
                tan_delta = (nominal = material.tan_delta,)))
        i == 1 && (part = merge(part, (hole = (nominal = values[prefix * "hole"],),)))
        push!(parts, part)
        for l in blueprint.dielectric_ranges[i]
            prefix = "cable.$cable.layer.$l."
            push!(parts,
                merge(specification(blueprint.dielectric_material[l]),
                    (; key = "layer.$l", width = (nominal = values[prefix * "width"],),
                        rho = (nominal = values[prefix * "rho"],),
                        eps_r = (nominal = values[prefix * "eps_r"],),
                        mu_r = (nominal = values[prefix * "mu_r"],),
                        tan_delta = (nominal = values[prefix * "tan_delta"],))))
        end
    end
    return (; id = source.id, parts = Tuple(parts))
end

"""
    design(::Val{:equivalent}, spec, coordinates, materials)

Build plain tubes and annular layers through LCM's public design API. Resolve
widths in meters and tube DC resistance in ohms per meter through `interpolate`.
Convert operating resistivity to the declared material reference temperature.
"""
function design(::Val{:equivalent}, spec, q, mat)
    parts = AbstractCablePart[]
    radius = 0.0
    for part in spec.parts
        haskey(part, :hole) && (radius = interpolate(part.hole, q))
        outer = radius + interpolate(part.width, q)
        rho = haskey(part, :terminal) ?
              interpolate(part.resistance, q) * π * (outer^2 - radius^2) /
              (1 + part.alpha * (mat.reference.temperature - part.T0)) :
              interpolate(part.rho, q)
        medium = Material(Symbol(part.kind), rho, interpolate(part.eps_r, q),
            interpolate(part.mu_r, q), part.T0, part.alpha;
            rho_thermal = part.rho_thermal, theta_max = part.theta_max,
            tan_delta = interpolate(part.tan_delta, q), sigma_solar = part.sigma_solar)
        shape = iszero(radius) ? Circular(outer) : Tubular(radius, outer)
        region = Region(Symbol(replace(part.key, '.' => '_')), shape, medium)
        push!(parts, haskey(part, :terminal) ? Terminal(Symbol(part.terminal), region) :
                     region)
        radius = outer
    end
    return build(CableDesign, spec.id, parts...)
end

function arrangement(::Val{:equivalent}, spec, physical, row, mat)
    return arrangement(row.kind, spec, physical.q, physical.structure, row, mat)
end
function arrangement(::Val{:trefoil}, spec, q, structure, row, mat)
    conductor = design(Val(:equivalent), spec, q, mat)
    spacing = 2r_ex(conductor.outer)
    offset = centre(row.reference, merge(row, (depth = 0.0,)), spacing).y
    return conductor, merge(row, (depth = offset - interpolate(spec.center_y, q),))
end
function arrangement(::Val{:overhead}, spec, q, structure, row, mat)
    conductor = design(Val(:equivalent), spec, q, mat)
    positions = merge(row,
        (phase_sag = 0.0, phase_x = spec.phase_x,
            phase_height = Tuple(interpolate(member, q) for member in spec.phase_y)))
    haskey(spec, :shield) || return conductor, positions
    shield = design(Val(:equivalent), spec.shield, structure, mat)
    return conductor,
    merge(positions,
        (shield_sag = 0.0,
            shield_x = spec.shield_x, shield_height = interpolate(spec.shield_y, structure), shield))
end

include(joinpath(STUDIES, "study.jl"))
