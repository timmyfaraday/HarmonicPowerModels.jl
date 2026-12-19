################################################################################
# HarmonicPowerModelsLineCableModelsExt                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the register of the rhhc paper: screened single-core cables in      #
#          trefoil and ACSR lines under a steel earth wire, ported from        #
#          examples/rhhc-variants/builders.jl (tag archive/examples-v0.4,      #
#          Amauri Martins)                                                     #
################################################################################
#                                                                              #
# A register is a folder of TOML files:                                        #
#   materials.toml          the reference state and the material constants     #
#   families/<FAMILY>.toml  the physical inputs of a family, each with its     #
#                           nominal value and interval                         #
#   specs/<name>.toml       a product of a family, e.g., a cable size          #
#   formations/<name>.toml  the arrangement of three phases: a trefoil, or an  #
#                           overhead tower with an optional earth wire         #
# A value is a number or a table `{value = ..., origin = ...}`: the origin is  #
# the citation and is not read. The families are                               #
#   TOM   a screened cable of fixed construction, its inputs physical values,  #
#   U33   screened cables of a catalogue, the inputs with `scale =             #
#         "registered"` a signed coordinate in [-1, 1] that selects a value    #
#         in each product's own interval,                                      #
#   ACSR  aluminium conductors steel reinforced (EN 50182), the wire           #
#         diameters registered as for U33,                                     #
#   O132  the tower and its steel earth wire,                                  #
#   EARTH the homogeneous earth.                                               #
# A coordinate of the box is named `<input>_<FAMILY>`, e.g., `R20_U33`.        #
################################################################################

module Register

using LineCableModels
import LineCableModels.Commons: nominal
import HarmonicPowerModels
import HarmonicPowerModels: ParameterBox, UncertainLines
import TOML

################################################################################
# Reading                                                                      #
################################################################################

"a TOML value as a record: a table `{value = ...}` without bounds is its value"
record(x) = x
record(x::AbstractVector) = Tuple(record(v) for v in x)
function record(x::AbstractDict)
    haskey(x, "value") && !haskey(x, "lower") && !haskey(x, "upper") &&
        return record(x["value"])
    return (; (Symbol(k) => record(v) for (k, v) in x)...)
end

"the record of the TOML file `parts` of the register `dir`"
readrecord(dir, parts...) = record(TOML.parsefile(joinpath(dir, parts...)))

"the families of the register `dir`, a record per file of `families/`"
families(dir) = (; (Symbol(splitext(name)[1]) => readrecord(dir, "families", name)
                    for name in sort(readdir(joinpath(dir, "families"))) if endswith(name, ".toml"))...)

"the product `name` of the register `dir`, with its family as a `Val`"
function specification(dir, name)
    row = readrecord(dir, "specs", name * ".toml")
    return merge(row, (family = Val(Symbol(row.family)), family_name = Symbol(row.family), name = name))
end

"the formation `name` of the register `dir`, with its kind and reference as a `Val`"
function formation(dir, name)
    row = readrecord(dir, "formations", name * ".toml")
    haskey(row, :structure) && (row = merge(row, (structure = Symbol(row.structure),)))
    return merge(row, (name = name, kind = Val(Symbol(row.kind)),
                       reference = Val(Symbol(get(row, :reference, "support")))))
end

################################################################################
# The box and the inputs at a point                                            #
################################################################################

"the family and input of the box coordinate `name`, `<input>_<FAMILY>`"
function binding(name::Symbol)
    text = string(name)
    k = findlast('_', text)
    k === nothing && throw(ArgumentError("box coordinate $name is not named <input>_<FAMILY>"))
    return Symbol(text[k+1:end]), Symbol(text[1:k-1])
end

"the [`ParameterBox`](@ref) of the coordinates `names`, each the interval of its family input"
function parameterbox(fams, names)
    entries = map(names) do name
        family, input = binding(name)
        row = getproperty(getproperty(fams, family), input)
        scale = get(row, :scale, "linear")
        return name => (row.nominal, row.lower, row.upper, Symbol(scale == "registered" ? "linear" : scale))
    end
    return ParameterBox(entries...)
end

"the inputs of `family`, named `family_name`, at the point `p`: a coordinate of `p` or the nominal value"
function inputs(family, family_name, p)
    return (; (k => get(p, Symbol(k, "_", family_name), row.nominal) for (k, row) in pairs(family))...)
end

"the value of a registered input: the signed `coordinate` selects a value in the product's interval `row`"
function interpolate(row, coordinate)
    width = coordinate < zero(coordinate) ? row.nominal - row.lower : row.upper - row.nominal
    return row.nominal + coordinate * width
end

################################################################################
# Materials                                                                    #
################################################################################

"a metal of `row` at `temperature` [°C], its resistivity corrected from the reference temperature"
function metal(row, reference; rho = row.rho, mu_r = get(row, :mu_r, reference.mu_r),
               temperature = reference.temperature)
    return Material(:conductor, rho * (1 + row.alpha * (temperature - reference.temperature)),
                    get(row, :eps_r, reference.eps_r), mu_r, reference.temperature, row.alpha)
end
"an insulator of `row`"
dielectric(row; eps_r = row.eps_r) = Material(:insulator, row.rho, eps_r; tan_delta = get(row, :tan_delta, 0.0))
"a semiconducting screen of `row`"
semiconductor(row) = Material(:semicon, row.rho, row.eps_r)

################################################################################
# Screened cables                                                              #
################################################################################

"the placeholder cable of the family TOM: fixed construction, physical inputs `q`"
function design(::Val{:TOM}, spec, q, mat; temperature = q.theta)
    aluminium = metal(mat.tom_aluminium, mat.reference; temperature)
    copper = metal(mat.tom_copper, mat.reference; temperature)
    semicon = semiconductor(mat.tom_semicon)
    xlpe = dielectric(mat.tom_xlpe; eps_r = q.eps_xlpe)
    pe = dielectric(mat.tom_pe)
    return @design "TOM-630" begin
        @terminal :core begin
            core(aluminium; r = q.r_core)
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

"""
a catalogue cable of the family U33: the core diameter, its resistance and the
thickness of the inner screen and the jacket within the product's intervals,
the wire screen as a copper tube of the screen resistance `Rscreen` [Ω/m]
"""
function design(::Val{:U33}, spec, q, mat; temperature = q.theta)
    radius = interpolate(spec.d_c, q.d_c) / 2
    aluminium = metal(mat.aluminium, mat.reference;
                      rho = interpolate(spec.R20, q.R20) * π * radius^2, temperature)
    copper = metal(mat.copper, mat.reference; rho = q.rho_copper, temperature)
    inner = semiconductor(merge(mat.semicon_inner, (rho = q.rho_inner, eps_r = q.eps_semicon)))
    outer = semiconductor(merge(mat.semicon_outer, (rho = q.rho_outer, eps_r = q.eps_semicon)))
    xlpe = dielectric(merge(mat.xlpe, (rho = q.rho_xlpe, tan_delta = q.tand_xlpe)); eps_r = q.eps)
    pvc = dielectric(merge(mat.pvc, (rho = q.rho_jacket, eps_r = q.eps_jacket)))
    inner_thickness = interpolate(spec.t_sc1, q.t_sc1)
    screen_radius = radius + inner_thickness + q.t_ins + q.t_sc2
    tube = sqrt(screen_radius^2 + q.rho_copper / (π * q.Rscreen)) - screen_radius
    thickness = interpolate(spec.t_jkt, q.t_jkt) + q.d_wire - tube
    return @design "U33" begin
        @terminal :core begin
            core(aluminium; r = radius)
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

"the centre of a trefoil of `spacing` [m] at the depth of `row`: its centroid or its lower pair"
centre(::Val{:centre}, row, spacing) = Placement(0.0, -row.depth)
centre(::Val{:lower}, row, spacing) = Placement(0.0, -row.depth + spacing / (2sqrt(3)))

"three cables `conductor` in touching trefoil, the screens solidly bonded"
function system(::Val{:trefoil}, conductor, row)
    spacing = 2r_ex(conductor.outer)
    positions = trefoil(conductor; spacing, at = centre(row.reference, row, spacing))
    return build(CableSystem, fill(conductor, 3), positions;
                 connections = [[:core => k, :sheath => 0] for k in 1:3], id = "trefoil", line_length = 1.0)
end

arrangement(::Val{:TOM}, spec, q, reference, structure, row, mat) = design(spec.family, spec, q, mat), row
arrangement(::Val{:U33}, spec, q, reference, structure, row, mat) =
    design(spec.family, spec, q, mat), merge(row, (depth = q.depth,))
arrangement(kind, spec, physical, row, mat) =
    arrangement(kind, spec, physical.q, physical.reference, physical.structure, row, mat)

################################################################################
# ACSR lines under an earth wire                                               #
################################################################################

"the number of wire diameters across a concentric strand of `count` wires, 1 + 3k(k + 1)"
strandspan(count) = 2 * ((isqrt(12count - 3) - 3) ÷ 6) + 1

"""
    construction(spec, q, inner, outer)

The steel course counts and the steel and aluminium lay ratios of an ACSR
conductor, the effective inner and outer aluminium lays `inner` and `outer` kept.
"""
function construction(spec, q, inner, outer)
    steel_courses = Tuple(6i for i in 1:((strandspan(spec.n_steel) - 1) ÷ 2))
    steel_lays = accumulate(min, Tuple(i == 1 ? q.lay_steel : q.lay_steel_outer for i in eachindex(steel_courses)))
    aluminium_lays = Tuple(i == length(spec.courses) ? outer : i == 1 ? inner : min(q.lay_middle, inner)
                           for i in eachindex(spec.courses))
    return (; steel_courses, steel_lays, aluminium_lays)
end

"""
    construction(spec, q, reference, da, ds, inner, outer)

The mass [kg/m], metal area [m²] and outside diameter [m] of an ACSR conductor
of aluminium and steel wire diameters `da` and `ds` [m]. The mass of each metal
scales with the wire area and the ratio of its helical wire lengths to their
nominal values.
"""
function construction(spec, q, reference, da, ds, inner, outer)
    recipe = construction(spec, q, inner, outer)
    nominal_lays = (i == length(spec.courses) ? reference.lay_outer : i == 1 ? reference.lay_inner : reference.lay_middle
                    for i in eachindex(spec.courses))
    aluminium = spec.mass_al *
                sum(n * sqrt(1 + (π / lay)^2) for (n, lay) in zip(spec.courses, recipe.aluminium_lays)) /
                sum(n * sqrt(1 + (π / lay)^2) for (n, lay) in zip(spec.courses, nominal_lays))
    steel = spec.mass_st *
            (1 + sum((n * sqrt(1 + (π / lay)^2) for (n, lay) in zip(recipe.steel_courses, recipe.steel_lays)); init = 0.0)) /
            (1 + sum((n * sqrt(1 + (π / (i == 1 ? reference.lay_steel : reference.lay_steel_outer))^2)
                      for (i, n) in enumerate(recipe.steel_courses)); init = 0.0))
    # the six-wire aluminium course needs a centre at least one wire diameter across
    core_diameter = first(spec.courses) == 6 ? max(strandspan(spec.n_steel) * ds, da) : strandspan(spec.n_steel) * ds
    diameter = core_diameter + 2length(spec.courses) * da
    mass = aluminium * (da / spec.d_aluminium.nominal)^2 + steel * (ds / spec.d_steel.nominal)^2
    area = π * (spec.n_aluminium * da^2 + spec.n_steel * ds^2) / 4
    return (; da, ds, inner = first(recipe.aluminium_lays), outer = last(recipe.aluminium_lays), diameter, mass, area)
end

"""
    realize(spec, q, reference)

The construction of an ACSR conductor at the inputs `q`. EN 50182:2001 5.4 and
5.7.3 bound its diameter and mass jointly: a point outside moves the wire
diameters radially towards their nominal values, onto the active limit.
"""
function realize(spec, q, reference)
    inner = min(q.lay_inner, spec.n_steel > 7 ? min(q.lay_steel, q.lay_steel_outer) : q.lay_steel)
    outer = min(q.lay_outer, inner, length(spec.courses) > 2 ? q.lay_middle : inner)
    da = interpolate(spec.d_aluminium, q.d_aluminium)
    ds = interpolate(spec.d_steel, q.d_steel)
    physical = construction(spec, q, reference, da, ds, inner, outer)
    factor = one(da + ds)
    if !(spec.diameter.lower <= physical.diameter <= spec.diameter.upper &&
         spec.mass.lower <= physical.mass <= spec.mass.upper)
        low, high = zero(factor), factor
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
        # the converged feasible point lies on one diameter or mass limit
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
            # the mass is A a² + S d² at fixed lays: its two coefficients on
            # plain inputs, then the derivative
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
    sag(span, mass, area, modulus, expansion, reference, theta, theta0, gravity)

The sag [m] of a level parabolic span [m] of a wire of `mass` [kg/m] and metal
`area` [m²] at `theta` [°C], from its `reference` sag at `theta0`, by the state
equation with small elastic and thermal strains.
"""
function sag(span, mass, area, modulus, expansion, reference, theta, theta0, gravity)
    load = mass * gravity
    tension0 = load * span^2 / (8reference)
    low = zero(theta + modulus + reference)
    high = zero(low) + span
    for _ in 1:100
        value = (low + high) / 2
        tension = load * span^2 / (8value)
        residual = 8(value^2 - reference^2) / (3span^2) - (tension - tension0) / (modulus * area) -
                   expansion * (theta - theta0)
        if residual > 0
            high = value
        else
            low = value
        end
    end
    x0 = (low + high) / 2
    tension = load * span^2 / (8x0)
    residual = 8(x0^2 - reference^2) / (3span^2) - (tension - tension0) / (modulus * area) -
               expansion * (theta - theta0)
    residual_x = 16x0 / (3span^2) + load * span^2 / (8modulus * area * x0^2)
    correction = residual / residual_x
    return x0 - (correction - nominal(correction))
end

"an ACSR conductor of the construction `realized`, at `temperature` [°C]"
function design(::Val{:ACSR}, spec, q, mat; temperature = q.theta, realized)
    steel = metal(mat.s1a, mat.reference; rho = q.rho_steel, mu_r = q.mu_steel, temperature)
    aluminium = metal(mat.al1, mat.reference; rho = q.rho_aluminium, temperature)
    da, ds = realized.da, realized.ds
    recipe = construction(spec, q, realized.inner, realized.outer)
    core_diameter = first(spec.courses) == 6 ? max(strandspan(spec.n_steel) * ds, da) : strandspan(spec.n_steel) * ds
    core = stranded(steel; shape = Circular(ds / 2), n = (1, recipe.steel_courses...),
                    lay = LayRatio.((q.lay_steel, recipe.steel_lays...)),
                    boundary = Circular(core_diameter / 2), tag = :steel)
    courses = Tuple(wires(aluminium; shape = Circular(da / 2), n = count, lay = LayRatio(lay),
                          tag = Symbol("aluminium_", i))
                    for (i, (count, lay)) in enumerate(zip(spec.courses, recipe.aluminium_lays)))
    return build(CableDesign, "ACSR", Terminal(:core, Stack(core, courses...)))
end

"the steel earth wire of the family O132 at the ambient temperature"
function design(::Val{:O132}, spec, q, mat; temperature = q.ambient)
    steel = metal(mat.s1a, mat.reference; rho = q.rho_steel, mu_r = q.mu_steel, temperature)
    return @design spec.name begin
        @terminal :core begin
            stranded(steel; shape = Circular(q.diameter / 2), n = (1, spec.count - 1), lay = LayRatio(q.lay),
                     boundary = Circular(strandspan(spec.count) * q.diameter / 2))
        end
    end
end

"""
the ACSR conductor at its realized construction and its phase temperature, the
conductor at least at the ambient temperature of its tower
"""
function arrangement(::Val{:ACSR}, spec, physical, row, mat)
    (; q, structure, temperature, realized) = physical
    conductor = design(spec.family, spec, q, mat; temperature, realized)
    haskey(row, :structure) || return conductor, row
    phase_sag = sag(structure.span, realized.mass, realized.area, get(spec, :E, q.E) * 1e9,
                    get(spec, :expansion, q.expansion), structure.phase_sag, temperature,
                    structure.reference_theta, structure.gravity)
    haskey(row, :earth_wire) || return conductor, merge(row, (; phase_sag))
    wire = row.shield_spec
    shield = design(wire.family, wire, structure, mat)
    wire_area = π * structure.diameter^2 / 4
    wire_mass = structure.density * wire_area * (1 + (wire.count - 1) * sqrt(1 + (π / structure.lay)^2))
    shield_sag = sag(structure.span, wire_mass, wire.count * wire_area, structure.E * 1e9, structure.expansion,
                     structure.shield_sag, structure.ambient, structure.reference_theta, structure.gravity)
    return conductor, merge(row, (; phase_sag, shield_sag, shield))
end

"""
three phases `conductor` on a tower, at the mean height of their span, i.e., the
support height less two thirds of the sag, and the earth wires grounded at every tower
"""
function system(::Val{:overhead}, conductor, row)
    positions = [Placement(x, h - (2 / 3) * row.phase_sag) for (x, h) in zip(row.phase_x, row.phase_height)]
    if !haskey(row, :earth_wire)
        return build(CableSystem, fill(conductor, 3), positions;
                     connections = [[:core => k] for k in 1:3], id = row.name, line_length = 1.0)
    end
    append!(positions, [Placement(x, h - (2 / 3) * row.shield_sag) for (x, h) in zip(row.shield_x, row.shield_height)])
    count = length(positions) - 3
    return build(CableSystem, vcat(fill(conductor, 3), fill(row.shield, count)), positions;
                 connections = vcat([[:core => k] for k in 1:3], fill([:core => 0], count)),
                 id = row.name, line_length = 1.0)
end

################################################################################
# The problem of a product in a formation                                      #
################################################################################

"""
    effective(kind, spec, q, reference, structure, row)

The inputs of a product as its design reads them: for an ACSR conductor also its
realized construction and its phase temperature [°C].
"""
effective(kind, spec, q, reference, structure, row) = (; q, reference, structure)
function effective(::Val{:ACSR}, spec, q, reference, structure, row)
    temperature = haskey(row, :structure) ? max(q.theta, structure.ambient) : q.theta
    return (; q, reference, structure, temperature, realized = realize(spec, q, reference))
end

"the inputs of the product `spec` in the formation `layout` at the point `p`, and those of the earth"
function physical_inputs(spec, fams, layout, p)
    family = getproperty(fams, spec.family_name)
    q = inputs(family, spec.family_name, p)
    reference = inputs(family, spec.family_name, (;))
    structure = haskey(layout, :structure) ?
                inputs(getproperty(fams, layout.structure), layout.structure, p) : layout
    ground = inputs(fams.EARTH, :EARTH, p)
    return merge(effective(spec.family, spec, q, reference, structure, layout),
                 (ground = (rho = ground.rho, eps = ground.eps),))
end

"the LCM problem of the product `spec` in the formation `layout` at the point `p` and the frequency `f` [Hz]"
function line_problem(spec, fams, layout, mat, p, f)
    physical = physical_inputs(spec, fams, layout, p)
    conductor, positions = arrangement(spec.family, spec, physical, layout, mat)
    circuit = system(positions.kind, conductor, positions)
    soil = homogeneous(rho = physical.ground.rho, eps_r = physical.ground.eps)
    return LineParametersProblem(circuit, soil; temperature = mat.reference.temperature, frequencies = [f])
end

"the families a product in a formation reads: its own, the tower's and the earth"
function read_families(spec, layout)
    return (spec.family_name, :EARTH, (haskey(layout, :structure) ? (layout.structure,) : ())...)
end

function HarmonicPowerModels.register_lines(dir::AbstractString, case::Dict{String,Any}, rows, names;
                                            f1::Real = 50.0,
                                            formulation = CoaxialFormulation(transposition = true))
    mat = readrecord(dir, "materials.toml")
    fams = families(dir)
    box = parameterbox(fams, Tuple(Symbol.(names)))
    problems = Dict{Tuple{String,String},Function}()
    branches = Dict{Int,NamedTuple}()
    for row in rows
        b = Int(row["branch"])
        br = case["branch"][b]
        bus = case["bus"][findfirst(r -> Int(r["bus_i"]) == Int(br["fbus"]), case["bus"])]
        zbase = Float64(bus["baseKV"])^2 / case["baseMVA"]
        spec = specification(dir, row["line"])
        layout = formation(dir, row["formation"])
        haskey(layout, :earth_wire) &&
            (layout = merge(layout, (shield_spec = specification(dir, layout.earth_wire),)))
        problem = get!(problems, (row["line"], row["formation"])) do
            (p, f) -> line_problem(spec, fams, layout, mat, p, f)
        end
        read = read_families(spec, layout)
        coordinates = Tuple(n for n in box.names if first(binding(n)) in read)
        branches[b] = (; problem, coordinates, len = Float64(row["length_m"]), zbase)
    end
    return UncertainLines(branches, formulation, box; f1)
end

end
