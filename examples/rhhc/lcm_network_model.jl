################################################################################
# HarmonicPowerModels.jl — LineCableModels.jl as the uncertain line model of  #
# the robust hosting capacity                                                  #
#                                                                              #
# A 33 kV network of two XLPE cable sections and one overhead line            #
# (data/hello_world.m). LineCableModels computes the per-unit-length data of  #
# the cable and the line, the package extension turns them into a            #
# PerLengthLine per branch at any point of a parameter box on the cable       #
# inputs. The script scans the driving-point impedance at bus 3 over the box  #
# vertices, at a step of 0.02 in h: the parallel resonance moves across the   #
# 7th harmonic.                                                                #
#                                                                              #
# Run:  julia --project=examples/rhhc examples/rhhc/lcm_network_model.jl      #
# Env:  examples/rhhc/Project.toml, with LineCableModels 0.1.                 #
#                                                                              #
# Changes to the input data: none, the cable and line branches take the       #
# LineCableModels data instead of their 50 Hz placeholders.                    #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - UncertainLines of the LineCableModels extension, the bus           #
#          admittance of the scan built in the script (the package has no      #
#          non-integer orders)                                                 #
################################################################################

using HarmonicPowerModels, LineCableModels, LinearAlgebra, Printf

# ── LineCableModels side ──────────────────────────────────────────────────────
# One 18/30 kV XLPE cable type (1x630 Al, trefoil at 1 m depth, sheaths grounded at both
# ends) and one 33 kV overhead line, each an LCM problem from a named parameter tuple. The
# extension takes their positive-sequence impedance and admittance per metre.

const CABLE = (rho_core = 2.8264e-8, r_core = 14.16e-3, t_xlpe = 8.0e-3, eps_xlpe = 2.3,
               rho_earth = 100.0)
const LINE  = (rho_wire = 2.8264e-8, r_wire = 10.0e-3, height = 10.0, spacing = 1.5,
               rho_earth = 100.0)

function cable_problem(p, f)
    p = merge(CABLE, p)
    core_metal = Material(:conductor, p.rho_core, 1.0, 1.0, 20.0, 0.00403)
    semicon    = Material(:semicon, 1_000.0, 1_000.0)
    xlpe       = Material(:insulator, 1.0e14, p.eps_xlpe)
    copper     = Material(:conductor, 1.7241e-8, 1.0, 1.0, 20.0, 0.00393)
    pe         = Material(:insulator, 1.0e14, 2.3)
    design = @design "xlpe_18_30kv_1x630al" begin
        @terminal :core begin
            core(core_metal; r = p.r_core, tag = :core)
        end
        screen(semicon; t = 0.8e-3, tag = :semicon_inner)
        insulation(xlpe; t = p.t_xlpe, tag = :insulation)
        screen(semicon; t = 0.8e-3, tag = :semicon_outer)
        @terminal :sheath begin
            sheath(copper; t = 0.3e-3, tag = :screen)
        end
        jacket(pe; t = 2.5e-3, tag = :jacket)
    end
    d = 2 * r_ex(design.outer)
    placements = [Placement(-d / 2, -1.0), Placement(d / 2, -1.0),
                  Placement(0.0, -1.0 + d * sqrt(3) / 2)]
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => i, :sheath => 0] for i in 1:3], id = "cable", line_length = 1.0)
    return LineParametersProblem(system, homogeneous(rho = p.rho_earth, eps_r = 10.0);
        temperature = 20.0, frequencies = [f])
end

function line_problem(_, f)
    p = LINE
    wire   = Material(:conductor, p.rho_wire, 1.0, 1.0, 20.0, 0.00403)
    design = @design "ohl_33kv_al" begin
        @terminal :core begin
            core(wire; r = p.r_wire, tag = :wire)
        end
    end
    placements = [Placement(x, p.height) for x in (-p.spacing, 0.0, p.spacing)]
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => i] for i in 1:3], id = "line", line_length = 1.0)
    return LineParametersProblem(system, homogeneous(rho = p.rho_earth, eps_r = 10.0);
        temperature = 20.0, frequencies = [f])
end

const FORMULATION = CoaxialFormulation(transposition = true)

# ── HarmonicPowerModels side ──────────────────────────────────────────────────

case  = read_case(joinpath(@__DIR__, "data", "hello_world.m"))
zbase = 33.0^2 / case["baseMVA"]                         # Ω, 33 kV on 100 MVA

# the uncertain inputs of the cable type, shared by both cable sections
box = ParameterBox(:eps_xlpe  => (2.3, 2.25, 2.5),
                   :t_xlpe    => (8.0e-3, 0.95 * 8.0e-3, 1.10 * 8.0e-3),
                   :r_core    => (14.16e-3, 0.99 * 14.16e-3, 1.01 * 14.16e-3),
                   :rho_earth => (100.0, 10.0, 1000.0, :log))

# branch order of hello_world.m: 1 source, 2 cable 15 km, 3 cable 10 km, 4 line 10 km;
# the line reads no input of the box
lines = UncertainLines(Dict(2 => (problem = cable_problem, len = 15_000.0, zbase = zbase),
                            3 => (problem = cable_problem, len = 10_000.0, zbase = zbase),
                            4 => (problem = line_problem, len = 10_000.0, zbase = zbase, coordinates = ())),
                       FORMULATION, box)

"the exact π-section (series impedance, shunt admittance per end) of a line of total `z`, `y` [pu]"
function exact_pi(z, y)
    zc, γℓ = sqrt(z / y), sqrt(z * y)
    return zc * sinh(γℓ), tanh(γℓ / 2) / zc
end

"""
    driving_point(models, h, n)

|Z_nn| at the, possibly non-integer, order `h` with the line models `models` of
branches 2 to 4: the source branch at `r √h + j x h`, the cables and the line
by their exact π-section at `h · 50 Hz`, and bus 0, the clean bus, an ideal
ground at the harmonics.
"""
function driving_point(models, h, n)
    buses = [Int(b["bus_i"]) for b in case["bus"] if b["type"] != 4]
    idx   = Dict(b => k for (k, b) in enumerate(buses))
    Y     = zeros(ComplexF64, length(buses), length(buses))
    for (e, br) in enumerate(case["branch"])
        if haskey(models, e)
            m    = models[e]
            z, y = m.zy(h * m.f1, PositiveSequence())
            zs, yh = exact_pi(z * m.length / m.z_base, y * m.length * m.z_base)
        else
            zs, yh = complex(br["r"] * sqrt(h), br["x"] * h), 0.0im
        end
        for (i, j) in ((Int(br["fbus"]), Int(br["tbus"])), (Int(br["tbus"]), Int(br["fbus"])))
            haskey(idx, i) || continue
            Y[idx[i], idx[i]] += 1 / zs + yh
            haskey(idx, j) && (Y[idx[i], idx[j]] -= 1 / zs)
        end
    end
    return abs(inv(Y)[idx[n], idx[n]])
end

hs = collect(1.0:0.02:25.0)
scan(p) = (models = lines.lines(p); [driving_point(models, h, 3) for h in hs])
peak(z) = (k = argmax(z); (h = hs[k], z = z[k]))

p_nom = peak(scan(nominal_point(box)))
@printf("nominal: resonance at h = %.2f, |Z_33| = %.1f pu\n", p_nom.h, p_nom.z)

vtx = Iterators.product(ntuple(_ -> (-1.0, 1.0), length(box))...)
pks = [peak(scan(latent(box, collect(v)))) for v in vtx]
@printf("over the %d vertices: resonance between h = %.2f and %.2f\n",
        length(pks), minimum(pk.h for pk in pks), maximum(pk.h for pk in pks))
