################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth, Hakan Ergun                           #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.2.1 - reviewed TVA - this needs to be reworked asap                       #
################################################################################

""
const ihd_limits = Dict(
    "Clean Bus" =>                 [1.0, zeros(49)...],
    "IEC61000-2-4:2002, Cl. 2" =>  [1.00000, 0.02000, 0.05000, 0.01000, 0.06000, 
                                    0.00500, 0.05000, 0.00500, 0.01500, 0.00500, 
                                    0.03500, 0.00458, 0.03000, 0.00429, 0.00400, 
                                    0.00406, 0.02000, 0.00389, 0.01761, 0.00375, 
                                    0.00200, 0.00364, 0.01408, 0.00354, 0.01275, 
                                    0.00346, 0.00200, 0.00339, 0.01061, 0.00333, 
                                    0.00975, 0.00328, 0.00200, 0.00324, 0.00833, 
                                    0.00319, 0.00773, 0.00316, 0.00200, 0.00313, 
                                    0.00671, 0.00310, 0.00627, 0.00307, 0.00200, 
                                    0.00304, 0.00551, 0.00302, 0.00518, 0.00300],
    "IEC61000-3-6:2008" =>         [1.00000, 0.01400, 0.02000, 0.00800, 0.02000,
                                    0.00400, 0.02000, 0.00400, 0.01000, 0.00350,
                                    0.01500, 0.00318, 0.01500, 0.00296, 0.00300,
                                    0.00279, 0.01200, 0.00266, 0.01074, 0.00255,
                                    0.00200, 0.00246, 0.00887, 0.00239, 0.00816,
                                    0.00233, 0.00200, 0.00228, 0.00703, 0.00223,
                                    0.00658, 0.00219, 0.00200, 0.00216, 0.00583,
                                    0.00213, 0.00551, 0.00210, 0.00200, 0.00208,
                                    0.00498, 0.00205, 0.00474, 0.00203, 0.00200,
                                    0.00201, 0.00434, 0.00200, 0.00416, 0.00198],
    "AS/NZS61000-3-6" =>           [1.00000, 0.02000, 0.05000, 0.01000, 0.05000,
                                    0.00500, 0.05000, 0.00500, 0.01500, 0.00500,
                                    0.03500, 0.00200, 0.03000, 0.00200, 0.00300,
                                    0.00200, 0.02000, 0.00200, 0.01500, 0.00200,
                                    0.00200, 0.00200, 0.01500, 0.00200, 0.01500,
                                    0.00200, 0.00200, 0.00200, 0.01483, 0.00200,
                                    0.01087, 0.00200, 0.00200, 0.00200, 0.00986,
                                    0.00200, 0.00943, 0.00200, 0.00200, 0.00200,
                                    0.00871, 0.00200, 0.00840, 0.00200, 0.00200,
                                    0.00200, 0.00785, 0.00200, 0.00761, 0.00200],
    "IEEE519-2022-1/69kV" =>       [1.0, 0.030 .* ones(49)...],
    "IEEE519-2022-69/161kV" =>     [1.0, 0.015 .* ones(49)...])

const thd_limits = Dict(
    "Clean Bus" =>                  0.00000,
    "IEC61000-2-4:2002, Cl. 2" =>   0.08000,
    "IEC61000-3-6:2008" =>          0.08000,
    "AS/NZS61000-3-6" =>            0.08000,
    "IEEE519-2022-1/69kV" =>        0.05000,
    "IEEE519-2022-69/161kV" =>      0.02500) 

"""
    HarmonicPowerModels.parse_file(path; kwargs...)

Parse a MATPOWER/PowerModels case while preserving the HarmonicPowerModels
"clean bus" convention (`bus_type == 4`).

A clean bus is an ideal source: it acts as a voltage reference at the fundamental
and is forced to V=0 (ideal ground) at every harmonic.  MATPOWER reserves
`type 4` for isolated buses and PowerModels' validation rewrites/deactivates such
buses, so this wrapper parses with `validate=false`, records the marking in
`bus["is_clean"]`, remaps the clean buses to `bus_type = 3` (fundamental
reference), and only then runs the standard network corrections.

All other buses receive `bus["is_clean"] = false`.
"""
function parse_file(path::String; kwargs...)
    data = _PMs.parse_file(path; validate=false, kwargs...)
    for (_, bus) in data["bus"]
        if bus["bus_type"] == 4
            bus["is_clean"]  = true
            bus["bus_type"]  = 3        # ideal source ⇒ fundamental reference
        else
            bus["is_clean"]  = false
        end
    end
    _PMs.correct_network_data!(data)
    return data
end

"""
    merge_bus_couplers!(data::Dict{String,Any}; zmax::Real=1e-4)

Merge the buses joined by a near-zero impedance branch, i.e., a bus coupler,
into one bus, and remove those branches. A branch is a bus coupler when it is
in service, joins two buses of the same nominal voltage, and its series
impedance magnitude `hypot(br_r, br_x)` is below `zmax` (per unit).

Such branches carry no meaningful voltage drop, but their impedance is orders
of magnitude below that of the other branches, which makes the harmonic
hosting capacity model badly scaled. Merging them removes that disparity at a
voltage error of at most `zmax` times the current through the coupler.

The merged bus keeps the identifier of the lowest bus in its group and takes:
- the tightest voltage band, i.e., the highest `vmin` and the lowest `vmax`,
- the strongest bus type, i.e., reference, then generator, then load bus,
- the clean-bus marking if any bus in the group is clean.

Every component on a removed bus, e.g., a generator, load, shunt, branch or
transformer, is moved onto the merged bus. Branches that only joined buses of
the same group are removed. Call it on single-network data, before
[`replicate`](@ref).

Returns a dictionary that maps each removed bus to the bus it was merged into.
"""
function merge_bus_couplers!(data::Dict{String,Any}; zmax::Real=1e-4)
    _IMs.ismultinetwork(data) &&
        error("merge_bus_couplers! expects single-network data, call it before replicate.")

    # union-find over the bus ids
    parent = Dict{Int,Int}(bus["index"] => bus["index"] for bus in values(data["bus"]))
    root(i) = (while parent[i] ≠ i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    function join!(i, j)
        ri, rj = root(i), root(j)
        ri == rj && return
        ri < rj ? (parent[rj] = ri) : (parent[ri] = rj)
    end

    # find the bus couplers
    for branch in values(data["branch"])
        get(branch, "br_status", 1) == 1 || continue
        f_bus = data["bus"]["$(branch["f_bus"])"]
        t_bus = data["bus"]["$(branch["t_bus"])"]
        f_bus["base_kv"] == t_bus["base_kv"] || continue
        (f_bus["bus_type"] == 4 || t_bus["bus_type"] == 4) && continue
        hypot(branch["br_r"], branch["br_x"]) < zmax || continue
        join!(branch["f_bus"], branch["t_bus"])
    end
    merged = Dict{Int,Int}(i => root(i) for i in keys(parent) if root(i) ≠ i)
    isempty(merged) && return merged
    new_id(i) = get(merged, i, i)

    # merge the bus data into the bus that is kept
    type_rank = Dict(1 => 1, 2 => 2, 3 => 3)
    for (i, k) in merged
        bus  = data["bus"]["$i"]
        keep = data["bus"]["$k"]
        keep["vmin"] = max(keep["vmin"], bus["vmin"])
        keep["vmax"] = min(keep["vmax"], bus["vmax"])
        if get(type_rank, bus["bus_type"], 0) > get(type_rank, keep["bus_type"], 0)
            keep["bus_type"] = bus["bus_type"]
        end
        keep["is_clean"] = get(keep, "is_clean", false) || get(bus, "is_clean", false)
        delete!(data["bus"], "$i")
    end

    # move the components onto the merged buses
    bus_keys = ("gen_bus", "load_bus", "shunt_bus", "storage_bus", "bus", "f_bus", "t_bus")
    for (name, comps) in data
        name == "bus" && continue
        comps isa Dict || continue
        for comp in values(comps)
            comp isa Dict || continue
            for key in bus_keys
                haskey(comp, key) && comp[key] isa Integer && (comp[key] = new_id(comp[key]))
            end
        end
    end

    # remove the branches that now start and end at the same bus
    for edges in ("branch", "xfmr"), (b, edge) in collect(get(data, edges, Dict()))
        edge["f_bus"] == edge["t_bus"] && delete!(data[edges], b)
    end

    return merged
end

""
function ihd_current_limit_ieee_519(voltage, i_ratio, harmonic)
    if voltage < 69.0
        if i_ratio == Inf
            return 0.0
        elseif i_ratio < 20
            if 2 <= harmonic < 11
                return 0.04
            elseif 11 <= harmonic < 17
                return 0.02
            elseif 17 <= harmonic < 23
                return 0.015
            elseif 23 <= harmonic < 35
                return 0.006
            elseif 35 <= harmonic <= 50
                return 0.003
            else
                return 0.0
            end
        elseif 20.0 <= i_ratio < 50.0
            if 2 <= harmonic < 11
                return 0.07
            elseif 11 <= harmonic < 17
                return 0.035
            elseif 17 <= harmonic < 23
                return 0.025
            elseif 23 <= harmonic < 35
                return 0.010
            elseif 35 <= harmonic <= 50
                return 0.005
            else
                return 0.0
            end
        elseif 50.0 <= i_ratio < 100.0
            if 2 <= harmonic < 11
                return 0.10
            elseif 11 <= harmonic < 17
                return 0.045
            elseif 17 <= harmonic < 23
                return 0.040
            elseif 23 <= harmonic < 35
                return 0.015
            elseif 35 <= harmonic <= 50
                return 0.007
            else
                return 0.0
            end
        elseif 100.0 <= i_ratio < 1000.0
            if 2 <= harmonic < 11
                return 0.12
            elseif 11 <= harmonic < 17
                return 0.055
            elseif 17 <= harmonic < 23
                return 0.050
            elseif 23 <= harmonic < 35
                return 0.020
            elseif 35 <= harmonic <= 50
                return 0.010
            else
                return 0.0
            end
        else
            if 2 <= harmonic < 11
                return 0.15
            elseif 11 <= harmonic < 17
                return 0.07
            elseif 17 <= harmonic < 23
                return 0.06
            elseif 23 <= harmonic < 35
                return 0.025
            elseif 35 <= harmonic <= 50
                return 0.014
            else
                return 0.0
            end
        end
    else
        if i_ratio == Inf
            return 0.0
        elseif i_ratio < 20       
            if 2 <= harmonic < 11
                return 0.02
            elseif 11 <= harmonic < 17
                return 0.01
            elseif 17 <= harmonic < 23
                return 0.0075
            elseif 23 <= harmonic < 35
                return 0.003
            elseif 35 <= harmonic <= 50
                return 0.0015
            else
                return 0.0
            end
        elseif 20.0 <= i_ratio < 50.0
            if 2 <= harmonic < 11
                return 0.035
            elseif 11 <= harmonic < 17
                return 0.0175
            elseif 17 <= harmonic < 23
                return 0.0125
            elseif 23 <= harmonic < 35
                return 0.005
            elseif 35 <= harmonic <= 50
                return 0.0025
            else
                return 0.0
            end
        elseif 50.0 <= i_ratio < 100.0
            if 2 <= harmonic < 11
                return 0.05
            elseif 11 <= harmonic < 17
                return 0.0225
            elseif 17 <= harmonic < 23
                return 0.02
            elseif 23 <= harmonic < 35
                return 0.0075
            elseif 35 <= harmonic <= 50
                return 0.0035
            else
                return 0.0
            end
        elseif 100.0 <= i_ratio < 1000.0
            if 2 <= harmonic < 11
                return 0.06
            elseif 11 <= harmonic < 17
                return 0.0275
            elseif 17 <= harmonic < 23
                return 0.025
            elseif 23 <= harmonic < 35
                return 0.01
            elseif 35 <= harmonic <= 50
                return 0.005
            else
                return 0.0
            end
        else
            if 2 <= harmonic < 11
                return 0.075
            elseif 11 <= harmonic < 17
                return 0.035
            elseif 17 <= harmonic < 23
                return 0.03
            elseif 23 <= harmonic < 35
                return 0.0125
            elseif 35 <= harmonic <= 50
                return 0.007
            else
                return 0.0
end end end end

# Internal: resolve the (v_min, v_max) angle range for harmonic unit `uid` at
# harmonic `h` from a `pce_params["harmonics"][h]` entry that is either a bare
# `(v_min, v_max)` tuple (shared by all units) or a `Dict{unit_id => (v_min, v_max)}`.
function _resolve_angle_range(entry, uid::Int)
    if entry isa AbstractDict
        haskey(entry, uid) || error("update_hdata_with_pce_data!: no angle range " *
                                    "for harmonic unit $uid in per-unit harmonics entry")
        return entry[uid]
    else
        return entry            # bare (v_min, v_max), shared across units
    end
end

"""
    update_hdata_with_pce_data!(hdata, pce_params)

Precompute all polynomial chaos expansion (PCE) quantities required by
`build_shhc` and store them in `hdata["pce"]`, making them accessible inside
the PowerModels solve loop as `pm.data["pce"]`.

# Model — independent germ per harmonic unit
Each *harmonic unit* (a load designated as a harmonic current source) carries
its **own** independent Beta(α̂, β̂) germ; the germ space has dimension
`N` = number of harmonic units and the multivariate basis has
`P = C(N+δ, δ)` terms. A unit's germ drives its angle at every harmonic, while
the angle *range* may differ per `(unit, harmonic)`. Loads not designated as
harmonic units are "normal" loads: they receive zero trig PCE coefficients
(no harmonic injection) and occupy no germ dimension.

# Arguments
- `hdata`      — multinetwork data dict, as returned by `replicate`.
- `pce_params` — Dict with the following keys:

| Key | Type | Description |
|---|---|---|
| `"alpha_hat"` | Float64 | Beta shape parameter α̂ |
| `"beta_hat"`  | Float64 | Beta shape parameter β̂ |
| `"delta"`     | Int     | PCE degree (validated only for δ=2) |
| `"n_terms"`   | Int     | Accepted and ignored (superseded Taylor trig PCE; see `affine_trig_pce`) |
| `"epsilon"`   | Float64 | Risk level ε for the chance-constraint bound |
| `"bound"`     | String (optional) | Chance-constraint bound: `"cantelli"` (default, distribution-free √((1-ε)/ε)) or `"gaussian"` (Φ⁻¹(1-ε)) |
| `"harmonics"` | Dict{Int, T} | Maps harmonic order h to its angle range in **radians**, where `T` is either a bare `(v_min, v_max)` tuple (shared by all units) or a `Dict{unit_id => (v_min, v_max)}` (per-unit) |
| `"angle_centre"` | String (optional) | Where each unit's angle support is centred: `"range"` (default) keeps the supplied range as given, so every unit shares one mean angle; `"ref_angle"` re-centres it on each unit's own `load["ref_angle"]` (see below) |
| `"harmonic_units"` | Vector{Int} (optional) | Load ids designated as harmonic sources; defaults to **all** loads |
| `"unit_shapes"` | Dict{Int, Tuple} (optional) | Per-unit Beta shape `(α̂, β̂)`, e.g., for a mix of converter types; units not listed (and type germs) take `alpha_hat`, `beta_hat` |
| `"moments"` | String (optional) | `"pce"` (default) takes the mean and variance of the squared magnitudes from the expansion of degree δ; `"exact"` computes them exactly from the units' angle distributions (moments up to the fourth order of each unit, see `exact_quadratic_moments`), independent of δ, in `sHHC_SOC` and the robust program. Requires independent units (no `"type_germs"`) |
| `"nquad"` | Int (optional) | Gauss nodes per unit for `"moments" => "exact"` (default 60) |
| `"recombination"` | Bool (optional) | `true` (default): stochastic angles and recombination. `false`: no recombination, i.e., the contributions of the units align in the worst case at every bus and branch (the arithmetic sum of their magnitudes), with zero variance; `"harmonics"` may then be omitted |
| `"empirical_moments"` | String (optional) | With empirical factors: `"pce"` (default) calibrates λ* on the mean and standard deviation in use, those of the expansion or, with `"moments" => "exact"`, the exact ones, so that the bound reproduces the sampled quantile; `"sample"` on the sampled ones. `sHHC_SOC` only: `sHHC_QCQP` uses the factors as given (pass the SOC's `"lambdas_used"` to compare the two) |
| `"type_germs"` | Dict{String, Dict} (optional) | Germs shared by groups of units (see below): name → `Dict("units" => Vector{Int}, "shift" => Dict{Int => (s_min, s_max)})`, shift in **radians** per harmonic |

# Shared type germs
A group of units (a converter type) can share one extra germ ω_t, which adds a
common-mode angle shift to every unit of the group:

    φ_{u,h} = v_min + (v_max − v_min)·ω_u + s_min + (s_max − s_min)·ω_t

e.g., a firing delay common to all phase-controlled units, shifting harmonic h
by −h·α_f. Each type adds one germ (dimension N + t), so the basis grows from
C(N+δ, δ) to C(N+T+δ, δ); a unit belongs to at most one type. Units outside any
type keep their single own germ.

# Per-unit mean angles
With `"angle_centre" => "ref_angle"` the supplied range supplies only the
*dispersion*, and each unit's mean angle becomes its own `load["ref_angle"]` —
the rotation between that unit and the network reference, which `replicate`
resolves per (load, harmonic) from `bus_harmonics`, with the sign set by the
harmonic's sequence (positive keeps it, negative flips it, zero-sequence is 0).
Mean angles that differ across units are the mechanism by which contributions at
a shared bus stop being collinear, so this is what lets the aggregate distortion
fall below the arithmetic sum of its parts.

A unit with no `ref_angle` in the data is centred on 0, and a network whose
`bus_harmonics` gives every bus the same reference angle gains no diversity from
this setting — check the data before expecting an effect. For centres that do not
come from `bus_harmonics` (a converter topology or pulse number, say), build the
per-unit ranges directly with [`recentre_angle_ranges`](@ref) and pass them in the
per-unit `Dict` form instead.

# Stored result — `hdata["pce"]`

| Key | Content |
|---|---|
| `"basis"`          | multivariate `PCEBasis` (N germs, monic Beta01, probability measure) |
| `"lambda"`         | Cantelli safety factor λ(ε) = √((1-ε)/ε) |
| `"psi_norms"`      | Vector of ⟨Ψ_k,Ψ_k⟩, length P; `psi_norms[1] == 1` |
| `"K"`              | full PCE index range 0:(P-1) (lifted variables, chance constraints) |
| `"K_phys"`         | reduced single-germ index values (physical voltage/current variables) |
| `"cos_phi"`        | `Dict{Int,Dict{Int,Vector}}` indexed by [nw_id][load_id]; length-P per load |
| `"sin_phi"`        | `Dict{Int,Dict{Int,Vector}}` indexed by [nw_id][load_id]; length-P per load |
| `"harmonic_units"` | sorted Vector of harmonic-unit load ids (germ dimension = position) |
| `"germ_dim"`       | `Dict{Int,Int}` mapping harmonic-unit id → germ dimension 1:N |
| `"type_dim"`       | `Dict{String,Int}` mapping type name → germ dimension N+1:N+T |
| `"unit_type"`      | `Dict{Int,String}` mapping a typed unit → its type |
| `"type_shifts"`    | `Dict{Int,Dict{String,Tuple}}` per-harmonic type shift (s_min, s_max) [rad] |

The basis is orthogonal w.r.t. the Beta **probability** measure, so
`psi_norms[1] == 1` and the consumer formulas E[X] = x₀ and
Var[X] = Σ_{k≥1} psi_norms[k+1]·x_k² hold without total-measure corrections.

Each harmonic unit `d` occupies the **same** germ dimension `germ_dim[d]` in
every harmonic network, so a unit's harmonics are perfectly correlated (one
germ) while distinct units are independent. This consistency is what makes the
cross-harmonic THD/RMS chance constraints (which sum the k-th PCE coefficient
over harmonics) well-defined.

All Dict keys use the same integer types that PowerModels uses internally for
network and load ids (matching `nw::Int` and `d::Int` in the constraint functions).
"""
function update_hdata_with_pce_data!(hdata::Dict, pce_params::Dict)
    α̂       = pce_params["alpha_hat"]
    β̂       = pce_params["beta_hat"]
    δ       = pce_params["delta"]
    ε       = pce_params["epsilon"]
    # Without recombination (worst-case alignment of the contributions, see `shhc_moments`)
    # the angles do not enter: harmonics without an angle range get a zero-width one.
    recombination = get(pce_params, "recombination", true)
    h_bounds = Dict{Int,Any}(get(pce_params, "harmonics", Dict{Int,Any}()))
    if !recombination
        for nw in keys(hdata["nw"])
            h = parse(Int, nw)
            h == 1 || haskey(h_bounds, h) || (h_bounds[h] = (0.0, 0.0))
        end
    end

    δ != 2 && @warn "update_hdata_with_pce_data!: δ=$δ detected; " *
                    "PCE constraints are validated only for δ=2."

    # ── 1. Harmonic-unit designation and germ-dimension map (D3/D6) ───────────
    all_loads = sort(unique(parse(Int, d)
                            for (nw_str, ntw) in hdata["nw"] if nw_str != "1"
                            for d in keys(ntw["load"])))
    harmonic_units = sort(collect(get(pce_params, "harmonic_units", all_loads)))
    germ_dim       = Dict(uid => i for (i, uid) in enumerate(harmonic_units))
    N              = length(harmonic_units)
    N ≥ 1 || error("update_hdata_with_pce_data!: no harmonic units designated")

    # shared type germs: dimensions N+1 … N+T, one per type (sorted by name)
    type_germs = get(pce_params, "type_germs", Dict{String,Any}())
    type_names = sort(collect(keys(type_germs)))
    type_dim   = Dict(t => N + i for (i, t) in enumerate(type_names))
    unit_type  = Dict{Int,String}()
    for t in type_names, d in type_germs[t]["units"]
        haskey(germ_dim, d) || error("update_hdata_with_pce_data!: type \"$t\" lists " *
                                     "unit $d, which is not a harmonic unit")
        haskey(unit_type, d) && error("update_hdata_with_pce_data!: unit $d belongs " *
                                      "to types \"$(unit_type[d])\" and \"$t\"")
        unit_type[d] = t
    end
    Ngerm = N + length(type_names)

    # ── 2. Multivariate PCE workspace (N+T germs, monic Beta01, prob. measure) ──
    ushape = get(pce_params, "unit_shapes", Dict{Int,Any}())
    shapes = [(Float64(a), Float64(b)) for (a, b) in
              [get(ushape, d, (α̂, β̂)) for d in harmonic_units]]
    append!(shapes, fill((Float64(α̂), Float64(β̂)), length(type_names)))
    pb = cached_pce_basis(shapes, δ)
    P  = pb.dim

    # ── 4. Chance-constraint factor and basis norms (psi_norms[1] == 1) ───────
    # bound ∈ {"cantelli" (default, distribution-free), "gaussian" (N(0,1)),
    #          "empirical" (per-constraint λ* calibrated from the sampled output)}.
    # For :empirical the scalar λ is a fallback (=1.0); per-constraint factors are
    # supplied via pce_params["empirical_lambdas"] and stored as pce["lambdas"].
    bound  = Symbol(get(pce_params, "bound", "cantelli"))
    lambda = risk_factor(ε, bound)

    # Where each unit's angle support is centred (see the loop below).
    centre_mode = get(pce_params, "angle_centre", "range")
    centre_mode in ("range", "ref_angle") || error(
        "update_hdata_with_pce_data!: angle_centre = \"$centre_mode\" is not " *
        "recognised; use \"range\" (default) or \"ref_angle\".")

    emp_lambdas = get(pce_params, "empirical_lambdas", nothing)
    psi_norms = pb.sp2

    # ── 5. Index sets: full (lifted vars) and reduced single-germ (physical) ──
    # Physical voltage/current PCE coefficients are nonzero only on multi-indices
    # supported on a single germ (each is linear in one unit's cos/sin); cross-
    # germ indices are forced to zero by KCL. The lifted |·|² variables, however,
    # populate the full basis (products of two single-germ terms). Exposing the
    # reduced set K_phys lets the QCQP create physical variables only where they
    # can be nonzero (0-based index values, a subset of K).
    # With type germs a unit's cos/sin also live on (own germ, type germ) pairs,
    # so those mixed indices are physical too.
    K      = 0:(P - 1)
    pairs  = Set((germ_dim[d], type_dim[t]) for (d, t) in unit_type)
    function _physical(k)
        nz = findall(!iszero, view(pb.ind, k, :))
        length(nz) <= 1 || (length(nz) == 2 && (nz[1], nz[2]) in pairs)
    end
    K_phys = [k - 1 for k in 1:P if _physical(k)]

    cos_phi = Dict{Int, Dict{Int, Vector{Float64}}}()
    sin_phi = Dict{Int, Dict{Int, Vector{Float64}}}()
    # per-unit, per-harmonic angle support [rad] — retained for empirical-λ sampling
    angle_ranges = Dict{Int, Dict{Int, Tuple{Float64,Float64}}}()
    # per-harmonic type shift [rad] — retained for empirical-λ sampling
    type_shifts  = Dict{Int, Dict{String, Tuple{Float64,Float64}}}()
    zerovec = zeros(P)   # normal loads: no harmonic injection

    for (nw_str, ntw) in hdata["nw"]
        nw_int = parse(Int, nw_str)

        # Fundamental network has deterministic voltage — no stochastic angle.
        nw_int == 1 && continue

        # Skip harmonics for which no angle distribution was provided.
        haskey(h_bounds, nw_int) || continue
        entry = h_bounds[nw_int]

        cos_phi[nw_int] = Dict{Int, Vector{Float64}}()
        sin_phi[nw_int] = Dict{Int, Vector{Float64}}()
        angle_ranges[nw_int] = Dict{Int, Tuple{Float64,Float64}}()
        type_shifts[nw_int] = Dict{String, Tuple{Float64,Float64}}(
            t => Tuple(Float64.(type_germs[t]["shift"][nw_int])) for t in type_names)

        for d_str in keys(ntw["load"])
            d_int = parse(Int, d_str)
            if haskey(germ_dim, d_int)
                # harmonic unit: own germ dimension, support-centred trig PCE
                v_min, v_max = _resolve_angle_range(entry, d_int)

                # Per-unit mean angle. With centre_mode == "ref_angle" the support
                # is re-centred on this unit's own network reference angle — the
                # vector-group rotation between the unit and the reference, which
                # `replicate` already resolved per (load, harmonic) with the right
                # sequence sign. The supplied range then contributes only the
                # dispersion, and E[φ] equals the angle the deterministic model
                # injects, so the dHHC ≡ sHHC point-mass equivalence holds unit by
                # unit rather than only on average.
                if centre_mode == "ref_angle"
                    centre = deg2rad(get(ntw["load"][d_str], "ref_angle", 0.0))
                    a, b = shapes[germ_dim[d_int]]
                    v_min, v_max = recentre_range(v_min, v_max, centre, a / (a + b))
                end

                # Local angle reference: the support is given relative to the
                # unit's own fundamental bus voltage and is rotated into the
                # network frame by load["angle_offset"] = h·θ_i (see
                # `update_hdata_with_angle_offsets!`); zero for the deprecated
                # "global" reference.
                offset = deg2rad(get(ntw["load"][d_str], "angle_offset", 0.0))
                v_min, v_max = v_min + offset, v_max + offset

                cc, sc = if haskey(unit_type, d_int)
                    t = unit_type[d_int]; s_min, s_max = type_shifts[nw_int][t]
                    affine2_trig_pce(pb, germ_dim[d_int], v_min, v_max, type_dim[t], s_min, s_max)
                else
                    affine_trig_pce(pb, germ_dim[d_int], v_min, v_max)
                end
                cos_phi[nw_int][d_int] = cc
                sin_phi[nw_int][d_int] = sc
                angle_ranges[nw_int][d_int] = (Float64(v_min), Float64(v_max))
            else
                # normal load: zero harmonic injection
                cos_phi[nw_int][d_int] = zerovec
                sin_phi[nw_int][d_int] = zerovec
            end
        end
    end

    # ── 6. Store in hdata ──────────────────────────────────────────────────────
    hdata["pce"] = Dict(
        "basis"          => pb,
        "lambda"         => lambda,
        "psi_norms"      => psi_norms,
        "K"              => K,
        "K_phys"         => K_phys,
        "cos_phi"        => cos_phi,
        "sin_phi"        => sin_phi,
        "harmonic_units" => harmonic_units,
        "germ_dim"       => germ_dim,
        "type_dim"       => type_dim,
        "unit_type"      => unit_type,
        "type_shifts"    => type_shifts,
        "bound"          => bound,
        "epsilon"        => ε,
        "alpha_beta"     => (Float64(α̂), Float64(β̂)),
        "germ_shapes"    => shapes,     # (α̂, β̂) per germ dimension
        "angle_ranges"   => angle_ranges,
        "lambdas"        => emp_lambdas,   # per-constraint λ* (or nothing)
        "empirical_moments" => get(pce_params, "empirical_moments", "pce"),
        "recombination"  => recombination, # false: worst-case alignment, no angles
        "moments"        => get(pce_params, "moments", "pce"),   # "exact": δ-free moments
        "nquad"          => get(pce_params, "nquad", 60),
    )

    return hdata
end

"""
    _warn_floating_harmonic_components(ntw, h)

Warn if harmonic network `ntw` (order `h`) contains a connected component with no
path to ground.  Now that no harmonic bus voltage is forced, the only harmonic
ground paths are the generator subtransient admittance (gsc/bsc), the line/branch
charging (g_fr/b_fr, g_to/b_to), bus shunts (gs/bs), and ideal ("inf") sources.
A component lacking all of these makes the nodal admittance Y_h singular.
"""
function _warn_floating_harmonic_components(ntw::Dict, h::Int)
    adj = Dict{Int, Vector{Int}}()
    for (_, b) in ntw["bus"]
        get!(adj, b["bus_i"], Int[])
    end
    addedge!(a, b) = (push!(get!(adj, a, Int[]), b); push!(get!(adj, b, Int[]), a))
    for (_, br) in ntw["branch"]
        get(br, "br_status", 1) == 0 && continue
        addedge!(br["f_bus"], br["t_bus"])
    end
    if haskey(ntw, "xfmr")
        for (_, x) in ntw["xfmr"]
            addedge!(x["f_bus"], x["t_bus"])
        end
    end

    grounded = Set{Int}()
    for (_, b) in ntw["bus"]
        get(b, "is_clean", false) && push!(grounded, b["bus_i"])   # ideal harmonic ground
    end
    for (_, br) in ntw["branch"]
        (get(br, "b_fr", 0.0) != 0.0 || get(br, "g_fr", 0.0) != 0.0) && push!(grounded, br["f_bus"])
        (get(br, "b_to", 0.0) != 0.0 || get(br, "g_to", 0.0) != 0.0) && push!(grounded, br["t_bus"])
    end
    for (_, s) in get(ntw, "shunt", Dict{String,Any}())
        (get(s, "gs", 0.0) != 0.0 || get(s, "bs", 0.0) != 0.0) && push!(grounded, s["shunt_bus"])
    end
    for (_, g) in ntw["gen"]
        if !iszero(get(g, "inf", 0))
            push!(grounded, g["gen_bus"])                  # ideal source grounds the bus
        elseif get(g, "gsc", 0.0) != 0.0 || get(g, "bsc", 0.0) != 0.0
            push!(grounded, g["gen_bus"])                  # subtransient admittance
        end
    end

    seen = Set{Int}()
    for s in keys(adj)
        s in seen && continue
        comp = Int[]; stack = [s]; push!(seen, s)
        while !isempty(stack)
            u = pop!(stack); push!(comp, u)
            for v in adj[u]
                v in seen || (push!(seen, v); push!(stack, v))
            end
        end
        if isempty(intersect(comp, grounded))
            @warn "harmonic $h: connected component $(sort(comp)) has no path to " *
                  "ground (no generator subtransient impedance, line charging, or " *
                  "bus shunt); the harmonic admittance Y_$h is singular."
        end
    end
end

"""
    _scale_network_to_harmonic!(ntw, nh, sequence)

Scale the network elements of `ntw`, holding fundamental (50 Hz) data, to the harmonic
order `nh`: branches, bus shunts, generator subtransient admittances and transformers,
with the transformer phase shift of `sequence` (`:positive`, `:negative` or `:zero`).
`nh` may be any positive real, so the same rules give the network between harmonics.
The `shift` of a branch carrying `vg` is its own phase shift plus the derived
`vg_shift`, including at the fundamental, while its tap magnitude is retained.
Scaling an already scaled network (as `harmonic_network` does with the fundamental)
replaces `vg_shift` instead of adding the vector-group phase again. Branches without
`vg` are unchanged.
Winding earthing (`gnd`, `re`, `xe`) enters the IV formulations through the
`constraint_xfmr_winding_config` constraints of `xfmr` records and through the
zero-sequence view (`ref_add_zero_sequence!`) for transformer branches, and the
second-order cone program through the zero-sequence view of the network
(`_zero_sequence_view`), for `xfmr` records and transformer branches alike. The network is marked with its
`harmonic_sequence`; the optional zero-sequence data (`br_r0`, `br_x0`, `b0_fr`, `b0_to`,
`re1`/`xe1`/`re2`/`xe2` of branches, `rsc0`/`xsc0` of generators) are scaled by the same
rules, except that lumped earthing resistances `re1`/`re2` remain constant.
This is the one copy of the scaling rules: [`replicate`](@ref) applies it per harmonic.
"""
function _scale_network_to_harmonic!(ntw::Dict, nh::Real, sequence::Symbol)
    # the sequence of this network, read by the zero-sequence view
    # (`_zero_sequence_view`, `ref_add_zero_sequence!`) of every formulation
    ntw["harmonic_sequence"] = sequence

    # re-evaluate the branch data
    for branch in values(ntw["branch"])
        haskey(branch, "br_r") ? branch["br_r"] *= sqrt(nh) : ~ ;
        haskey(branch, "br_x") ? branch["br_x"] *= nh : ~ ;
        haskey(branch, "b_fr") ? branch["b_fr"] *= nh : ~ ;
        haskey(branch, "b_to") ? branch["b_to"] *= nh : ~ ;
        # zero-sequence data (optional), scaled by the same rules
        haskey(branch, "br_r0") ? branch["br_r0"] *= sqrt(nh) : ~ ;
        haskey(branch, "br_x0") ? branch["br_x0"] *= nh : ~ ;
        haskey(branch, "b0_fr") ? branch["b0_fr"] *= nh : ~ ;
        haskey(branch, "b0_to") ? branch["b0_to"] *= nh : ~ ;
        # neutral earthing of a transformer branch (as the re/xe of `xfmr` records)
        for w in ("1", "2")
            haskey(branch, "xe" * w) ? branch["xe" * w] *= nh : ~ ;
        end

        if haskey(branch, "vg")
            # With |tc| = 1, _stamp_branch! gives I_f = y_s (V_f − tc V_t),
            # matching the xfmr stamp I_f = y_s (V_f − a V_t), a = tr + j ti.
            # Hence angle(tc) = angle(a); retain the off-nominal tap magnitude.
            # Record the phase so rescaling replaces it rather than adding it again.
            phase = deg2rad(_vector_group_angle(branch["vg"], sequence))
            branch["shift"] += phase - get(branch, "vg_shift", 0.0)
            branch["vg_shift"] = phase
        end
    end

    # re-evaluate the bus shunt data: a shunt is a fixed physical element, so
    # its ADMITTANCE is frequency-dependent even though its rating is not.
    # In the MATPOWER sign convention bs > 0 is capacitive and bs < 0 is
    # inductive, so at harmonic h
    #   capacitor: B(h) = ω(h)·C       = bs·h
    #   reactor:   B(h) = −1/(ω(h)·L)  = bs/h
    # A conductive shunt (gs) is frequency-independent. Leaving bs unscaled
    # understates a capacitor bank by a factor h and overstates a reactor by
    # the same factor, which is exactly where harmonic resonances live.
    for shunt in values(get(ntw, "shunt", Dict{String,Any}()))
        if haskey(shunt, "filter_xl")
            # a passive tuned shunt filter (`_add_shunt_filters!`): its admittance at nh,
            # from its fundamental data, so rescaling gives the same value
            y = _shunt_filter_admittance(shunt["filter_r"], shunt["filter_xl"],
                                         shunt["filter_xc"], nh)
            shunt["gs"], shunt["bs"] = real(y), imag(y)
            continue
        end
        haskey(shunt, "bs") || continue
        shunt["bs"] = shunt["bs"] >= 0.0 ? shunt["bs"] * nh : shunt["bs"] / nh
    end

    # re-evaluate the gen data: the per-generator short-circuit impedance
    # fields (rsc, xsc) are the fundamental per-unit subtransient impedance
    # z_sc = rsc + j*xsc (see mpc.gen_sc).  At harmonic h the generator
    # presents the harmonic-scaled impedance
    #   z_sc(h) = rsc*sqrt(h) + j*xsc*h ,
    # so the shunt admittance to ground used by the harmonic constraints is
    #   Y_g(h) = gsc + j*bsc = 1/z_sc(h).
    # rsc = xsc = 0 (clean machine, no gen_sc row) ⇒ no ground path.
    for gen in values(ntw["gen"])
        rsc = get(gen, "rsc", 0.0)
        xsc = get(gen, "xsc", 0.0)
        if !iszero(rsc) || !iszero(xsc)
            Yh = 1 / (rsc * sqrt(nh) + im * xsc * nh)        # Y_g(h)
            gen["gsc"] = real(Yh)
            gen["bsc"] = imag(Yh)
        end
        # zero-sequence impedance to earth (optional), e.g., the leakage of a YNd step-up
        rsc0 = get(gen, "rsc0", 0.0)
        xsc0 = get(gen, "xsc0", 0.0)
        if !iszero(rsc0) || !iszero(xsc0)
            Y0 = 1 / (rsc0 * sqrt(nh) + im * xsc0 * nh)
            gen["gsc0"] = real(Y0)
            gen["bsc0"] = imag(Y0)
        end
    end

    # re-evaluate the transformer data
    if haskey(ntw, "xfmr") 
        for xfmr in values(ntw["xfmr"])
            haskey(xfmr, "xsc") ? xfmr["xsc"] *= nh : ~ ;
            haskey(xfmr, "r1")  ? xfmr["r1"] *= sqrt(nh) : ~ ;
            haskey(xfmr, "r2")  ? xfmr["r2"] *= sqrt(nh) : ~ ;

            haskey(xfmr, "xe1") ? xfmr["xe1"] *= nh : ~ ;
            haskey(xfmr, "xe2") ? xfmr["xe2"] *= nh : ~ ;

            xfmr["cnf1"] = haskey(xfmr, "vg") ? uppercase(xfmr["vg"][1]) : 'Y' ;
            xfmr["cnf2"] = haskey(xfmr, "vg") ? uppercase(xfmr["vg"][2]) : 'Y' ;

            angle = _vector_group_angle(get(xfmr, "vg", "Yy0"), sequence)
            xfmr["tr"] = cosd(angle)
            xfmr["ti"] = sind(angle)
    end end
    return ntw
end

"Sequence (`:positive`, `:negative` or `:zero`) of the integer harmonic order `nh`."
harmonic_sequence(nh::Int) =
    is_pos_sequence(nh) ? :positive : is_neg_sequence(nh) ? :negative : :zero

"""
    _vector_group_angle(vg, sequence)

Return the phase angle in degrees of vector group `vg` for `sequence`:
`-30k` for `:positive`, `+30k` for `:negative`, and `0` for `:zero`,
where the clock number `k` is parsed from `vg[3:end]`.
"""
function _vector_group_angle(vg::AbstractString, sequence::Symbol)
    shift = parse(Int, vg[3:end])
    return sequence === :positive ? -30.0 * shift :
           sequence === :negative ? 30.0 * shift : 0.0
end

"""
    _drop_out_of_service!(ntw) -> ntw

Remove the elements of network `ntw` that are out of service, with PowerModels' rules
(`ref_add_core!`), so that the IV formulations, which PowerModels filters, and the
second-order cone and robust programs, which read the data, see the same network:
buses with `bus_type` 4, and branches (`br_status`), generators (`gen_status`), loads,
bus shunts, `xfmr` records, active filters and passive shunt filters (`status`) that are
switched off or connected to a removed bus.
"""
function _drop_out_of_service!(ntw::Dict)
    buses = get(ntw, "bus", Dict{String,Any}())
    for (i, bus) in collect(buses)
        get(bus, "bus_type", 1) == 4 && delete!(buses, i)
    end
    live(id) = haskey(buses, string(id))
    for (key, status, bus_keys) in (("branch", "br_status", ("f_bus", "t_bus")),
                                    ("gen",    "gen_status", ("gen_bus",)),
                                    ("load",   "status", ("load_bus",)),
                                    ("shunt",  "status", ("shunt_bus",)),
                                    ("xfmr",   "status", ("f_bus", "t_bus")),
                                    ("filter", "status", ("bus",)),
                                    ("shunt_filter", "status", ("bus",)))
        haskey(ntw, key) || continue
        items = ntw[key]
        for (id, item) in collect(items)
            (get(item, status, 1) == 0 || !all(live(item[k]) for k in bus_keys if haskey(item, k))) &&
                delete!(items, id)
        end
    end
    return ntw
end

"""
    _shunt_filter_admittance(r, xl, xc, nh) -> ComplexF64

Admittance at harmonic order `nh` of a passive tuned shunt filter, a series RLC branch
to earth with resistance `r`, and inductive and capacitive reactances `xl` and `xc` at
the fundamental: `1 / (r + j(nh·xl − xc/nh))`. The resistance is taken as frequency
independent, so the quality factor of the filter is set by `r`. The filter is tuned to
the order `sqrt(xc/xl)`.
"""
_shunt_filter_admittance(r, xl, xc, nh) = 1 / complex(r, nh * xl - xc / nh)

"""
    _add_shunt_filters!(ntw) -> ntw

Add every passive tuned shunt filter of `ntw["shunt_filter"]` (columns `bus`, `r`, `xl`,
`xc` in pu at the fundamental, optional `status` and `earthed`) to `ntw["shunt"]` as a bus
shunt carrying `filter_r`, `filter_xl` and `filter_xc`. `_scale_network_to_harmonic!` sets
its `gs` and `bs` to the filter admittance at each harmonic, so every formulation models
it as a bus shunt. In the zero sequence the filter is an unearthed star, i.e., blocked,
unless `earthed = 1`, also with `zero_sequence_fallback`. Calling it twice adds nothing.
"""
function _add_shunt_filters!(ntw::Dict)
    haskey(ntw, "shunt_filter") || return ntw
    shunts = get!(ntw, "shunt", Dict{String,Any}())
    next = maximum((parse(Int, k) for k in keys(shunts)); init = 0)
    for id in sort(collect(keys(ntw["shunt_filter"])), by = k -> parse(Int, k))
        f = ntw["shunt_filter"][id]
        any(get(s, "filter_id", nothing) == id for s in values(shunts)) && continue
        get(f, "status", 1) == 0 && continue
        xl, xc = Float64(f["xl"]), Float64(f["xc"])
        xl > 0.0 && xc > 0.0 ||
            error("shunt filter $id: xl and xc must be positive, got xl = $xl, xc = $xc")
        y = _shunt_filter_admittance(Float64(f["r"]), xl, xc, 1)
        next += 1
        shunt = Dict{String,Any}("index" => next, "shunt_bus" => f["bus"], "status" => 1,
            "gs" => real(y), "bs" => imag(y), "filter_id" => id,
            "filter_r" => Float64(f["r"]), "filter_xl" => xl, "filter_xc" => xc,
            "source_id" => Any["shunt_filter", parse(Int, id)])
        # an unearthed star unless stated, also with `zero_sequence_fallback`
        shunt["earthed"] = get(f, "earthed", 0) == 1 || get(f, "earthed", false) == true
        shunts["$next"] = shunt
    end
    return ntw
end

"""
    HarmonicPowerModels.replicate
"""
function _HPM.replicate(data::Dict{String, Any};
                            bus_id::Int=1,
                            H::Array{Int}=Int[], 
                            xfmr_magn::Dict{String,Any}=Dict{String,Any}())
    ### Add entries to the fundamental data ####################################
    # set the branch current rating
    if haskey(data,"branch") 
        for branch in values(data["branch"])
            f_bus = data["bus"][string(branch["f_bus"])]
            t_bus = data["bus"][string(branch["t_bus"])]
            
            vmmin = min(f_bus["vmin"], t_bus["vmin"])
            
            # PowerModels per-unit uses S = V·I (three-phase folded into the
            # base), so the current limit is rate_a / V — no √3 factor. vmmin
            # (worst-case lowest voltage → highest current) keeps it conservative.
            branch["c_rating"] = branch["rate_a"] / vmmin
    end end

    # add xfmr current rating
    if haskey(data,"xfmr") 
        for xfmr in values(data["xfmr"])
            f_bus = data["bus"][string(xfmr["f_bus"])]
            t_bus = data["bus"][string(xfmr["t_bus"])]
            
            vmmin = min(f_bus["vmin"], t_bus["vmin"])
            
            xfmr["c_rating"] = xfmr["rateA"] / data["baseMVA"] / vmmin        # @Hakan: klopt dit
    end end

    # add the thd limits based on standard, if available
    for bus in values(data["bus"])
        if haskey(bus, "standard") && bus["standard"] in keys(thd_limits)
            bus["thdmax"] = thd_limits[bus["standard"]]
    end end

    ### create multi-network data structure, only keep ntws in H ###############
    hdata = _PMs.replicate(data, last(H))
    for nh in 1:last(H) if nh ∉ H delete!(hdata["nw"],"$nh") end end

    # every formulation sees the same network: out-of-service elements are removed
    # and passive tuned shunt filters become bus shunts (scaled per harmonic below)
    for ntw in values(hdata["nw"])
        _drop_out_of_service!(ntw)
        _add_shunt_filters!(ntw)
    end

    # add bus_id
    hdata["bus_id"] = bus_id

    # rename the case
    hdata["name"] = data["name"]
    haskey(data, "principle") ? hdata["principle"] = data["principle"] : ~ ;
    haskey(data, "angle_reference") ? hdata["angle_reference"] = data["angle_reference"] : ~ ;

    ### add entries to the harmonic data #######################################
    # add the xfmr magnetizing current
    if !isempty(xfmr_magn)
        sample_magnetizing_current(hdata, xfmr_magn)
    end

    # re-evaluate the data for each harmonic 
    for (nw,ntw) in hdata["nw"]
        # translate the ntw-id to an Int for the harmonic number 
        nh = parse(Int,nw)

        # re-evaluate load power
        for load in values(ntw["load"])
            bus = ntw["bus"]["$(get(load, "load_bus", load["source_id"][2]))"]

            mult = haskey(bus, "nh_$nh") ? bus["nh_$nh"] : 1.0 ;

            # Harmonic current rating of the unit, i.e. the cap on the harmonic
            # current it may inject (bound on crd/cid/cmd, and on the hosting
            # capacity I_h of the stochastic models).  Derived from the unit's
            # RATED FUNDAMENTAL current |S_d| / V_min at its bus, so that a unit
            # is never allowed to inject more harmonic current than the current
            # it is built for.  Computed BEFORE the harmonic power scaling below,
            # which is why it sits here.
            #
            # A "c_rating" already present in the input data wins: that is where
            # a converter nameplate, or a standards-based emission allowance such
            # as the IEEE-519 current-distortion limit (see
            # `ihd_current_limit_ieee_519`, which needs the site's I_sc/I_L ratio
            # and is therefore not derivable from the network data alone), is
            # supplied per load.
            if !haskey(load, "c_rating")
                vmin_d = get(bus, "vmin", 1.0)
                vmin_d > 0.0 || (vmin_d = 1.0)
                load["c_rating"] = sqrt(get(load, "pd", 0.0)^2 +
                                        get(load, "qd", 0.0)^2) / vmin_d
            end

            haskey(load, "pd") ? load["pd"] *= mult : ~ ;
            haskey(load, "qd") ? load["qd"] *= mult : ~ ;
            load["multiplier"] = mult

            if haskey(bus, "ref_angle")
                if is_pos_sequence(nh)
                    load["ref_angle"] = bus["ref_angle"]
                elseif is_neg_sequence(nh)
                    load["ref_angle"] = -bus["ref_angle"]
                elseif is_zero_sequence(nh)
                    load["ref_angle"] = 0.0
            end end

            if haskey(bus, "angle_range")
                load["harmonic_angle_range"] = bus["angle_range"]
            end
        end

        # re-evaluate gen 
        for gen in values(ntw["gen"])
            if haskey(gen, "isfilter") && gen["isfilter"] == 1
                # do nothing, is handled by constraints constraint_active_filter
                gen["pmin"] = -abs(gen["pmax"])
                gen["qmin"] = -abs(gen["qmax"])
            else #is true generator
                if nw != "1" #cost of harmonics set to 0 
                    if haskey(gen, "cost")
                        gen["cost"] *= 0 
                    end
                    #harmonics can be injected/absorbed to match load 
                    gen["pmin"] = -abs(gen["pmax"])
                    gen["qmin"] = -abs(gen["qmax"])
            end end
            gen_bus = gen["gen_bus"]
            # PowerModels per-unit uses S = V·I (three-phase folded into the base),
            # so the current rating is S / V, without a √3 factor, as for branches
            gen["c_rating"] = sqrt(max(abs(gen["pmin"]), abs(gen["pmax"]))^2 + max(abs(gen["qmin"]), abs(gen["qmax"]))^2) / ntw["bus"]["$gen_bus"]["vmin"]
        end

        # re-evaluate the bus data 
        for bus in values(ntw["bus"])
            # use fundamental as limit for rms
            bus["vminrms"] = bus["vmin"]
            bus["vmaxrms"] = bus["vmax"]
            
            # true harmonics don't have minimum voltage
            if nw != "1" 
                bus["vmin"] = 0.0 
            end

            # add the ihd limits based on standard, if available
            if haskey(bus, "standard") 
                std = bus["standard"]
                if std in keys(ihd_limits)
                    if nh <= length(ihd_limits[std])
                        bus["ihdmax"] = ihd_limits[std][nh]
                    else
                        @warn "harmonic $nh not included in $std"
        end end end end

        _scale_network_to_harmonic!(ntw, nh, harmonic_sequence(nh))
    end

    # warn about floating (ungrounded) harmonic components ⇒ singular Y_h
    for (nw, ntw) in hdata["nw"]
        nw == "1" && continue
        _warn_floating_harmonic_components(ntw, parse(Int, nw))
    end

    return hdata
end

"""
    fairness_weights(hdata, units) -> Dict{Int,Float64}

Fixed allocation weights w_d of the harmonic units `units` for the second-order
cone program, I_{d,h} = w_d·I_h. Under `"absolute equality"` every w_d = 1; under
`"weighted equality"` w_d is `load["fairness_weight"]` of the fundamental network
(default 1.0), which must be positive.
"""
function fairness_weights(hdata::Dict, units)
    principle = get(hdata, "principle", "absolute equality")
    fund = hdata["nw"]["1"]["load"]
    w = Dict{Int,Float64}()
    for d in units
        w[d] = principle == "weighted equality" ?
               Float64(get(get(fund, "$d", Dict{String,Any}()), "fairness_weight", 1.0)) : 1.0
        w[d] > 0.0 || error("fairness_weights: unit $d has a non-positive fairness_weight $(w[d])")
    end
    return w
end
