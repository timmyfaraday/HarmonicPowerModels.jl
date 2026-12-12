################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Hakan Ergun, Tom Van Acker                                          #
################################################################################
# Changelog:                                                                   #
# v0.2.0 -  reviewed TVA                                                       #
# v0.2.1 -  update_hdata_with_fairness_principle_data: optimized to only build #
#           the model once and update for each load                            #
# v0.3.0 -  Kalai-Smorodinsky bargaining: impedance method for the per-unit    #
#           maximum current, update_hdata_with_impedance_cmdmax!, and the      #
#           paper's isolated unit maximum, update_hdata_with_isolated_cmdmax!  #
################################################################################

"""
    update_hdata_with_fairness_principle_data!(hdata, model_type, hhc_optimizer)

Add the data a fairness principle needs before the hosting capacity solve. Only
the Kalai-Smorodinsky bargaining principle needs any: the maximum current
`load["cmdmax"]` each unit could inject at each harmonic if it were alone.

`hdata["ks_cmdmax"]` selects how `cmdmax` is computed:

- `"exact"` (default): one maximum efficiency solve of `model_type` per unit,
  see `update_hdata_with_exact_cmdmax!`. Exact for every constraint of the
  model, but it takes one solve per unit, i.e., hours on a transmission system.
- `"impedance"`: from the harmonic transfer impedance of the model, see
  `update_hdata_with_impedance_cmdmax!`. One factorisation per harmonic
  instead of one solve per unit. Exact when the constraints that couple
  harmonics do not bind, an upper bound otherwise.
- `"isolated"`: one maximum efficiency solve per unit with every other unit
  removed from every network, the fundamental included, see
  `update_hdata_with_isolated_cmdmax!`. This is the definition used for the
  dhhc paper (commit b001de8): each unit's maximum is taken as if it were
  alone in the network, at the operating point without the other loads.

Nothing is computed when every unit already carries `cmdmax` in every harmonic
network, so precomputed values can be supplied in the data.
"""
function update_hdata_with_fairness_principle_data!(hdata, model_type::Type, hhc_optimizer;
                                                   hpf_optimizer = hhc_optimizer)
    hdata["principle"] == "Kalai-Smorodinsky bargaining" || return

    all(haskey(load, "cmdmax") for (nw, ntw) in hdata["nw"] if nw ≠ "1"
                               for load in values(ntw["load"])) && return

    method = get(hdata, "ks_cmdmax", "exact")
    if method == "exact"
        update_hdata_with_exact_cmdmax!(hdata, model_type, hhc_optimizer)
    elseif method == "impedance"
        update_hdata_with_impedance_cmdmax!(hdata, model_type)
    elseif method == "isolated"
        update_hdata_with_isolated_cmdmax!(hdata, model_type, hhc_optimizer, hpf_optimizer)
    else
        error("update_hdata_with_fairness_principle_data!: ks_cmdmax = " *
              "\"$method\" is not recognised, use \"exact\", \"impedance\" " *
              "or \"isolated\".")
    end
end

"""
    update_hdata_with_exact_cmdmax!(hdata, model_type, hhc_optimizer)

Set `load["cmdmax"]` for every unit and harmonic network of `hdata` to the
maximum harmonic current of that unit when it is the only unit injecting, i.e.,
the maximum efficiency solution of `model_type` with all other units fixed at
zero. The units have no rating, so only the bus voltage and edge current limits
bound that maximum, and an error is thrown when none does. The model is built
once and only the bounds on the unit currents change between the solves, one
per unit.
"""
function update_hdata_with_exact_cmdmax!(hdata, model_type::Type, hhc_optimizer;
                                        units = collect(keys(hdata["nw"]["1"]["load"])))
    # make a deepcopy of the hdata and set its principle to maximum efficiency
    hdata_temp = deepcopy(hdata)
    hdata_temp["principle"] = "maximum efficiency"

    # instantiate once with all loads
    pm = _PMs.instantiate_model(hdata_temp, model_type, build_hhc;
                                ref_extensions=[ref_add_filter!, ref_add_xfmr!, ref_add_zero_sequence!])

    # solve the maximum efficiency harmonic hosting capacity problem for each
    # individual load: the harmonic networks are keyed by Int in the model and
    # by String in the data, and the fundamental network carries no unit
    # currents to bound
    nws = [n for n in _PMs.nw_ids(pm) if n ≠ fundamental(pm)]
    JuMP.set_optimizer(pm.model, hhc_optimizer)     # once, the model is reused
    for l in units
        # all other units are fixed at zero, the unit itself has no rating:
        # only the bus voltage and edge current limits bound it
        for n in nws, nl in keys(hdata_temp["nw"]["$n"]["load"])
            i = parse(Int, nl)
            for s in (:crd, :cid, :cmd)
                v = _PMs.var(pm, n, s, i)
                if nl == l
                    JuMP.has_upper_bound(v) && JuMP.delete_upper_bound(v)
                    s == :cmd ? JuMP.set_lower_bound(v, 0.0) :
                        JuMP.has_lower_bound(v) && JuMP.delete_lower_bound(v)
                else
                    JuMP.set_lower_bound(v, 0.0)
                    JuMP.set_upper_bound(v, 0.0)
                end
            end
        end

        # solve the harmonic hosting capacity problem for the single load
        results_hhc_temp = _PMs.optimize_model!(pm)
        status = results_hhc_temp["termination_status"]
        status in (_MOI.OPTIMAL, _MOI.ALMOST_OPTIMAL, _MOI.LOCALLY_SOLVED,
                   _MOI.ALMOST_LOCALLY_SOLVED) || error(
            "update_hdata_with_exact_cmdmax!: the maximum current of unit $l did " *
            "not solve (termination status $status). An unbounded maximum means " *
            "that no bus voltage or edge current limit binds that unit.")

        # write away the solution for each network
        for (nw, ntw) in results_hhc_temp["solution"]["nw"] if nw ≠ "1"
            hdata["nw"]["$nw"]["load"]["$l"]["cmdmax"] = ntw["load"]["$l"]["cmd"]
        end end
    end
end

"""
    update_hdata_with_isolated_cmdmax!(hdata, model_type, hhc_optimizer, hpf_optimizer)

Set `load["cmdmax"]` for every unit and harmonic network of `hdata` to the
maximum harmonic current of that unit when it is the only unit in the network:
every other unit is removed from every network, the fundamental included, and
the maximum efficiency problem of `model_type` is solved, with the fundamental
power flow (`hpf_optimizer`) for the second-order cone model. Without the other
loads the fundamental voltages are higher, and the harmonic voltage limits,
relative to them, give a larger maximum than `update_hdata_with_exact_cmdmax!`,
which keeps the operating point of all units. This is the definition of the
dhhc paper (commit b001de8), which reproduces its Tables III and IV.
"""
function update_hdata_with_isolated_cmdmax!(hdata, model_type::Type, hhc_optimizer, hpf_optimizer)
    model_type <: Union{dHHC_NLP, dHHC_SOC} || error(
        "update_hdata_with_isolated_cmdmax!: ks_cmdmax = \"isolated\" is only " *
        "defined for the deterministic models dHHC_NLP and dHHC_SOC.")
    for l in collect(keys(hdata["nw"]["1"]["load"]))
        # a copy with only unit l, solved for maximum efficiency
        hdata_temp = deepcopy(hdata)
        hdata_temp["principle"] = "maximum efficiency"
        for ntw in values(hdata_temp["nw"]), nl in collect(keys(ntw["load"]))
            nl ≠ l && delete!(ntw["load"], nl)
        end

        results = model_type <: dHHC_SOC ?
            solve_hhc(hdata_temp, model_type, hhc_optimizer, hpf_optimizer) :
            solve_hhc(hdata_temp, model_type, hhc_optimizer)
        status = results["termination_status"]
        status in (_MOI.OPTIMAL, _MOI.ALMOST_OPTIMAL, _MOI.LOCALLY_SOLVED,
                   _MOI.ALMOST_LOCALLY_SOLVED) || error(
            "update_hdata_with_isolated_cmdmax!: the maximum current of unit $l " *
            "did not solve (termination status $status).")

        # write away the solution for each harmonic network
        for (nw, ntw) in results["solution"]["nw"] if nw ≠ "1"
            hdata["nw"]["$nw"]["load"]["$l"]["cmdmax"] = ntw["load"]["$l"]["cmd"]
        end end
    end
end

"""
    update_hdata_with_impedance_cmdmax!(hdata, model_type)

Set `load["cmdmax"]` for every unit and harmonic network of `hdata` from the
harmonic transfer impedance of the hosting capacity model, without solving an
optimisation problem.

The model `model_type` is built once with `build_hhc`. In each harmonic network
the linear equality constraints (current balance, branch, transformer,
generator and unit current equations) define the network response to the unit
currents. With a single unit injecting at its fixed angle, every network
quantity is linear in the unit current `c`, i.e., `x = x0 + a c`, so one sparse
factorisation per harmonic gives `a` for all units at once. The maximum
current of unit `u` at harmonic `h` is then the largest `c` that satisfies,
within that harmonic network,

- every variable bound, e.g., the branch, transformer and generator current
  bounds (the units themselves have no rating),
- every second-order cone constraint, e.g., the individual harmonic voltage
  limit `|V_{b,h}| <= ihdmax_{b,h} * vm_b`, i.e.,
  `c <= ihdmax_{b,h} * vm_b / |Z_{b,u,h}|` with `Z_{b,u,h}` the transfer
  impedance between the bus of unit `u` and bus `b`,
- every linear inequality constraint.

An error is thrown when none of these binds a unit, i.e., when its maximum is
unbounded.

The method needs the equalities to fix the network state, which they do for a
well-posed network. It throws an error for a harmonic network where they do
not, rather than return a value that depends on an arbitrary choice.

Constraints that couple harmonics, i.e., the total harmonic distortion and the
RMS voltage and current limits, are not taken into account. The result equals
the exact single-unit maximum of `update_hdata_with_exact_cmdmax!` when those
do not bind, as in instance (i) of the dhhc paper, and is an upper bound
otherwise.

The original implementation of the dhhc paper used the driving point
impedance only, i.e., the voltage limit at the bus of the unit itself, which
is an upper bound when a remote bus reaches its limit first. Here every bus
and every bound is checked.
"""
function update_hdata_with_impedance_cmdmax!(hdata, model_type::Type)
    # build the maximum efficiency model once, without solving it
    hdata_temp = deepcopy(hdata)
    hdata_temp["principle"] = "maximum efficiency"
    pm = _PMs.instantiate_model(hdata_temp, model_type, build_hhc;
                                ref_extensions=[ref_add_filter!, ref_add_xfmr!, ref_add_zero_sequence!])
    model = pm.model

    # variables per harmonic network, and the constraints of the model grouped
    # per network: a constraint belongs to network n when all its variables do,
    # constraints that couple harmonics belong to none
    nws  = [n for n in _PMs.nw_ids(pm) if n ≠ fundamental(pm)]
    vars = Dict(n => _network_variables(pm, n) for n in nws)
    nwof = Dict(v => n for n in nws for v in vars[n])
    eqs  = _group_per_network(_model_constraints(model, _MOI.EqualTo{Float64}), nwof)
    les  = _group_per_network(_model_constraints(model, _MOI.LessThan{Float64}), nwof)
    ges  = _group_per_network(_model_constraints(model, _MOI.GreaterThan{Float64}), nwof)
    socs = _group_per_network([(JuMP.constraint_object(c).func, 0.0) for c in
            JuMP.all_constraints(model, Vector{JuMP.AffExpr}, _MOI.SecondOrderCone)], nwof)

    for n in nws
        ntw = hdata["nw"]["$n"]

        # unit currents are the parameters, the other variables the unknowns
        units = sort(collect(_PMs.ids(pm, n, :load)))
        par   = Dict(_PMs.var(pm, n, :cmd, u) => k for (k, u) in enumerate(units))
        free  = [v for v in vars[n] if !haskey(par, v)]
        col   = Dict(v => k for (k, v) in enumerate(free))

        # linear equalities of network n: A x + B c = rhs
        rows  = [f for (f, _) in eqs[n]]
        rhs   = [r for (_, r) in eqs[n]]
        Ai, Aj, Av = Int[], Int[], Float64[]
        Bi, Bj, Bv = Int[], Int[], Float64[]
        for (r, f) in enumerate(rows), (v, coef) in f.terms
            if haskey(par, v)
                push!(Bi, r); push!(Bj, par[v]); push!(Bv, coef)
            else
                push!(Ai, r); push!(Aj, col[v]); push!(Av, coef)
            end
        end
        nr, nc = length(rows), length(free)
        A  = _SPA.sparse(Ai, Aj, Av, nr, nc)
        B  = _SPA.sparse(Bi, Bj, Bv, nr, length(units))

        # network response x = x0 + X c
        x0, X = _network_response(A, B, rhs, n)

        # value and gradient of an affine function f(x, c) = f0 + fa c
        function aff(f)
            f0 = f.constant
            fa = zeros(length(units))
            for (v, coef) in f.terms
                if haskey(col, v)
                    j   = col[v]
                    f0 += coef * x0[j]
                    for k in eachindex(fa); fa[k] += coef * X[j, k]; end
                else
                    fa[par[v]] += coef
                end
            end
            return f0, fa
        end

        cmax = fill(Inf, length(units))

        # variable bounds and linear inequalities: lo <= f0 + fa c <= up
        lin = Tuple{JuMP.AffExpr, Float64, Float64}[]
        for v in vars[n]
            lo = JuMP.has_lower_bound(v) ? JuMP.lower_bound(v) : -Inf
            up = JuMP.has_upper_bound(v) ? JuMP.upper_bound(v) :  Inf
            (isfinite(lo) || isfinite(up)) && push!(lin, (JuMP.AffExpr(0.0, v => 1.0), lo, up))
        end
        for (f, r) in les[n]; push!(lin, (f, -Inf, r)); end
        for (f, r) in ges[n]; push!(lin, (f,  r, Inf)); end
        for (f, lo, up) in lin
            f0, fa = aff(f)
            for k in eachindex(units)
                cmax[k] = min(cmax[k], _linear_step(f0, fa[k], lo, up))
            end
        end

        # second-order cones within network n: ||y0 + ya c|| <= t0 + ta c
        for (func, _) in socs[n]
            resp = [aff(f) for f in func]
            y0 = [r[1] for r in resp[2:end]]
            for k in eachindex(units)
                ya = [r[2][k] for r in resp[2:end]]
                cmax[k] = min(cmax[k], _cone_step(resp[1][1], resp[1][2][k], y0, ya))
            end
        end

        for (k, u) in enumerate(units)
            isfinite(cmax[k]) || error("update_hdata_with_impedance_cmdmax!: " *
                "the maximum current of unit $u at harmonic $n is unbounded, i.e., " *
                "no bus voltage or edge current limit binds it.")
            ntw["load"]["$u"]["cmdmax"] = max(cmax[k], 0.0)
        end
    end
end

"""
    _network_response(A, B, rhs, n)

Return the response of the network variables `x` to the unit currents `c`
defined by the linear equalities `A x + B c = rhs` of harmonic network `n`, as
`x = x0 + X c`. Throw an error when the equalities do not fix the network
variables, i.e., when `A` is not square and non-singular, since the response,
and so `cmdmax`, would then not be unique.
"""
function _network_response(A, B, rhs, n)
    nr, nc = size(A)
    F = nr == nc ? LinearAlgebra.lu(A; check=false) : nothing
    (F !== nothing && LinearAlgebra.issuccess(F)) || error(
        "update_hdata_with_impedance_cmdmax!: the linear equalities of harmonic " *
        "$n do not fix the network ($nr equalities for $nc network variables), " *
        "so the impedance method does not apply, use hdata[\"ks_cmdmax\"] = " *
        "\"exact\" instead.")
    return F \ rhs, F \ Matrix(-B)
end

"""
    _model_constraints(model, set_type)

Return the scalar affine constraints of `model` in sets of `set_type` as pairs
of the affine function, with its constant moved to the set, and the set value.
"""
function _model_constraints(model::JuMP.Model, set_type::Type)
    out = Tuple{JuMP.AffExpr, Float64}[]
    for c in JuMP.all_constraints(model, JuMP.AffExpr, set_type)
        obj = JuMP.constraint_object(c)
        push!(out, (obj.func, _MOI.constant(obj.set)))
    end
    return out
end

"""
    _network_variables(pm, n)

Return all JuMP variables that the model `pm` stores for network `n`.
"""
function _network_variables(pm::_PMs.AbstractPowerModel, n::Int)
    vars = JuMP.VariableRef[]
    for container in values(_PMs.var(pm, n))
        if container isa JuMP.VariableRef
            push!(vars, container)
        else
            for v in container
                v isa JuMP.VariableRef && push!(vars, v)
            end
        end
    end
    return unique(vars)
end

"""
    _group_per_network(cons, nwof)

Group the constraints `cons`, pairs of a function and a set value, per harmonic
network. `nwof` maps every network variable to its network. A constraint
belongs to network `n` when all its variables do. Constraints without variables
or with variables of several networks, e.g., the RMS and total harmonic
distortion limits, are left out.
"""
function _group_per_network(cons, nwof::Dict)
    out = Dict(n => Tuple{eltype(cons).parameters...}[] for n in unique(values(nwof)))
    for con in cons
        fs = con[1] isa AbstractVector ? con[1] : [con[1]]
        ns = Set(get(nwof, v, -1) for f in fs for v in keys(f.terms))
        length(ns) == 1 && first(ns) ≠ -1 && push!(out[first(ns)], con)
    end
    return out
end

"""
    _linear_step(f0, fa, lo, up)

Return the largest `c >= 0` such that `lo <= f0 + fa c <= up`, `0` when `c = 0`
already violates the bounds and `Inf` when the bounds never bind.
"""
function _linear_step(f0, fa, lo, up)
    tol = 1e-9 * max(1.0, abs(f0))
    (f0 < lo - tol || f0 > up + tol) && return 0.0
    fa >  1e-14 && isfinite(up) && return max((up - f0) / fa, 0.0)
    fa < -1e-14 && isfinite(lo) && return max((lo - f0) / fa, 0.0)
    return Inf
end

"""
    _cone_step(t0, ta, y0, ya)

Return the largest `c >= 0` such that `||y0 + ya c|| <= t0 + ta c`, `0` when
`c = 0` already violates the cone and `Inf` when the cone never binds.
"""
function _cone_step(t0, ta, y0, ya)
    # (ya'ya - ta^2) c^2 + 2 (y0'ya - t0 ta) c + (y0'y0 - t0^2) <= 0
    qa = sum(abs2, ya) - ta^2
    qb = 2 * (sum(y0 .* ya) - t0 * ta)
    qc = sum(abs2, y0) - t0^2
    (t0 < 0.0 || qc > 1e-9 * max(1.0, t0^2)) && return 0.0
    if qa > 1e-14
        return max((-qb + sqrt(max(qb^2 - 4 * qa * qc, 0.0))) / (2 * qa), 0.0)
    elseif qb > 1e-14
        return max(-qc / qb, 0.0)
    end
    return Inf
end

""
function update_hdata_with_fundamental_hpf_results!(hdata, model_type::Type, optimizer)
    # remove all but the fundamental network
    hpf_data = deepcopy(hdata)
    for n in keys(hpf_data["nw"])
        if n ≠ "1"
            delete!(hpf_data["nw"], n)
        end
    end

    # solve hpf problem for the fundamental harmonic only
    hpf_results = solve_hpf(hpf_data, model_type, optimizer)
    status = hpf_results["termination_status"]
    status in (_MOI.OPTIMAL, _MOI.LOCALLY_SOLVED, _MOI.ALMOST_LOCALLY_SOLVED) ||
        error("update_hdata_with_fundamental_hpf_results!: the fundamental " *
              "harmonic power flow did not solve (termination status $status); " *
              "the hosting capacity would otherwise use a flat-start profile.")

    # update hdata with the results of the hpf problem
    for (i, bus) in hdata["nw"]["1"]["bus"]
        # cap at vmax: a power flow that ends a hair above vmax would otherwise
        # make the rms headroom sqrt(vmaxrms^2 - vm^2) imaginary
        vm = floor(hpf_results["solution"]["nw"]["1"]["bus"][i]["vm"], digits=10)
        bus["vm"] = haskey(bus, "vmax") ? min(vm, bus["vmax"]) : vm
        bus["va"] = hpf_results["solution"]["nw"]["1"]["bus"][i]["va"]
    end
    update_hdata_with_angle_offsets!(hdata)
    for (b, branch) in hdata["nw"]["1"]["branch"]
        branch["cm_fr"] = sqrt( hpf_results["solution"]["nw"]["1"]["branch"][b]["cr_fr"]^2 
                                + hpf_results["solution"]["nw"]["1"]["branch"][b]["ci_fr"]^2)
        branch["cm_to"] = sqrt( hpf_results["solution"]["nw"]["1"]["branch"][b]["cr_to"]^2 
                                + hpf_results["solution"]["nw"]["1"]["branch"][b]["ci_to"]^2)
    end
    for (l, load) in hdata["nw"]["1"]["load"]
        # a load out of service has no solution and no fundamental current
        sol = get(hpf_results["solution"]["nw"]["1"]["load"], l, nothing)
        load["cm"] = sol === nothing ? 0.0 : sqrt(sol["crd"]^2 + sol["cid"]^2)
    end
    for (g, gen) in hdata["nw"]["1"]["gen"]
        gen["cm"] = sqrt(   hpf_results["solution"]["nw"]["1"]["gen"][g]["crg"]^2 
                            + hpf_results["solution"]["nw"]["1"]["gen"][g]["cig"]^2)
    end
    if haskey(hdata["nw"]["1"], "xfmr")
        for (x, xfmr) in hdata["nw"]["1"]["xfmr"]
            xfmr["ctm_fr"] = sqrt(  hpf_results["solution"]["nw"]["1"]["xfmr"][x]["crx_fr"]^2 
                                    + hpf_results["solution"]["nw"]["1"]["xfmr"][x]["cix_fr"]^2)
            xfmr["ctm_to"] = sqrt(  hpf_results["solution"]["nw"]["1"]["xfmr"][x]["crx_to"]^2 
                                    + hpf_results["solution"]["nw"]["1"]["xfmr"][x]["cix_to"]^2)
        end
    end
end

"""
    update_hdata_with_angle_offsets!(hdata)

Set `load["angle_offset"]` [deg] for every load in every harmonic network,
following `hdata["angle_reference"]`:

- `"local"` (default): harmonic angles are given relative to the unit's own
  fundamental bus voltage, as a converter model produces them. A time shift of
  the fundamental by θ_i rotates the h-th harmonic phasor by h·θ_i, so the angle
  in the network frame gains `angle_offset = h·θ_i`, with θ_i the fundamental
  voltage angle at the unit's bus.
- `"global"` (**deprecated**): offset 0 — harmonic angles are taken in the
  network frame, i.e., relative to the reference bus voltage, whatever the
  unit's position. Kept only to reproduce earlier results; it ignores the
  fundamental voltage angle at the unit's terminal, which the converter's
  harmonic angles are defined against.

Requires the fundamental bus voltage angles `bus["va"]` [deg], as set by
`update_hdata_with_fundamental_hpf_results!`, which calls this function. Solves
that skip the fundamental power flow (`solve_hhc` without an `hpf_optimizer`)
set no offsets.
"""
function update_hdata_with_angle_offsets!(hdata)
    mode = get(hdata, "angle_reference", "local")
    mode in ("global", "local") || error(
        "update_hdata_with_angle_offsets!: angle_reference = \"$mode\" is not " *
        "recognised; use \"local\" (default) or the deprecated \"global\".")
    mode == "global" && @warn "angle_reference = \"global\" is deprecated: harmonic " *
        "angles are defined against each unit's own fundamental bus voltage; use " *
        "\"local\" (the default)." maxlog=1

    fund_bus = hdata["nw"]["1"]["bus"]
    for (n, ntw) in hdata["nw"]
        n == "1" && continue
        nh = parse(Int, n)
        for load in values(ntw["load"])
            θ = mode == "local" ? fund_bus["$(load["load_bus"])"]["va"] : 0.0
            load["angle_offset"] = nh * θ
        end
    end
end