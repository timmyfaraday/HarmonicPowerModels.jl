################################################################################
# HarmonicPowerModels.jl                                                       #
# Robust Harmonic Hosting Capacity (RHHC): targeted evaluation.                #
#                                                                               #
# The oracle's ascent needs one constraint at many parameter points. The full  #
# evaluation (`moments_at` + `shhc_constraints`) recomputes every constraint   #
# at every harmonic from the network data. Here:                               #
#   - the admittance of the elements the model does not change is assembled   #
#     once per harmonic order and cached; a point only restamps the uncertain #
#     branches (NetworkCache);                                                 #
#   - one constraint needs only its harmonics and one or two rows of the       #
#     transfer impedance, i.e. one LU and one or two solves per harmonic, and #
#     the PCE square of one or two response vectors (ConstraintEvaluator).    #
# The arithmetic follows `shhc_moments`; the values agree to rounding.        #
################################################################################
# Author: Tom Van Acker                                                         #
################################################################################

import LinearAlgebra: lu, transpose

"""
    NetworkCache(hdata, model)

Harmonic admittance at parameter points of `model`, assembled from a cached admittance of the
fixed elements per (harmonic order, sequence) plus the stamps of the uncertain branches.
Thread-safe.
"""
struct NetworkCache{M<:AbstractNetworkModel}
    hdata::Dict
    model::M
    bus_idx::Dict{Int,Int}
    buses::Vector{Int}                         # non-clean bus ids, row order of the reduced Y
    keep::Vector{Int}                          # their matrix indices
    unc::Vector{Int}                           # uncertain branches
    ubr::Dict{Int,Tuple{Int,Int,ComplexF64}}   # branch => (from index, to index, tap)
    yfix::Dict{Tuple{Float64,Symbol},Matrix{ComplexF64}}
    zview::Dict{Int,Dict{String,Any}}          # h => zero-sequence view of the fixed branches
    lk::ReentrantLock
end

_tap(br) = (tm = get(br, "tap", 1.0); tm == 0.0 && (tm = 1.0); tm * cis(get(br, "shift", 0.0)))

function NetworkCache(hdata::Dict, model::AbstractNetworkModel)
    fund    = hdata["nw"]["1"]
    ids     = sort([b["bus_i"] for b in values(fund["bus"])])
    bus_idx = Dict(id => i for (i, id) in enumerate(ids))
    buses   = sort([b["bus_i"] for b in values(fund["bus"]) if !get(b, "is_clean", false)])
    unc     = uncertain_branches(model)
    ubr     = Dict(b => (bus_idx[fund["branch"]["$b"]["f_bus"]], bus_idx[fund["branch"]["$b"]["t_bus"]],
                         _tap(fund["branch"]["$b"])) for b in unc)
    return NetworkCache(hdata, model, bus_idx, buses, [bus_idx[b] for b in buses], unc, ubr,
                        Dict{Tuple{Float64,Symbol},Matrix{ComplexF64}}(),
                        Dict{Int,Dict{String,Any}}(), ReentrantLock())
end

# admittance of the fixed elements at harmonic order h (cached)
function _yfix(nc::NetworkCache, h::Real, sequence::Symbol)
    key = (Float64(h), sequence)
    Y = lock(() -> get(nc.yfix, key, nothing), nc.lk)
    Y === nothing || return Y
    nw  = isinteger(h) && haskey(nc.hdata["nw"], "$(Int(h))") &&
          harmonic_sequence(Int(h)) === sequence ? nc.hdata["nw"]["$(Int(h))"] :
          harmonic_network(nc.hdata, h; sequence)
    ntw = copy(nw)
    ntw["branch"] = Dict(k => v for (k, v) in nw["branch"] if !(parse(Int, k) in nc.unc))
    Y = _harmonic_admittance(ntw, nc.bus_idx)
    lock(() -> (nc.yfix[key] = Y), nc.lk)
    return Y
end

"Full harmonic admittance at the parameter point `p` and the (real) harmonic order `h`."
function fast_admittance(nc::NetworkCache, p, h::Real; sequence::Symbol = :positive)
    Y = copy(_yfix(nc, h, sequence))
    for b in nc.unc
        f, t, tc = nc.ubr[b]
        d = branch_data(nc.model, b, p, h, sequence)
        _stamp_branch!(Y, f, t, d.br_r, d.br_x, complex(d.g_fr, d.b_fr), complex(d.g_to, d.b_to), tc)
    end
    return Y
end

"""
    reduced_admittance(nc::NetworkCache, p, h; sequence = :positive) -> (Y, buses)

As [`reduced_admittance`](@ref) for `(hdata, model, p, h)`, from the cache.
"""
function reduced_admittance(nc::NetworkCache, p, h::Real; sequence::Symbol = :positive)
    Yr = fast_admittance(nc, p, h; sequence)[nc.keep, nc.keep]
    sequence === :zero && (Yr = first(_earth_floating(Yr)))
    return Yr, nc.buses
end

# zero-sequence view of the fixed (not uncertain) branches at the integer harmonic h (cached)
function _zero_branches(nc::NetworkCache, h::Int)
    v = lock(() -> get(nc.zview, h, nothing), nc.lk)
    v === nothing || return v
    nw  = nc.hdata["nw"]["$h"]
    ntw = copy(nw)
    ntw["branch"] = Dict(k => b for (k, b) in nw["branch"] if !(parse(Int, k) in nc.unc))
    v = _zero_sequence_view(ntw)["branch"]
    lock(() -> (nc.zview[h] = v), nc.lk)
    return v
end

_admittance_of(r, x) = abs(r) + abs(x) > 0.0 ? 1.0 / (r + im * x) : zero(ComplexF64)

# terminals (matrix indices, 0 for earth), tap, series admittance and shunt admittances
# (y_fr, y_to) of branch b at (p, h); at a zero-sequence harmonic a fixed branch is read
# from its zero-sequence view
function _branch_terminals(ce, b::Int, p, h::Int, bd = nothing)
    f, t, tc = ce.brinfo[b]
    nc = ce.nc
    if b in nc.unc
        x = bd !== nothing ? bd[b] : branch_data(nc.model, b, p, h, harmonic_sequence(h))
        return f, t, tc, 1.0 / (x.br_r + im * x.br_x), complex(x.g_fr, x.b_fr), complex(x.g_to, x.b_to)
    end
    if harmonic_sequence(h) !== :zero
        br = nc.hdata["nw"]["$h"]["branch"]["$b"]
        return f, t, tc, 1.0 / (br["br_r"] + im * br["br_x"]),
               complex(get(br, "g_fr", 0.0), get(br, "b_fr", 0.0)),
               complex(get(br, "g_to", 0.0), get(br, "b_to", 0.0))
    end
    br = _zero_branches(nc, h)["$b"]
    get(br, "earth_fr", false) && (f = 0)
    get(br, "earth_to", false) && (t = 0)
    return f, t, _tap(br), _admittance_of(br["br_r"], br["br_x"]),
           complex(get(br, "g_fr", 0.0), get(br, "b_fr", 0.0)),
           complex(get(br, "g_to", 0.0), get(br, "b_to", 0.0))
end

# (f, t, c_f, c_t) of the terminal current c_f·V_f + c_t·V_t limited by `:rmsi` constraint c;
# zero at a side that the zero-sequence view earths (a delta winding carries no current),
# as `_terminal_coefficients(br, side)` in `shhc_moments`
function _terminal_map(ce, c::ShhcConstraint, p, h::Int, bd = nothing)
    b, side = c.key
    f, t, tc, ys, yfr, yto = _branch_terminals(ce, b, p, h, bd)
    if harmonic_sequence(h) === :zero && !(b in ce.nc.unc)
        br = _zero_branches(ce.nc, h)["$b"]
        get(br, side === :fr ? "earth_fr" : "earth_to", false) == true &&
            return f, t, zero(ComplexF64), zero(ComplexF64)
    end
    cf, ct = _terminal_coefficients(ys, yfr, yto, tc, side)
    return f, t, cf, ct
end

"""
    ConstraintEvaluator(hdata, model, box)

Normalized violation of one chance constraint at a latent point, computed from only the
harmonics and transfer-impedance rows that constraint needs. `hdata` must carry the PCE data.
Floating zero-sequence units are omitted from `E`, `upos` and `W`; realizations that
change the participating units use the corresponding injection rows.
"""
struct ConstraintEvaluator{M<:AbstractNetworkModel}
    nc::NetworkCache{M}
    box::ParameterBox
    pb::Any
    K::Vector{Int}
    psi_norms::Vector{Float64}
    E::Dict{Int,Matrix{ComplexF64}}            # h => injected-current PCE rows w_d(cos + j sin)
    upos::Dict{Int,Vector{Int}}                # h => position in the reduced Y of each row's bus
    ids::Dict{Int,Vector{Int}}                 # h => unit (load) id of each row
    pos::Dict{Int,Int}                         # matrix index => position in the reduced Y
    cons::Vector{ShhcConstraint}               # nominal records (kind, key, harmonics, limit, λ)
    brinfo::Dict{Int,Tuple{Int,Int,ComplexF64}}   # branch => (from, to, tap) for :rmsi (key (branch, side))
    deps::Vector{Vector{Int}}                  # coordinate => uncertain branches it changes
    recomb::Bool                               # false: worst-case alignment (no recombination)
    W::Dict{Int,Vector{Float64}}               # h => allocation weight w_d of each unit row
    active_units::Dict{Int,Set{Int}}            # h => units with a return path at the nominal point
    exact::Bool                                # true: exact moments (`exact_quadratic_moments`)
    rules::Dict{Tuple{Float64,Float64},Tuple{Vector{Float64},Vector{Float64}}}   # Gauss rules per shape
end

# PCE injection rows in the original load order; omit only floating harmonic units.
# Recombination retains normal loads and zero weights as all-zero rows.
function _injection_rows(hdata, h, bus_idx, pos, wts, units, nk)
    pce = hdata["pce"]
    hunits = Set(pce["harmonic_units"])
    recomb = get(pce, "recombination", true)
    rows = Vector{ComplexF64}[]; ps = Int[]; ws = Float64[]; ids = Int[]
    for (d_str, load) in hdata["nw"]["$h"]["load"]
        d = parse(Int, d_str)
        d in hunits && d ∉ units && continue
        bd = bus_idx[load["load_bus"]]
        haskey(pos, bd) || continue                         # unit at an ideal ground
        w = get(wts, d, 0.0)
        recomb || (d in hunits && w != 0.0) || continue
        push!(rows, w .* (pce["cos_phi"][h][d] .+ im .* pce["sin_phi"][h][d]))
        push!(ps, pos[bd]); push!(ws, w); push!(ids, d)
    end
    E = isempty(rows) ? zeros(ComplexF64, 0, nk) : permutedims(reduce(hcat, rows))
    return (; E, upos = ps, W = ws, ids)
end

# Rebuild the rows if a zero-sequence realization changes which units can inject.
function _point_injections(ce::ConstraintEvaluator, h, floating)
    rows = (E = ce.E[h], upos = ce.upos[h], W = ce.W[h], ids = ce.ids[h])
    harmonic_sequence(h) === :zero || return rows
    hd = ce.nc.hdata
    hunits = Set(hd["pce"]["harmonic_units"])
    fl = Set(ce.nc.keep[i] for idx in floating for i in idx)
    units = _harmonic_units(hd["nw"]["$h"], hunits, ce.nc.bus_idx, fl)
    units == ce.active_units[h] && return rows
    return _injection_rows(hd, h, ce.nc.bus_idx, ce.pos,
        fairness_weights(hd, hd["pce"]["harmonic_units"]), units, length(ce.K))
end

function ConstraintEvaluator(hdata::Dict, model::AbstractNetworkModel, box::ParameterBox)
    nc   = NetworkCache(hdata, model)
    pce  = hdata["pce"]
    m0   = moments_at(hdata, model, nominal_point(box))
    pos  = Dict(i => j for (j, i) in enumerate(nc.keep))
    wts  = fairness_weights(hdata, pce["harmonic_units"])
    E    = Dict{Int,Matrix{ComplexF64}}(); upos = Dict{Int,Vector{Int}}()
    recomb = get(pce, "recombination", true)
    W = Dict{Int,Vector{Float64}}(); ids = Dict{Int,Vector{Int}}()
    for h in m0.harm_nw_ints
        haskey(pce["cos_phi"], h) || continue
        rows = _injection_rows(hdata, h, nc.bus_idx, pos, wts, m0.active_units[h], length(m0.K))
        E[h] = rows.E; upos[h] = rows.upos; W[h] = rows.W; ids[h] = rows.ids
    end
    exact = get(pce, "moments", "pce") == "exact"
    shapes = exact ? [Tuple(Float64.(pce["germ_shapes"][pce["germ_dim"][d]]))
                      for d in pce["harmonic_units"]] : Tuple{Float64,Float64}[]
    rules = _beta_gauss_rules(shapes, get(pce, "nquad", 60))
    fund   = hdata["nw"]["1"]["branch"]
    brinfo = Dict(parse(Int, k) => (nc.bus_idx[b["f_bus"]], nc.bus_idx[b["t_bus"]], _tap(b))
                  for (k, b) in fund)
    deps   = _dependencies(nc, box, minimum(m0.harm_nw_ints))
    return ConstraintEvaluator(nc, box, m0.pb, collect(m0.K), collect(Float64, m0.psi_norms), E,
                               upos, ids, pos, shhc_constraints(hdata, m0), brinfo, deps, recomb, W,
                               m0.active_units, exact, rules)
end

# PCE coefficients (re, im) of the voltage response at matrix index n, from the factorised
# transpose of the reduced Y (row n of its inverse = transfer impedances from the units)
function _response(ce::ConstraintEvaluator, Ft, n::Int, h::Int,
                   rows = (E = ce.E[h], upos = ce.upos[h]))
    nk = length(ce.K)
    haskey(ce.pos, n) || return zeros(nk), zeros(nk)    # ideal ground: V = 0
    e = zeros(ComplexF64, length(ce.pos)); e[ce.pos[n]] = 1.0
    x = Ft \ e
    C = isempty(rows.upos) ? zeros(ComplexF64, nk) : vec(transpose(x[rows.upos]) * rows.E)
    return real.(C), imag.(C)
end

# row n of the inverse of the reduced Y (zero for an ideal ground or for earth, n = 0)
function _zrow(ce::ConstraintEvaluator, Ft, n::Int)
    haskey(ce.pos, n) || return zeros(ComplexF64, length(ce.pos))
    e = zeros(ComplexF64, length(ce.pos)); e[ce.pos[n]] = 1.0
    return Ft \ e
end

# worst-case (no recombination) coefficient: (Σ_d w_d |u_d|)² as the mean, zero variance
function _worst_case_coef(ce::ConstraintEvaluator, u::AbstractVector, h::Int, weights = ce.W[h])
    c = zeros(length(ce.K)); c[1] = sum(weights .* abs.(u); init = 0.0)^2
    return c
end

# series admittance of branch b at (p, h): from the model if uncertain, else from the data
function _series_admittance(ce::ConstraintEvaluator, b::Int, p, h::Int)
    nc = ce.nc
    if b in nc.unc
        d = branch_data(nc.model, b, p, h, harmonic_sequence(h)); r, x = d.br_r, d.br_x
    else
        br = nc.hdata["nw"]["$h"]["branch"]["$b"]; r, x = br["br_r"], br["br_x"]
    end
    return 1.0 / (r + im * x)
end

"""
    fast_violation(ce, j, ξ, g) -> Float64

Normalized violation of constraint `j` (index in `shhc_constraints`) at the latent point `ξ`
for the hosting variables `g` (h ⇒ g_h = I_h²); equals [`normalized_violation`](@ref) of the
full evaluation to rounding.
"""
function fast_violation(ce::ConstraintEvaluator, j::Int, ξ, g)
    c  = ce.cons[j]
    # a unit current limit does not depend on the network
    c.kind === :rmsu && return normalized_violation(c, g, (K = ce.K, psi_norms = ce.psi_norms))
    p  = latent(ce.box, ξ)
    coef = Dict{Int,Vector{Float64}}()
    exact_rows = Dict{Int,Any}()
    for h in keys(c.coef)
        seq = harmonic_sequence(h)
        Yr = fast_admittance(ce.nc, p, h; sequence = seq)[ce.nc.keep, ce.nc.keep]
        floating = Vector{Int}[]
        seq === :zero && ((Yr, floating) = _earth_floating(Yr))
        rows = _point_injections(ce, h, floating)
        Ft = lu(transpose(Yr))
        if ce.exact && ce.recomb
            if c.kind === :rmsi
                f, t, cf, ct = _terminal_map(ce, c, p, h)
                u = cf .* _zrow(ce, Ft, f) .+ ct .* _zrow(ce, Ft, t)
            else
                bus = _constraint_bus(c)
                u = get(c.yscale, h, 1.0) .* _zrow(ce, Ft, ce.nc.bus_idx[bus])
            end
            exact_rows[h] = (r = rows.W .* u[rows.upos], ids = rows.ids)
            continue
        end
        if !ce.recomb
            if c.kind === :rmsi
                f, t, cf, ct = _terminal_map(ce, c, p, h)
                u = cf .* _zrow(ce, Ft, f) .+ ct .* _zrow(ce, Ft, t)
            else
                bus = _constraint_bus(c)
                u = get(c.yscale, h, 1.0) .* _zrow(ce, Ft, ce.nc.bus_idx[bus])
            end
            coef[h] = _worst_case_coef(ce, u[rows.upos], h, rows.W)
            continue
        end
        if c.kind === :rmsi
            f, t, cf, ct = _terminal_map(ce, c, p, h)
            arf, aif = _response(ce, Ft, f, h, rows); art, ait = _response(ce, Ft, t, h, rows)
            Ibr, Ibi = _combine(cf, arf, aif, ct, art, ait)
            coef[h] = galerkin_product(ce.pb, Ibr, Ibr) .+ galerkin_product(ce.pb, Ibi, Ibi)
        else
            bus = _constraint_bus(c)
            ar, ai = _response(ce, Ft, ce.nc.bus_idx[bus], h, rows)
            ysc = get(c.yscale, h, 1.0); ar, ai = ysc .* ar, ysc .* ai
            coef[h] = galerkin_product(ce.pb, ar, ar) .+ galerkin_product(ce.pb, ai, ai)
        end
    end
    isempty(exact_rows) || merge!(coef, _exact_coef(ce, exact_rows))
    F = ShhcConstraint(c.kind, c.key, coef, c.limit, c.λ)
    return normalized_violation(F, g, (K = ce.K, psi_norms = ce.psi_norms))
end

# Exact-moment coefficients of one constraint over its own harmonics (`exact_quadratic_moments`),
# in the layout K = 0:H of the full evaluation, from the responses per unit row at each harmonic
function _exact_coef(ce::ConstraintEvaluator, rows::Dict)
    pce   = ce.nc.hdata["pce"]
    hs    = sort(collect(keys(rows)))
    units = sort(unique(reduce(vcat, [rows[h].ids for h in hs]; init = Int[])))
    upos  = Dict(d => i for (i, d) in enumerate(units))
    R     = [zeros(ComplexF64, length(units)) for _ in hs]
    for (i, h) in enumerate(hs), (a, d) in enumerate(rows[h].ids)
        R[i][upos[d]] += rows[h].r[a]
    end
    rngs  = [[get(pce["angle_ranges"][h], d, (0.0, 0.0)) for d in units] for h in hs]
    shp   = [Tuple(Float64.(pce["germ_shapes"][pce["germ_dim"][d]])) for d in units]
    mean, C = _exact_quadratic_moments([R], rngs, shp, ce.rules)[1]
    cs    = _moment_coefficients(mean, C)
    nk    = length(ce.K)
    return Dict(h => (v = zeros(nk); v[1:length(cs[i])] .= cs[i]; v) for (i, h) in enumerate(hs))
end

# ──────────────────────────────────────────────────────────────────────────────
# Analytic gradient (adjoint)
# ──────────────────────────────────────────────────────────────────────────────
#
# For a constraint whose response at harmonic h is C = Σ_d z_d E_d, with z the row of
# Z = Y⁻¹ of its bus (or, for a branch current, y_s·(t⁻¹·z_f − z_t)), the derivative of
# F along a parameter follows from dZ = −Z dY Z:
#
#     dF = Σ_h −Re(rᵀ (∂Y/∂p) v) [+ Re(dy_s · Σ_k conj(G_k) D_k) for an uncertain branch]
#
# with r the response row, G = ∂F/∂C (complex, from the PCE square), q = E·conj(G) and the
# adjoint v = Y⁻¹ s, s the scatter of q onto the unit buses. One LU and two solves per
# harmonic give the whole gradient; ∂Y/∂p only involves the stamps of the uncertain
# branches the parameter changes, whose data are differentiated by central differences
# or ForwardDiff dual numbers (no linear algebra).

# ∂(z_k)/∂x of z = galerkin_product(pb, x, x), contracted with β: Σ_k β_k ∂z_k/∂x
function _galerkin_grad(pb, β::AbstractVector, x::AbstractVector)
    gr = zeros(length(x))
    for (j, l, k, v) in pb.M_nz
        if j == l
            gr[j] += 2v * β[k] * x[j]
        else
            gr[j] += 2v * β[k] * x[l]
            gr[l] += 2v * β[k] * x[j]
        end
    end
    return gr
end

# uncertain branches whose data change with each latent coordinate (probed at the nominal point)
function _dependencies(nc::NetworkCache, box::ParameterBox, h::Int)
    d   = length(box)
    deps = [Int[] for _ in 1:d]
    p0  = latent(box, zeros(d))
    for i in 1:d
        e = zeros(d); e[i] = 0.5
        p₊, p₋ = latent(box, e), latent(box, -e)
        for b in nc.unc
            seq = harmonic_sequence(h)
            branch_data(nc.model, b, p₊, h, seq) == branch_data(nc.model, b, p₋, h, seq) &&
                branch_data(nc.model, b, p₊, h, seq) == branch_data(nc.model, b, p0, h, seq) ||
                push!(deps[i], b)
        end
    end
    return deps
end

# HPM tag and maximum number of latent partials in one branch evaluation
struct _BranchDerivativeTag end
const _BRANCH_DERIVATIVE_CHUNK = 32

function _check_branch_derivative(branch_derivative)
    (branch_derivative === :central || branch_derivative === :dual) || throw(ArgumentError(
        "branch_derivative must be :central or :dual, got $(repr(branch_derivative))"))
    return nothing
end

# preserve the original diagnostic when a model cannot evaluate a dual point
function _dual_branch_call(f, b)
    try
        return f()
    catch err
        err isa MethodError || rethrow()
        error("branch $b: the data do not accept dual numbers; use " *
              "branch_derivative = :central. Original error: " * sprint(showerror, err))
    end
end

function _dual_branch_data(model::AbstractNetworkModel, branches, p, h, sequence)
    return Dict(b => _dual_branch_call(() -> branch_data(model, b, p, h, sequence), b)
                for b in branches)
end

function _dual_branch_data(model::ExactPiModel, branches, p, h, sequence)
    groups = Vector{Int}[]
    for b in branches
        k = findfirst(bs -> model.branches[first(bs)].zy === model.branches[b].zy, groups)
        k === nothing ? push!(groups, [b]) : push!(groups[k], b)
    end
    data = Dict{Int,NamedTuple}()
    for bs in groups
        b = first(bs)
        z, y = _dual_branch_call(() -> model.branches[b].zy(p, model.f1 * h, sequence), b)
        for b in bs
            br = model.branches[b]
            data[b] = _dual_branch_call(b) do
                len = br.len isa Function ? br.len(p) : br.len
                _exact_pi(br, len, z, y)
            end
        end
    end
    return data
end

# only the partials enter the adjoint; its values remain those of the plain forward pass
_branch_partial(x::Real, i) = 0.0
_branch_partial(x::ForwardDiff.Dual, i) = ForwardDiff.partials(x)[i]

function _dual_branch_derivatives(ce, ξ, h, sequence)
    d = length(ξ)
    data = Dict{Tuple{Int,Int},NamedTuple}()
    for lo in 1:_BRANCH_DERIVATIVE_CHUNK:d
        coords = lo:min(lo + _BRANCH_DERIVATIVE_CHUNK - 1, d)
        branches = sort(unique(vcat(ce.deps[coords]...)))
        isempty(branches) && continue
        n = length(coords)
        ξd = [ForwardDiff.Dual{_BranchDerivativeTag}(ξ[i],
                  ntuple(k -> i == coords[k] ? 1.0 : 0.0, n)) for i in 1:d]
        bd = _dual_branch_data(ce.nc.model, branches, latent(ce.box, ξd), h, sequence)
        for (k, i) in enumerate(coords), b in ce.deps[i]
            data[(i, b)] = map(x -> _branch_partial(x, k), bd[b])
        end
    end
    return data
end

"""
    fast_violation_gradient(ce, j, ξ, g; δ = 1e-6, branch_derivative = :central) -> (value, gradient)

Normalized violation of constraint `j` at the latent point `ξ` and its gradient with respect
to `ξ`, by the adjoint of the transfer impedances (see the comment above). The branch data of
the uncertain branches are differentiated by central differences with step `δ`
(`branch_derivative = :central`) or ForwardDiff dual numbers (`:dual`).

`:dual` needs branch data that carry the partials of a dual point through. A model that drops
them without an error, for example by solving an equation by bisection on plain bounds,
indexing a table by a value, or taking the value of a dual number, gives a wrong gradient.
Compare the two options on the model before relying on `:dual`.
"""
function fast_violation_gradient(ce::ConstraintEvaluator, j::Int, ξ::AbstractVector, g;
                                 δ::Real = 1e-6, branch_derivative = :central)
    _check_branch_derivative(branch_derivative)
    ce.cons[j].kind === :rmsu && return fast_violation(ce, j, ξ, g), zeros(length(ξ))
    ce.exact && branch_derivative === :dual && throw(ArgumentError(
        "exact moments require branch_derivative = :central"))
    if ce.exact && ce.recomb
        # exact moments: central differences in the latent coordinates (no adjoint yet)
        val = fast_violation(ce, j, ξ, g)
        grad = map(eachindex(ξ)) do i
            e = zeros(length(ξ)); e[i] = δ
            (fast_violation(ce, j, ξ .+ e, g) - fast_violation(ce, j, ξ .- e, g)) / (2δ)
        end
        return val, grad
    end
    c   = ce.cons[j]
    nc  = ce.nc
    d   = length(ξ)
    p   = latent(ce.box, ξ)
    hs  = sort(collect(keys(c.coef)))
    nk  = length(ce.K)
    deps = ce.deps

    # forward pass per harmonic: response row r, PCE response C and, for a branch, D
    fw = Dict{Int,Any}()
    coef = Dict{Int,Vector{Float64}}()
    for h in hs
        seq = harmonic_sequence(h)
        bd  = Dict(b => branch_data(nc.model, b, p, h, seq) for b in nc.unc)
        Y   = copy(_yfix(nc, h, seq))
        for b in nc.unc
            f, t, tc = nc.ubr[b]; x = bd[b]
            _stamp_branch!(Y, f, t, x.br_r, x.br_x, complex(x.g_fr, x.b_fr), complex(x.g_to, x.b_to), tc)
        end
        Yr  = Y[nc.keep, nc.keep]
        floating = Vector{Int}[]
        seq === :zero && ((Yr, floating) = _earth_floating(Yr))
        rows = _point_injections(ce, h, floating)
        F   = lu(Yr)
        row(n) = haskey(ce.pos, n) ? (e = zeros(ComplexF64, length(ce.pos)); e[ce.pos[n]] = 1.0;
                                       transpose(F) \ e) : zeros(ComplexF64, length(ce.pos))
        resp(rv) = isempty(rows.upos) ? zeros(ComplexF64, nk) : vec(transpose(rv[rows.upos]) * rows.E)
        if !ce.recomb
            # worst-case alignment: u_d per unit, the sum of magnitudes S_h, D_d = t⁻¹z_f − z_t
            if c.kind === :rmsi
                f, t, cf, ct = _terminal_map(ce, c, p, h, bd)
                xf, xt = row(f), row(t)
                r  = cf .* xf .+ ct .* xt
                Du = (xf[rows.upos], xt[rows.upos])
            else
                bus = _constraint_bus(c)
                r   = get(c.yscale, h, 1.0) .* row(nc.bus_idx[bus]); Du = nothing
            end
            u  = r[rows.upos]
            Sh = sum(rows.W .* abs.(u); init = 0.0)
            fw[h] = (F = F, r = r, C = nothing, D = Du, bd = bd, rows = rows, u = u, Sh = Sh)
            coef[h] = _worst_case_coef(ce, u, h, rows.W)
            continue
        end
        if c.kind === :rmsi
            f, t, cf, ct = _terminal_map(ce, c, p, h, bd)
            xf, xt = row(f), row(t)
            r  = cf .* xf .+ ct .* xt
            D  = (resp(xf), resp(xt))         # PCE voltage responses at the two ends
            fw[h] = (F = F, r = r, C = cf .* D[1] .+ ct .* D[2], D = D, bd = bd, rows = rows)
        else
            bus = _constraint_bus(c)
            r   = get(c.yscale, h, 1.0) .* row(nc.bus_idx[bus])
            fw[h] = (F = F, r = r, C = resp(r), D = nothing, bd = bd, rows = rows)
        end
        C = fw[h].C
        coef[h] = galerkin_product(ce.pb, real.(C), real.(C)) .+ galerkin_product(ce.pb, imag.(C), imag.(C))
    end

    # value and ∂F/∂α_h
    ES  = sum(coef[h][1] * g[h] for h in hs)
    Kh  = [k for k in ce.K if k != 0]
    S   = Dict(k => sum(coef[h][k+1] * g[h] for h in hs) for k in Kh)
    var = sum(ce.psi_norms[k+1] * S[k]^2 for k in Kh; init = 0.0)
    sd  = sqrt(var)
    Fv  = c.λ <= 0.0 ? ES : ES + c.λ * sd
    L   = c.limit
    val = L > 0.0 ? Fv / L - 1.0 : Fv - L
    scale = L > 0.0 ? 1.0 / L : 1.0

    grad = zeros(d)
    for h in hs
        rows = fw[h].rows
        β = zeros(nk); β[1] = g[h]
        if c.λ > 0.0 && sd > 0.0
            for k in Kh
                β[k+1] = c.λ * ce.psi_norms[k+1] * S[k] * g[h] / sd
            end
        end
        if ce.recomb
            C  = fw[h].C
            G  = _galerkin_grad(ce.pb, β, real.(C)) .+ im .* _galerkin_grad(ce.pb, β, imag.(C))
            q  = rows.E * conj.(G)
        else
            # ∂(g_h S_h²)/∂u_d contracted as Re(c_d du_d), c_d = 2 g_h S_h w_d conj(u_d)/|u_d|
            u  = fw[h].u
            q  = [abs(u[a]) > 0.0 ? 2 * g[h] * fw[h].Sh * rows.W[a] * conj(u[a]) / abs(u[a]) :
                  zero(ComplexF64) for a in eachindex(u)]
        end
        s  = zeros(ComplexF64, length(ce.pos))
        for (a, pa) in enumerate(rows.upos); s[pa] += q[a]; end
        v  = fw[h].F \ s
        r  = fw[h].r
        seq = harmonic_sequence(h)
        db = branch_derivative === :dual ? _dual_branch_derivatives(ce, ξ, h, seq) : nothing
        for i in 1:d, b in deps[i]
            x  = fw[h].bd[b]
            ys = 1.0 / (x.br_r + im * x.br_x)
            if branch_derivative === :central
                e = zeros(d); e[i] = δ
                x₊ = branch_data(nc.model, b, latent(ce.box, ξ .+ e), h, seq)
                x₋ = branch_data(nc.model, b, latent(ce.box, ξ .- e), h, seq)
                dys  = -ys^2 * ((x₊.br_r - x₋.br_r) + im * (x₊.br_x - x₋.br_x)) / (2δ)
                dyfr = ((x₊.g_fr - x₋.g_fr) + im * (x₊.b_fr - x₋.b_fr)) / (2δ)
                dyto = ((x₊.g_to - x₋.g_to) + im * (x₊.b_to - x₋.b_to)) / (2δ)
            else
                dx = db[(i, b)]
                dys  = -ys^2 * (dx.br_r + im * dx.br_x)
                dyfr = dx.g_fr + im * dx.b_fr
                dyto = dx.g_to + im * dx.b_to
            end
            f, t, tc = nc.ubr[b]
            # rᵀ dY v over the four stamp entries, kept buses only
            acc = zero(ComplexF64)
            for (a, bb, dy) in ((f, f, (dys + dyfr) / abs2(tc)), (t, t, dys + dyto),
                                (f, t, -dys / conj(tc)), (t, f, -dys / tc))
                (haskey(ce.pos, a) && haskey(ce.pos, bb)) || continue
                acc += r[ce.pos[a]] * dy * v[ce.pos[bb]]
            end
            grad[i] -= real(acc)
            # a branch-current constraint on an uncertain branch: its own terminal map
            # c_f, c_t moves too (`_terminal_coefficients`)
            if c.kind === :rmsi && b == c.key[1]
                dcf, dct = c.key[2] === :fr ? ((dys + dyfr) / abs2(tc), -dys / conj(tc)) :
                                              (-dys / tc, dys + dyto)
                Df, Dt = fw[h].D
                grad[i] += ce.recomb ? real(sum(conj.(G) .* (dcf .* Df .+ dct .* Dt))) :
                                       real(sum(q .* (dcf .* Df .+ dct .* Dt)))
            end
        end
    end
    return val, scale .* grad
end
