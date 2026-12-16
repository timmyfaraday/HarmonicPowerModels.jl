################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 src/robust/fast_eval.jl: one limit at a parameter point #
#          on the nodes of the uncertain lines, at the orders of the limit, or #
#          every limit                                                         #
################################################################################
#                                                                              #
# The oracle asks for the limits at many parameter points, its search for one  #
# limit at a time. A                                                           #
# point changes the admittance of the uncertain lines alone, so with `V₀` the  #
# voltages at their nodes per source and `Z₀` per unit current drawn at each   #
# of these nodes, both of the nominal network, the voltages at the point are   #
#   V = (I − Z₀ ΔY)⁻¹ V₀,                                                      #
# `ΔY` the change of the nodal admittance of the lines, and a limited quantity #
# with the nominal response `r₀` and the response `z` to these currents is     #
#   r = r₀ + (z ΔY + d) V,                                                     #
# `d` the change of the terminal currents of the lines it holds itself. This   #
# is exact, not an expansion. `V₀`, `Z₀`, `r₀` and `z` are read once off the   #
# nominal [`ResponseSystem`](@ref), so the evaluator describes the network of  #
# the model and assembles no admittance matrix of its own. Every order stands  #
# alone, and an evaluation writes nothing, so evaluations may run in parallel. #
################################################################################

"""
    _OrderNetwork

The nominal network at one network index as the uncertain lines see it.

# Fields
- `h`, `sequence`: the harmonic order and its sequence.
- `lines`: per uncertain line in service, its branch, the positions of its two
  nodes in `V` and its nominal nodal admittance.
- `V`: the voltage at every node of these lines, per source.
- `Z`: the voltage at every one of these nodes, per unit current drawn at each.
"""
struct _OrderNetwork
    h       ::Int
    sequence::AbstractSequence
    lines   ::Vector{Tuple{Int,Int,Int,NTuple{3,ComplexF64}}}
    V       ::Matrix{ComplexF64}
    Z       ::Matrix{ComplexF64}
end

"""
    _LimitTerm

A limited quantity at one network index.

# Fields
- `n`, `c`: the network index and its harmonic coordinate.
- `r`: the nominal response, per source.
- `z`: the response per unit current drawn at every node of the [`_OrderNetwork`](@ref).
- `own`: the terminal currents of uncertain lines the quantity holds, the
  position of the line, its terminal and the coefficient.
"""
struct _LimitTerm
    n  ::Int
    c  ::Int
    r  ::Vector{ComplexF64}
    z  ::Vector{ComplexF64}
    own::Vector{Tuple{Int,Int,ComplexF64}}
end

"""
    LimitEvaluator(sys, data, uncertain)

The limits at a point of the [`UncertainLines`](@ref) `uncertain`, see the
header of this file: one at the orders it uses alone, [`limit_response`](@ref),
or every limit, [`limit_responses`](@ref).
`sys` is the [`ResponseSystem`](@ref) of `data` at the nominal point, read here
and not kept.
"""
struct LimitEvaluator
    uncertain::UncertainLines
    rows     ::Dict{Int,Dict{String,Any}}
    orders   ::Dict{Int,_OrderNetwork}
    limits   ::Vector{Tuple{Symbol,Any,Float64,Vector{_LimitTerm}}}
end

"the nodal admittance `(y_ff, y_ft, y_tt)` of a two-terminal π-section, half its shunt at each end"
function _nodal_admittance(r::Real, x::Real, g::Real, b::Real)
    y = inv(complex(r, x))
    s = y + complex(g, b) / 2
    return (s, -y, s)
end

function LimitEvaluator(sys::ResponseSystem, data::NetworkData, uncertain::UncertainLines)
    dim, net = dimension(data), network(data)
    cases    = data.ext[:case]["branch"]
    ids_unc  = sort!(collect(keys(uncertain.lines(latent(uncertain.box, nominal_latent(uncertain.box))))))
    store    = registered_constraints(sys.nm)

    # the uncertain lines in service and their nodes, per network index, and one
    # unit current drawn at each of these nodes as a right-hand side
    nodes, inservice = Dict{Int,Vector{Int}}(), Dict{Int,Vector{Int}}()
    I, J, k = Int[], Int[], 0
    drawn = Dict{Int,UnitRange{Int}}()
    for n in nw_ids(data)
        inservice[n] = [e for e in ids_unc if is_active(dim, net.edge[e], n)]
        nodes[n]     = sort!(unique(i for e in inservice[n] for i in net.edge[e].terminals))
        for (q, i) in enumerate(nodes[n])
            push!(I, sys.row[first(store[(n, :cstr_node_balance, (i, :real))])]); push!(J, k + q)
        end
        drawn[n] = (k + 1):(k + length(nodes[n]))
        k += length(nodes[n])
    end
    R = Matrix(SparseArrays.sparse(I, J, fill(-1.0, length(I)), size(sys.A, 1), k))
    F = LinearAlgebra.lu(sys.A)
    X, D = F \ Matrix(sys.B), F \ R

    # the complex response of the quantity `(re, im)` to the columns `cols` of `S`
    response(S, (re, im), cols) = complex.(S[:, cols]' * _coefficients(sys, re), S[:, cols]' * _coefficients(sys, im))

    orders = Dict{Int,_OrderNetwork}()
    for n in nw_ids(data)
        c   = coordinates(dim, n).harmonic
        at  = Dict(i => q for (q, i) in enumerate(nodes[n]))
        v   = [(var(sys.nm, :v_real; nw = n)[i], var(sys.nm, :v_imag; nw = n)[i]) for i in nodes[n]]
        V   = zeros(ComplexF64, length(v), length(sys.sources))
        Z   = zeros(ComplexF64, length(v), length(v))
        for (q, x) in enumerate(v)
            V[q, :] = response(X, x, sys.columns[c])
            Z[q, :] = response(D, x, drawn[n])
        end
        lines = map(inservice[n]) do e
            br = net.edge[e]
            x(q) = first(nw_value(dim, q, n))
            (e, at[br.terminals[1]], at[br.terminals[2]],
             _nodal_admittance(x(br.r), x(br.x), x(br.g_shnt), x(br.b_shnt)))
        end
        orders[n] = _OrderNetwork(harmonic_order(dim, n), harmonic_sequence(dim, n), lines, V, Z)
    end

    # the terminal currents of the uncertain lines, `a x_re + b x_im` in the real part
    # of a quantity being the coefficient `a − jb` on the complex current
    current = Dict{JuMP.VariableRef,Tuple{Int,Int,Int,ComplexF64}}()
    for n in nw_ids(data), (l, (e, _...)) in enumerate(orders[n].lines), (t, a) in enumerate(edge_arcs(sys.nm, e; nw = n))
        current[var(sys.nm, :i_term_real, a; nw = n)] = (n, l, t, 1.0)
        current[var(sys.nm, :i_term_imag, a; nw = n)] = (n, l, t, -1.0im)
    end

    limits = map(sys.nm.ext[:limit_records]::Vector{_LimitRecord}) do rec
        terms = map(rec.xs) do (n, x)
            c   = coordinates(dim, n).harmonic
            own = Tuple{Int,Int,ComplexF64}[]
            for (a, v) in JuMP.linear_terms(JuMP.AffExpr(0.0) + first(x))
                haskey(current, v) || continue
                (_, l, t, w) = current[v]
                push!(own, (l, t, a * w))
            end
            _LimitTerm(n, c, response(X, x, sys.columns[c]), response(D, x, drawn[n]), own)
        end
        (rec.name, rec.key, rec.rhs, terms)
    end

    return LimitEvaluator(uncertain, Dict(e => cases[e] for e in ids_unc), orders, limits)
end

"""
    limit_response(ev, ξ, j) -> LimitResponse

The [`LimitResponse`](@ref) of the limit at position `j` at the latent point
`ξ`, by the [`LimitEvaluator`](@ref) `ev`. The line models are computed at the
orders of that limit alone.
"""
function limit_response(ev::LimitEvaluator, ξ, j::Int)
    (name, key, rhs, terms) = ev.limits[j]
    models = ev.uncertain.lines(latent(ev.uncertain.box, ξ))

    return LimitResponse(name, key, Dict(t.c => _term_response(ev, models, t) for t in terms), rhs)
end

"""
    limit_responses(ev::LimitEvaluator, ξ) -> Vector{LimitResponse}

The [`LimitResponse`](@ref) of every limit at the latent point `ξ`, in the
order of [`limit_responses`](@ref) of the response system, the voltages of every
order solved once.
"""
function limit_responses(ev::LimitEvaluator, ξ)
    models = ev.uncertain.lines(latent(ev.uncertain.box, ξ))
    at     = Dict(n => _order_change(ev, models, n) for n in keys(ev.orders))
    V      = Dict(n => (LinearAlgebra.I - o.Z * first(at[n])) \ o.V for (n, o) in ev.orders)

    return map(ev.limits) do (name, key, rhs, terms)
        LimitResponse(name, key, Dict(t.c => t.r .+ transpose(V[t.n]) * _term_weights(ev, t, at[t.n]...) for t in terms), rhs)
    end
end

"""
    _order_change(ev, models, n) -> (ΔY, Δ)

The change of the nodal admittance of the uncertain lines at the network index
`n` under the line models `models`: over the nodes of the order and, as its
entries `(ff, ft, tt)`, per line.
"""
function _order_change(ev::LimitEvaluator, models, n::Int)
    o  = ev.orders[n]
    m  = size(o.V, 1)
    ΔY = zeros(ComplexF64, m, m)
    Δ  = NTuple{3,ComplexF64}[]
    for (e, f, t, y0) in o.lines
        δ = _nodal_admittance(Float64.(line_parameters(models[e], ev.rows[e], o.h, o.sequence))...) .- y0
        ΔY[f, f] += δ[1]; ΔY[f, t] += δ[2]
        ΔY[t, f] += δ[2]; ΔY[t, t] += δ[3]
        push!(Δ, δ)
    end

    return ΔY, Δ
end

"the weights `z ΔY + d` of the voltages in the limited quantity `t`, see the header of this file"
function _term_weights(ev::LimitEvaluator, t::_LimitTerm, ΔY::Matrix{ComplexF64}, Δ::Vector{NTuple{3,ComplexF64}})
    w = transpose(ΔY) * t.z
    for (l, k, a) in t.own
        (_, f, to, _) = ev.orders[t.n].lines[l]
        w[f]  += a * Δ[l][k == 1 ? 1 : 2]
        w[to] += a * Δ[l][k == 1 ? 2 : 3]
    end

    return w
end

"the response per source of the limited quantity `t` alone under the line models `models`"
function _term_response(ev::LimitEvaluator, models, t::_LimitTerm)
    o     = ev.orders[t.n]
    ΔY, Δ = _order_change(ev, models, t.n)
    u     = transpose(LinearAlgebra.I - o.Z * ΔY) \ _term_weights(ev, t, ΔY, Δ)

    return t.r .+ transpose(o.V) * u
end
