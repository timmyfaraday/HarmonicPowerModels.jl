################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 _harmonic_admittance and shhc_moments: the response of  #
#          every limit to each source, solved by the network equations (D10)   #
# v0.4.0 - the network equations as one sparse linear system, no solver,      #
#          updated in place at a new parameter point                           #
# v0.4.0 - the transfer impedances at the harmonic orders, from v0.3.0       #
#          reduced_harmonic_impedance and calculate_pos_seq_harmonic_impedance #
################################################################################
#                                                                              #
# The network is linear at every harmonic once the fundamental is data, so a   #
# limited quantity at the harmonic coordinate `c`, a voltage or a current, is  #
#   x_c = ∑_u R_{c,u} (−i_{u,c}),                                              #
# with `i_{u,c}` the current of source `u`. The network equations of the      #
# hosting capacity are a sparse linear system in its variables at the         #
# harmonics, read off the model once; one factorisation gives the response    #
# `R` to every source. No admittance matrix is assembled apart from the       #
# model, so the reduction and the full models describe one network, and a    #
# new parameter point rewrites only the rows that moved.                      #
################################################################################

export LimitResponse, ResponseSystem, update_system!, limit_responses, harmonic_sources
export TransferImpedances, transfer_impedances

"""
    LimitResponse

One limit as a sum of squares over the harmonics, see [`fnct_limit`](@ref),
with its quantity written by its responses: at harmonic coordinate `c`,
`x_c = ∑_u response[c][u] m_{u,c} e^{jφ_{u,c}}` for sources drawing the current
`m e^{jφ}`, and the limit `∑_c |x_c|² ≤ rhs`.

# Fields
- `name`, `key`: the row the limit registers, e.g., `:cstr_node_ihd`, `(6, 5)`.
- `response`: per coordinate of `:harmonic`, the response per source, in the
  order of `sources` of [`limit_responses`](@ref).
- `rhs`: what the fundamental leaves of the bound.
"""
struct LimitResponse
    name    ::Symbol
    key     ::Any
    response::Dict{Int,Vector{ComplexF64}}
    rhs     ::Float64
end

"one limit as the response model writes it, before its solve"
struct _LimitRecord
    name::Symbol
    key ::Any
    xs  ::Vector{Any}
    rhs ::Float64
end

"""
    fnct_unit(nm, HarmonicSource; nw)

In the response problem every harmonic source draws no current, `i_{u,n} = 0`:
the [`ResponseSystem`](@ref) puts a unit current on the right-hand side of
these rows, one source and harmonic at a time.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
                  ) where {P<:HarmonicResponseProblem,F<:IVRFormulation}
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)

    for u in ids(nm, HarmonicSource; nw)
        constrain!(nm, :cstr_unit_spectrum, (u, :real), JuMP.@build_constraint(i_unit_real[u] == 0.0); nw)
        constrain!(nm, :cstr_unit_spectrum, (u, :imag), JuMP.@build_constraint(i_unit_imag[u] == 0.0); nw)
    end

    return nothing
end

"the response problem writes no limit, it records it, see [`LimitResponse`](@ref)"
function _limit_sum_sq!(nm::NetworkModel{P,F}, name::Symbol, key, xs, rhs; nw::Int
                       ) where {P<:HarmonicResponseProblem,F<:AbstractFormulationType}
    push!(nm.ext[:limit_records]::Vector{_LimitRecord}, _LimitRecord(name, key, collect(xs), rhs))

    return nothing
end

"the response problem shares no capacity"
fnct_principle(::NetworkModel{P,F}) where {P<:HarmonicResponseProblem,F<:AbstractFormulationType} = nothing

"the response problem is a linear system, it has no objective"
objective(::NetworkModel{P,F}) where {P<:HarmonicResponseProblem,F<:AbstractFormulationType} = nothing

register_model!(HarmonicResponseProblem, HarmonicIVRFormulation)

"the harmonic sources of `data` in service at any of its network indices, sorted"
harmonic_sources(data::NetworkData) =
    sort!(unique(u for n in nw_ids(data) for u in ids(network(data), HarmonicSource; nw = n)))

################################################################################
# The response system                                                          #
################################################################################

"""
    ResponseSystem(data, fundamental)

The network equations of a [`HarmonicResponseProblem`](@ref) over the
harmonics of `data`, see [`harmonics_only`](@ref), around the
[`FundamentalPoint`](@ref) `fundamental`, held as the sparse linear system
`A x = B` they are: `x` the free variables of the model, one column of `B` per
harmonic source and harmonic coordinate, the source drawing a unit current
there. The system is read off the model, so the responses and the full
stochastic model describe one network, and no solver is involved.

[`update_system!`](@ref) brings it to other data of the same shape, a branch
at another parameter point, say, rewriting only the rows that moved, see
[`update_model!`](@ref). [`limit_responses`](@ref) solves it.

Every row of the model must be an equality and every fixed variable zero: at
the harmonics only the harmonic sources drive the network.

# Fields
- `nm`: the response model.
- `sources`: the harmonic sources, in the order of every response.
- `col`: the column of every free variable.
- `row`: the row of every constraint with a term, a balance without terms has none.
- `base`: `A` with the rows that ever moved cleared, and `moved` those rows.
- `A`, `B`: the system.
- `columns`: per harmonic coordinate, its columns of `B`, one per source.
"""
mutable struct ResponseSystem
    nm     ::NetworkModel
    sources::Vector{Int}
    col    ::Dict{JuMP.VariableRef,Int}
    row    ::Dict{JuMP.ConstraintRef,Int}
    base   ::SparseArrays.SparseMatrixCSC{Float64,Int}
    moved  ::Dict{Int,Vector{Pair{Int,Float64}}}
    A      ::SparseArrays.SparseMatrixCSC{Float64,Int}
    B      ::SparseArrays.SparseMatrixCSC{Float64,Int}
    columns::Dict{Int,Vector{Int}}
end

function ResponseSystem(data::NetworkData, fundamental::FundamentalPoint)
    sources = harmonic_sources(data)
    isempty(sources) && throw(ArgumentError("the data hold no harmonic source in service"))
    nm  = instantiate_model(data, HarmonicResponseProblem, HarmonicIVRFormulation;
                            ext = Dict{Symbol,Any}(:fundamental => fundamental,
                                                   :limit_records => _LimitRecord[]))
    lp  = JuMP.lp_matrix_data(nm.model)

    fixed = lp.x_lower .== lp.x_upper
    all(iszero, lp.x_lower[fixed]) && lp.b_lower == lp.b_upper && all(iszero, lp.b_lower) ||
        throw(ArgumentError("the response problem holds an inequality or a source other than " *
                            "the harmonic sources; at the harmonics only they drive the network"))
    used = vec(any(!iszero, lp.A; dims = 1))
    free = findall(j -> !fixed[j] && used[j], eachindex(lp.variables))
    # a node no unit or edge reaches at an order, e.g., behind a delta winding in
    # the zero sequence, has a balance without terms: `0 = 0`, no equation
    keep = findall(vec(any(!iszero, lp.A[:, free]; dims = 2)))
    length(keep) == length(free) ||
        throw(ArgumentError("the response problem has $(length(keep)) equations in " *
                            "$(length(free)) unknowns, a linear system needs as many of each"))

    col = Dict(lp.variables[j] => k for (k, j) in enumerate(free))
    row = Dict(lp.affine_constraints[r] => k for (k, r) in enumerate(keep))
    A   = lp.A[keep, free]

    # source `u` drawing a unit current at network index `n`, see `fnct_unit`
    dim     = dimension(data)
    store   = registered_constraints(nm)
    columns = Dict{Int,Vector{Int}}()
    I, J, k = Int[], Int[], 0
    for n in nw_ids(data), u in sources
        k += 1
        push!(get!(() -> Int[], columns, coordinates(dim, n).harmonic), k)
        entry = get(store, (n, :cstr_unit_spectrum, (u, :real)), nothing)
        entry === nothing && continue                               # out of service at `n`
        push!(I, row[first(entry)]); push!(J, k)
    end
    B = SparseArrays.sparse(I, J, fill(-1.0, length(I)), size(A, 1), k)

    return ResponseSystem(nm, sources, col, row, copy(A), Dict{Int,Vector{Pair{Int,Float64}}}(), A, B, columns)
end

"""
    update_system!(sys, data)

Bring the [`ResponseSystem`](@ref) `sys` to `data`, of the same shape as the
data it holds, by building its model again, see [`update_model!`](@ref), and
rewriting the rows of the system whose constraint moved. Returns `sys`.
"""
function update_system!(sys::ResponseSystem, data::NetworkData)
    store  = registered_constraints(sys.nm)
    before = Dict(k => last(v) for (k, v) in store)
    empty!(sys.nm.ext[:limit_records])
    update_model!(sys.nm, data)

    for (k, (ref, c)) in store
        c === before[k] && continue
        iszero(MOI.constant(c.set)) ||
            throw(ArgumentError("the constraint $k moved off zero, the harmonics hold a source " *
                                "other than the harmonic sources"))
        r = get(sys.row, ref, nothing)
        if r === nothing                                            # a balance without terms
            any(v -> haskey(sys.col, v), (v for (_, v) in JuMP.linear_terms(c.func))) &&
                throw(ArgumentError("the constraint $k gained terms, the data changed the shape of the model"))
            continue
        end
        haskey(sys.moved, r) || (sys.base[r, :] .= 0.0)
        sys.moved[r] = Pair{Int,Float64}[_column(sys, v, k) => a for (a, v) in JuMP.linear_terms(c.func)
                                          if haskey(sys.col, v) || !JuMP.is_fixed(v)]
    end
    SparseArrays.dropzeros!(sys.base)

    I = [r for (r, terms) in sys.moved for _ in terms]
    J = [first(t) for (_, terms) in sys.moved for t in terms]
    V = [last(t) for (_, terms) in sys.moved for t in terms]
    sys.A = sys.base + SparseArrays.sparse(I, J, V, size(sys.base)...)

    return sys
end

"the column of the free variable `v`, an error where the model changed shape"
_column(sys::ResponseSystem, v::JuMP.VariableRef, key) =
    get(() -> throw(ArgumentError("the constraint $key names a variable the response system " *
                                  "does not hold, the data changed the shape of the model")),
        sys.col, v)

"the coefficients of the affine quantity `x` on the free variables of `sys`"
function _coefficients(sys::ResponseSystem, x)
    terms = Tuple{Int,Float64}[(sys.col[v], a) for (a, v) in JuMP.linear_terms(JuMP.AffExpr(0.0) + x)
                               if haskey(sys.col, v)]
    return SparseArrays.sparsevec(first.(terms), last.(terms), length(sys.col))
end

"""
    limit_responses(sys::ResponseSystem; only = nothing) -> Vector{LimitResponse}
    limit_responses(data, fundamental) -> Vector{LimitResponse}

The [`LimitResponse`](@ref) of every limit of the [`ResponseSystem`](@ref)
`sys`, or of the limit at position `only` alone, or of every limit of the
system of `data` around `fundamental`, its sources in the order of
[`harmonic_sources`](@ref): one sparse factorisation solves the response to
every source at every harmonic.
"""
function limit_responses(sys::ResponseSystem; only::Union{Nothing,Int} = nothing)
    X       = LinearAlgebra.lu(sys.A) \ Matrix(sys.B)
    dim     = dimension(sys.nm.data)
    records = sys.nm.ext[:limit_records]::Vector{_LimitRecord}
    only === nothing || (records = records[only:only])

    return map(records) do rec
        response = Dict{Int,Vector{ComplexF64}}()
        for (n, (r, i)) in rec.xs
            c    = coordinates(dim, n).harmonic
            cols = sys.columns[c]
            cr, ci = _coefficients(sys, r), _coefficients(sys, i)
            response[c] = [complex(LinearAlgebra.dot(cr, view(X, :, k)), LinearAlgebra.dot(ci, view(X, :, k)))
                           for k in cols]
        end
        LimitResponse(rec.name, rec.key, response, rec.rhs)
    end
end

limit_responses(data::NetworkData, fundamental::FundamentalPoint) =
    limit_responses(ResponseSystem(data, fundamental))

"""
    TransferImpedances

The transfer impedances of a network at its harmonic orders, see
[`transfer_impedances`](@ref).

# Fields
- `nodes`: the nodes, in the order of the rows of every matrix.
- `sources`: the harmonic sources, in the order of the columns.
- `Z`: per harmonic order, the matrix of the voltage at each node per unit
  current each source injects [pu]. A node or source out of service at an
  order has a row or column of zeros there.
"""
struct TransferImpedances
    nodes  ::Vector{Int}
    sources::Vector{Int}
    Z      ::Dict{Int,Matrix{ComplexF64}}
end

"""
    transfer_impedances(sys::ResponseSystem) -> TransferImpedances
    transfer_impedances(data, fundamental) -> TransferImpedances

The transfer impedances of the [`ResponseSystem`](@ref) `sys`, or of the system
of `data` around `fundamental`: per harmonic order, the voltage at every node
per unit current every harmonic source injects, with the other sources at zero.
The entry of a source at its own node is its driving-point impedance.

This is the frequency scan of the network at its harmonic orders: pose `data`
over every order of interest, e.g., `1:50`, for a fine scan.
"""
function transfer_impedances(sys::ResponseSystem)
    X     = LinearAlgebra.lu(sys.A) \ Matrix(sys.B)
    data  = sys.nm.data
    dim   = dimension(data)
    nodes = sort!(collect(keys(network(data).node)))
    Z     = Dict{Int,Matrix{ComplexF64}}()
    for n in nw_ids(data)
        cols = sys.columns[coordinates(dim, n).harmonic]
        Zn   = zeros(ComplexF64, length(nodes), length(sys.sources))
        for (r, i) in enumerate(nodes)
            v = _voltage(sys.nm, i, n)
            v === nothing && continue
            cr, ci = _coefficients(sys, v[1]), _coefficients(sys, v[2])
            for (s, k) in enumerate(cols)
                # `B` draws a unit current, the impedance is per unit injected
                Zn[r, s] = -complex(LinearAlgebra.dot(cr, view(X, :, k)), LinearAlgebra.dot(ci, view(X, :, k)))
            end
        end
        Z[harmonic_order(dim, n)] = Zn
    end
    return TransferImpedances(nodes, sys.sources, Z)
end

transfer_impedances(data::NetworkData, fundamental::FundamentalPoint) =
    transfer_impedances(ResponseSystem(data, fundamental))
