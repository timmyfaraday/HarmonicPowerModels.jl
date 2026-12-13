################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 update_hdata_with_pce_data!: the angles of the harmonic #
#          sources as typed data, the expansion as the `:pce` dimension        #
################################################################################
#                                                                              #
# The angle of harmonic source `u` at order `h` is affine in its own germ,     #
#   φ_{u,h} = φ^{min}_{u,h} + (φ^{max}_{u,h} − φ^{min}_{u,h}) ω_u,             #
#   ω_u ~ Beta(α, β) on [0, 1],                                                #
# plus, for a source of a converter type, a shift affine in the germ that the  #
# type shares. A source keeps one germ over all its harmonics, so its harmonics#
# are perfectly correlated and different sources independent.                  #
#                                                                              #
# The network is linear at every harmonic, so the coefficient of every voltage #
# and current on basis row `k` solves the network equations with the sources   #
# injecting their own coefficient on that row. Those coefficients vanish but   #
# on the rows of one germ (and the mixed rows of a source and its type), the   #
# rows `PCESetup.rows`, which become the coordinates of the `:pce` dimension.  #
################################################################################

export AbstractAngleCentre, RangeCentre, ReferenceCentre, TypeGerm, AngleUncertainty
export PCESetup, pce_setup, add_pce_dimension, pose_over, pce_row, mean_id, is_mean

################################################################################
# The angles of the harmonic sources — data                                    #
################################################################################

"""
    AbstractAngleCentre

Where the support of the angle of a harmonic source is centred, given to
[`AngleUncertainty`](@ref) as `centre` (D7).
"""
abstract type AbstractAngleCentre end

"""
    RangeCentre()

The support is taken as given, so every source with the same support shares
one mean angle. The default.
"""
struct RangeCentre <: AbstractAngleCentre end

"""
    ReferenceCentre()

The support is shifted, keeping its width and shape, so that the mean angle of
a source is its own reference angle `i_angl_set`, see [`HarmonicSource`](@ref).
The support then gives the dispersion only, and a support of zero width gives
the deterministic hosting capacity source by source.
"""
struct ReferenceCentre <: AbstractAngleCentre end

"""
    TypeGerm(name, units, shift)

A germ shared by the harmonic sources `units` of one converter type, e.g., a
firing delay common to every phase-controlled converter. It shifts the angle of
order `h` of each of them by `s_min + (s_max − s_min) ω_t`, with
`(s_min, s_max) = shift[h]` [rad] and `ω_t` the germ of the type, which has the
shape of [`AngleUncertainty`](@ref). A source belongs to one type at most.
"""
struct TypeGerm
    name ::String
    units::Vector{Int}
    shift::Dict{Int,Tuple{Float64,Float64}}
end

"""
    AngleUncertainty(; support, shape, degree = 2, centre = RangeCentre(),
                     unit_support = Dict(), unit_shape = Dict(), types = TypeGerm[])

The random angles of the harmonic sources of a
[`StochasticHostingCapacityProblem`](@ref), see the header of this file.

# Fields
- `support`: the support `(φ_min, φ_max)` [rad] of the angle at order `h`,
  shared by every source, per order.
- `unit_support`: the support of source `u` at order `h`, per `(u, h)`, which
  takes precedence over `support`.
- `shape`: the shape `(α, β)` of the Beta distribution of every germ.
- `unit_shape`: the shape of the germ of source `u`, per `u`, which takes
  precedence over `shape`.
- `degree`: the total degree of the expansion.
- `centre`: an [`AbstractAngleCentre`](@ref).
- `types`: the [`TypeGerm`](@ref)s.

The supports are given in the frame of the angle reference of the problem, see
[`AbstractAngleReference`](@ref), which turns them into the frame of the
network.
"""
Base.@kwdef struct AngleUncertainty
    support     ::Dict{Int,Tuple{Float64,Float64}}
    unit_support::Dict{Tuple{Int,Int},Tuple{Float64,Float64}} = Dict{Tuple{Int,Int},Tuple{Float64,Float64}}()
    shape       ::Tuple{Float64,Float64}
    unit_shape  ::Dict{Int,Tuple{Float64,Float64}}            = Dict{Int,Tuple{Float64,Float64}}()
    degree      ::Int                                         = 2
    centre      ::AbstractAngleCentre                         = RangeCentre()
    types       ::Vector{TypeGerm}                            = TypeGerm[]

    function AngleUncertainty(support, unit_support, shape, unit_shape, degree, centre, types)
        degree >= 1 || throw(ArgumentError("the degree of the expansion is at least 1, got $degree"))
        all(s -> all(>(0), s), Iterators.flatten((values(unit_shape), (shape,)))) ||
            throw(ArgumentError("the shape (α, β) of a Beta distribution is positive"))
        typed = reduce(vcat, (t.units for t in types); init = Int[])
        allunique(typed) || throw(ArgumentError("a harmonic source belongs to one converter type at most"))

        return new(support, unit_support, shape, unit_shape, degree, centre, types)
    end
end

"the support of the angle of source `u` at order `h`"
function _support(au::AngleUncertainty, u::Int, h::Int)
    haskey(au.unit_support, (u, h)) && return au.unit_support[(u, h)]
    haskey(au.support, h) ||
        throw(ArgumentError("the angle of harmonic source $u has no support at order $h"))

    return au.support[h]
end

"the shape of the germ of source `u`"
_shape(au::AngleUncertainty, u::Int) = get(au.unit_shape, u, au.shape)

"the support of an angle in the frame of the network: centred, then offset by the angle reference"
_centred(::RangeCentre, (lo, hi), ::Float64, ::Float64) = (lo, hi)
_centred(::ReferenceCentre, (lo, hi), θ::Float64, Eω::Float64) = recentre_range(lo, hi, θ, Eω)

################################################################################
# The expansion — data                                                         #
################################################################################

"""
    PCESetup

The expansion of a [`StochasticHostingCapacityProblem`](@ref), built by
[`pce_setup`](@ref) and given to the model as `ext[:pce]`.

# Fields
- `basis`: the [`PCEBasis`](@ref), one germ per source and per type.
- `rows`: the basis rows of the coordinates of the `:pce` dimension, the
  constant row `1` first, see the header of this file.
- `products`: per basis row `l` of the square of a quantity, the terms
  `(a, b, t)` over its coordinates `a ≤ b`: the coefficient of
  `|x|²` on row `l` is `∑ t (Re x_a Re x_b + Im x_a Im x_b)`, with `t` the
  Galerkin tensor, doubled off the diagonal.
- `coef`: the coefficients of `e^{jφ_{u,h}}` over the coordinates, per source
  `u` and coordinate `c` of `:harmonic`.
- `support`: the support of `φ_{u,h}` in the frame of the network [rad], per
  `(u, c)`, which a sample of the angles draws from.
- `germ`: the germ of every source and every source of a type, per source,
  `(own, type)` with `type == 0` for a source of no type.
- `bound`: the [`AbstractChanceBound`](@ref) of the limits.
"""
struct PCESetup
    basis   ::PCEBasis
    rows    ::Vector{Int}
    products::Dict{Int,Vector{Tuple{Int,Int,Float64}}}
    coef    ::Dict{Tuple{Int,Int},Vector{ComplexF64}}
    support ::Dict{Tuple{Int,Int},Tuple{Float64,Float64}}
    germ    ::Dict{Int,Tuple{Int,Int}}
    bound   ::AbstractChanceBound
end

"""
    pce_setup(data, au, fundamental, angle_reference, bound)

The [`PCESetup`](@ref) of the harmonic sources of `data`, a window over the
harmonics, see [`harmonics_only`](@ref), with angles `au`, an
[`AngleUncertainty`](@ref), around the [`FundamentalPoint`](@ref)
`fundamental` in the [`AbstractAngleReference`](@ref) `angle_reference`, and
the limits held by the [`AbstractChanceBound`](@ref) `bound`.
"""
function pce_setup(data::NetworkData, au::AngleUncertainty, fundamental::FundamentalPoint,
                   angle_reference::AbstractAngleReference, bound::AbstractChanceBound)
    dim     = dimension(data)
    sources = harmonic_sources(data)
    isempty(sources) && throw(ArgumentError("the data hold no harmonic source in service"))
    all(u -> u in sources, (u for t in au.types for u in t.units)) ||
        throw(ArgumentError("a converter type lists a unit that is not a harmonic source in service"))

    N      = length(sources)
    type   = Dict(u => (N + k, t) for (k, t) in enumerate(au.types) for u in t.units)
    germ   = Dict(u => (g, haskey(type, u) ? first(type[u]) : 0) for (g, u) in enumerate(sources))
    shapes = vcat([_shape(au, u) for u in sources], fill(au.shape, length(au.types)))
    basis  = cached_pce_basis(shapes, au.degree)
    rows   = _physical_rows(basis, values(germ))

    coef    = Dict{Tuple{Int,Int},Vector{ComplexF64}}()
    support = Dict{Tuple{Int,Int},Tuple{Float64,Float64}}()
    for n in nw_ids(data), u in ids(network(data), HarmonicSource; nw = n)
        c  = coordinates(dim, n).harmonic
        h  = harmonic_order(dim, n)
        hs = nw_component(dim, network(data).unit[u], n)::HarmonicSource
        α, β   = _shape(au, u)
        lo, hi = _centred(au.centre, _support(au, u, h), hs.i_angl_set, α / (α + β)) .+
                 _angle_offset(angle_reference, fundamental, hs.node, h)
        g, t   = germ[u]
        cs, sn = t == 0 ? affine_trig_pce(basis, g, lo, hi) :
                          affine2_trig_pce(basis, g, lo, hi, t, last(type[u]).shift[h]...)

        coef[(u, c)]    = complex.(cs[rows], sn[rows])
        support[(u, c)] = (lo, hi)
    end

    return PCESetup(basis, rows, _products(basis, rows), coef, support, germ, bound)
end

"""
    _physical_rows(basis, germs)

The basis rows a coefficient of a voltage or a current can live on: the
constant row, the rows of one germ, and the mixed rows of a source and its type
for the pairs `germs`, `(own, type)`.
"""
function _physical_rows(basis::PCEBasis, germs)
    pairs = Set((g, t) for (g, t) in germs if t != 0)
    physical(k) = (nz = findall(!iszero, view(basis.ind, k, :));
                   length(nz) <= 1 || (length(nz) == 2 && (nz[1], nz[2]) in pairs))

    return [k for k in 1:basis.dim if physical(k)]
end

"the Galerkin terms of a square over the coordinates `rows`, per basis row of the square"
function _products(basis::PCEBasis, rows::Vector{Int})
    pos      = Dict(k => a for (a, k) in enumerate(rows))
    products = Dict{Int,Vector{Tuple{Int,Int,Float64}}}()
    for (j, l, k, t) in basis.M_nz
        haskey(pos, j) && haskey(pos, l) || continue
        push!(get!(products, k, Tuple{Int,Int,Float64}[]), (pos[j], pos[l], j == l ? t : 2t))
    end

    return products
end

################################################################################
# The expansion — the `:pce` dimension                                         #
################################################################################

"""
    add_pce_dimension(data, setup)

`data` posed over one more dimension, `:pce`, with a coordinate per basis row
of `setup.rows`, the row as the property `:k`, see [`PCESetup`](@ref). The
dimension is the slowest varying one, and every component holds at a
coordinate of `:pce` what it held at the same other coordinates: the network
is deterministic, only the harmonic sources are not.
"""
add_pce_dimension(data::NetworkData, setup::PCESetup) =
    pose_over(data, :pce, [Dict{Symbol,Any}(:k => k) for k in setup.rows])

"""
    pose_over(data, name, properties)

`data` posed over one more dimension, `name`, the slowest varying one, with a
coordinate per entry of `properties`. Every component holds at a coordinate of
`name` what it held at the same other coordinates.
"""
function pose_over(data::NetworkData, name::Symbol, properties::Vector{Dict{Symbol,Any}})
    dim  = dimension(data)
    over = add_dimension(dim, name, length(properties); properties)
    from = [only(nw_ids(dim; Base.structdiff(coordinates(over, m), NamedTuple{(name,)})...))
            for m in nw_ids(over)]

    I = Dict{Int,AbstractNode}(i => _slice(c, dim, from) for (i, c) in nodes(network(data)))
    E = Dict{Int,AbstractEdge}(e => _slice(c, dim, from) for (e, c) in edges(network(data)))
    U = Dict{Int,AbstractUnit}(u => _slice(c, dim, from) for (u, c) in units(network(data)))
    net = Network(I, E, U; dim = over, ext = deepcopy(network(data).ext))

    return NetworkData(net; name = data.name, s_base_mva = s_base_mva(data), ext = deepcopy(data.ext))
end

"the basis row of network index `n`"
pce_row(dim::Dimension, n::Int) = dim_prop(dim, n, :pce, :k)::Int

"the network index of the mean, basis row 1, that shares every other coordinate of `n`"
mean_id(dim::Dimension, n::Int) = similar_id(dim, n; pce = 1)

"whether network index `n` holds the mean of the expansion"
is_mean(dim::Dimension, n::Int) = pce_row(dim, n) == 1

for f in (:pce_row, :mean_id, :is_mean)
    @eval $f(nm::NetworkModel, n::Int) = $f(dimension(nm), n)
    @eval $f(data::NetworkData, n::Int) = $f(dimension(data), n)
end

"the expansion of a stochastic model, `ext[:pce]`"
pce_setup(nm::NetworkModel)::PCESetup = nm.ext[:pce]
