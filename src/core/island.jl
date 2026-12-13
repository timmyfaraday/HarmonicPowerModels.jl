################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/core/island.jl                                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
# v0.4.0 - a shunt does not need its island to be supplied                     #
################################################################################

################################################################################
# Islands — what supplies them                                                 #
################################################################################

"the unit types that put power into an island"
const _SOURCES = AbstractGenerator

"whether node `i` is a reference node at network index `n`"
function _is_reference(net::Network, i::Int, n::Int)
    nd = node(net, i; nw = n)

    return nd isa Node && nd.type == REF
end

"whether `island` holds a reference node at network index `n`"
_has_reference(net::Network, island, n::Int) = any(i -> _is_reference(net, i, n), island)

"""
    _draws(u)

Whether unit `u` needs its island to be supplied. True for every unit but a
constant admittance, which a voltage of zero satisfies, and for any unit type
whose own file says otherwise, e.g., a source of harmonic current.
"""
_draws(::AbstractUnit) = true
_draws(::AbstractShunt) = false

"whether a unit of `island` draws from it at network index `n`, see [`_draws`](@ref)"
_has_demand(net::Network, island, n::Int) =
    any(i -> any(u -> _draws(unit(net, u; nw = n)), node_units(net, i; nw = n)), island)

_has_source(net::Network, island, n::Int) =
    any(i -> any(u -> unit(net, u; nw = n) isa _SOURCES, node_units(net, i; nw = n)), island)

"""
    anchor_nodes(nm; nw)

The lowest node of every island at network index `nw` that has a source but no
reference node, sorted. These are the nodes
[`fnct_node_voltage_anchor`](@ref) pins.
"""
function anchor_nodes(net::Network, n::Int; decide::Bool = true)
    return [first(part) for part in islands(net; nw = n, decide)
            if !_has_reference(net, part, n) && _has_source(net, part, n)]
end

anchor_nodes(nm::NetworkModel{P}; nw::Int = nw_id_default(nm)) where {P<:AbstractProblemType} =
    anchor_nodes(network(nm), nw; decide = _decides(P))

################################################################################
# Islands — the check                                                          #
################################################################################

"at most `max` identifiers, for an error message"
_list(x; max::Int = 10) = length(x) <= max ? string(x) :
    string("[", join(x[1:max], ", "), ", … and ", length(x) - max, " more]")

"""
    _decides(P)

Whether a problem of type `P` chooses the position of the edges that can be opened,
as a dispatch problem does. A power flow holds every one of them where the data
puts it.
"""
_decides(::Type{P}) where {P<:AbstractProblemType} = P <: AbstractDispatchProblem

"""
    check_islands(data; decide = true)

Refuse a network that cannot pose a sensible problem over its islands, at every
network index of `data`; [`instantiate_model`](@ref) calls it before it builds.
Refused, with an `ArgumentError` that names the nodes, is an island that has
units that draw, see `_draws`, but no reference node and no source, i.e., no
generator. Its load has nothing to be supplied by, so the problem over it is
infeasible or, worse, solved with the load silently dropped. An island without
such units, e.g., an empty busbar section, or one with only shunts, which hold
it at zero voltage, as a harmonic network does where no harmonic source reaches
it, is fine, and so is an island with a source but no reference node, which is
anchored instead, see
[`fnct_node_voltage_anchor`](@ref).

Network indices that share a topology and have the same edges locked open are
checked once.
"""
function check_islands(data::NetworkData; decide::Bool = true)
    net  = network(data)
    seen = Set{Tuple{UInt,Vector{Int}}}()

    for n in nw_ids(data)
        top  = topology(net; nw = n)
        key  = (objectid(top),
                [e for e in top.edge if !connects(net.dim, net.edge[e], n; decide)])
        key in seen && continue
        push!(seen, key)

        parts = islands(net; nw = n, decide)
        for part in parts
            _check_supply(net, part, n)
        end
    end

    return nothing
end

"an error if `island` has units that draw from it, but no reference node and no source, at network index `n`"
function _check_supply(net::Network, island, n::Int)
    (_has_reference(net, island, n) || _has_source(net, island, n) ||
     !_has_demand(net, island, n)) && return nothing

    throw(ArgumentError(
        "at network index $n the nodes $(_list(island)) are an island with units but " *
        "no reference node and no source, so nothing can supply them; connect it to " *
        "the rest of the network, give it a generator, or take its units out of service"))
end
