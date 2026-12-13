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
################################################################################
#                                                                              #
# The network is linear at every harmonic once the fundamental is data, so a   #
# limited quantity at the harmonic coordinate `c`, a voltage or a current, is  #
#   x_c = ∑_u R_{c,u} (−i_{u,c}),                                              #
# with `i_{u,c}` the current of source `u`. The responses `R` are solved once, #
# by the network equations of the hosting capacity over the `:source`          #
# dimension, source `u` drawing a unit current at coordinate `u`. No admittance#
# matrix is assembled apart from the model, so the reduction and the full      #
# models describe one network.                                                 #
################################################################################

export LimitResponse, limit_responses, harmonic_sources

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

In the response problem the harmonic source of the coordinate of `nw` along
`:source` draws a unit current, `i_{u,n} = -1`, and every other source none.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
                  ) where {P<:HarmonicResponseProblem,F<:IVRFormulation}
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)
    drawing = dim_prop(dimension(nm), nw, :source, :unit)::Int

    for u in ids(nm, HarmonicSource; nw)
        constrain!(nm, :cstr_unit_spectrum, (u, :real),
                   JuMP.@build_constraint(i_unit_real[u] == (u == drawing ? -1.0 : 0.0)); nw)
        constrain!(nm, :cstr_unit_spectrum, (u, :imag),
                   JuMP.@build_constraint(i_unit_imag[u] == 0.0); nw)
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

"""
    limit_responses(data, optimizer, fundamental) -> Vector{LimitResponse}

The [`LimitResponse`](@ref) of every limit of `data`, a window over the
harmonics, see [`harmonics_only`](@ref), around the
[`FundamentalPoint`](@ref) `fundamental`, its sources in the order of
[`harmonic_sources`](@ref). `optimizer` solves the linear system of a
[`HarmonicResponseProblem`](@ref).
"""
function limit_responses(data::NetworkData, optimizer, fundamental::FundamentalPoint)
    sources = harmonic_sources(data)
    isempty(sources) && throw(ArgumentError("the data hold no harmonic source in service"))
    rd      = pose_over(data, :source, [Dict{Symbol,Any}(:unit => u) for u in sources])
    records = _LimitRecord[]
    nm      = instantiate_model(rd, HarmonicResponseProblem, HarmonicIVRFormulation;
                                ext = Dict{Symbol,Any}(:fundamental => fundamental,
                                                       :limit_records => records))
    JuMP.set_optimizer(nm.model, optimizer)
    JuMP.set_silent(nm.model)
    JuMP.optimize!(nm.model)
    status = JuMP.termination_status(nm.model)
    _solved(status) || error("the responses to the harmonic sources did not solve, termination status $status")

    dim = dimension(rd)
    return map(records) do rec
        response = Dict{Int,Vector{ComplexF64}}()
        for (n, (r, i)) in rec.xs
            c = coordinates(dim, n)
            get!(() -> zeros(ComplexF64, length(sources)), response, c.harmonic)[c.source] =
                complex(JuMP.value(r), JuMP.value(i))
        end
        LimitResponse(rec.name, rec.key, response, rec.rhs)
    end
end
