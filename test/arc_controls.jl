################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/arc_controls.jl                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
# v0.4.0 - linearized formulation cut                                          #
################################################################################

# A control that belongs to one terminal of an edge rather than to the edge, such
# as the angle of one winding of a transformer. This file adds an edge with one
# angle per terminal from outside the package, as an extension would, and checks
# that a variable can be keyed by an arc and that a preventive redispatch holds
# each of them.

"""
A two-terminal edge whose terminals each shift the angle by a variable of their
own, `shift[a]`, held between `-limit` and `limit`. Its physics are kept to what
a build needs: the current that enters one terminal leaves the other.
"""
Base.@kwdef struct ArcShifter <: AbstractEdge
    id       ::Int
    name     ::String           = ""
    terminals::Vector{Int}
    x        ::Float64
    limit    ::Float64          = 0.15
    status   ::Bool             = true
    ext      ::Dict{Symbol,Any} = Dict{Symbol,Any}()
end

register_edge_type!(ArcShifter)

function _HPM.variable_edge(nm::NetworkModel{P,F}, ::Type{ArcShifter};
                            nw::Int = nw_id_default(nm)
                           ) where {P<:AbstractProblemType,F<:IVRFormulation}
    variable_container!(nm, :shift; nw, idtype = Arc)

    for e in ids(nm, ArcShifter; nw), a in edge_arcs(nm, e; nw)
        sh = edge(nm, e; nw)::ArcShifter
        variable!(nm, :shift, a; nw,
                  start = 0.0, lower = -sh.limit, upper = sh.limit)
    end

    return nothing
end

function _HPM.fnct_edge(nm::NetworkModel{P,F}, ::Type{ArcShifter};
                              nw::Int = nw_id_default(nm)
                             ) where {P<:AbstractProblemType,F<:IVRFormulation}
    i_real, i_imag = _HPM.var(nm, :i_term_real; nw), _HPM.var(nm, :i_term_imag; nw)

    for e in ids(nm, ArcShifter; nw)
        a_fr, a_to = edge_arcs(nm, e; nw)
        JuMP.@constraint(nm.model, i_real[a_fr] + i_real[a_to] == 0)
        JuMP.@constraint(nm.model, i_imag[a_fr] + i_imag[a_to] == 0)
    end

    return nothing
end

"""
A tight corridor `1–3` in parallel with a path `1–2–3` through an `ArcShifter`.
Edge 3 is out of service at the network indices in `out`.
"""
function arc_network(; dim::Dimension = Dimension(), out = ())
    status = isempty(out) ? true : nw_vector(dim, (n, c) -> n ∉ out)

    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2), 3 => Node(; id = 3))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 3], r = 0.0, x = 0.1, s_max = 0.5),
        2 => ArcShifter(; id = 2, terminals = [1, 2], x = 0.1),
        3 => Branch(; id = 3, terminals = [2, 3], r = 0.0, x = 0.1, status = status))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 1.0, c = [0.0, 10.0]),
        2 => Generator(; id = 2, node = 3, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 3, p_set = 1.0, q_set = 0.0))

    return NetworkData(Network(I, E, U; dim); name = "arcs", s_base_mva = 100.0)
end

@testset "controls that belong to a terminal" begin

    @testset "a variable can be keyed by an arc" begin
        nm = instantiate_model(arc_network(), OptimalPowerFlowProblem, IVRFormulation)
        a  = Arc(2, 1, 1)

        # the containers a component declares keep the type of their identifiers
        @test keytype(_HPM.var(nm, :shift; nw = 1)) === Arc
        @test keytype(_HPM.var(nm, :p_gen; nw = 1)) === Int
        @test isempty(variable_container!(nm, :nothing_here; nw = 1, idtype = Arc))
        @test keytype(variable_container!(nm, :nothing_here; nw = 1, idtype = Arc)) === Arc

        # created on first sight, returned and brought up to date on second
        v = variable!(nm, :probe, a; nw = 1, lower = 0.0, upper = 1.0)
        @test keytype(_HPM.var(nm, :probe; nw = 1)) === Arc
        @test variable!(nm, :probe, a; nw = 1, lower = 0.0, upper = 2.0) === v
        @test JuMP.upper_bound(v) == 2.0
        @test variable!(nm, :probe, Arc(2, 2, 2); nw = 1) !== v
    end
end
