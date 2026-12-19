################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/rd.jl                                                                 #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - the test networks of test/rd.jl, kept when the redispatch was cut   #
################################################################################


"a two-node radial network whose single branch cannot carry the market dispatch"
function radial_network(; dim::Dimension = Dimension(), rate::Float64 = 0.5,
                          pd = 1.0, pg_market = 1.0,
                          extra::Dict{Int,AbstractUnit} = Dict{Int,AbstractUnit}())
    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 2], r = 0.0, x = 0.1, s_max = rate))
    U = Dict{Int,AbstractUnit}(
        # the cheap generator the market ran up, far from the load
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = pg_market, c = [0.0, 10.0]),
        # the expensive one behind the constraint
        2 => Generator(; id = 2, node = 2, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 2, p_set = pd, q_set = 0.0))
    merge!(U, extra)

    return NetworkData(Network(I, E, U; dim); name = "radial", s_base_mva = 100.0)
end

"""
A three-node meshed network: a tight direct corridor `1–3` in parallel with a
path `1–2–3` carrying a phase shifter, which can steer flow off the corridor at
no cost. Edge 3 is what a contingency takes out. With `star`, the phase shifter has
a third winding that ends on a node of its own, so it is the same device with an
extra terminal. `tap` is what else the shifter is given, a way to make it step.
"""
function meshed_network(; dim::Dimension = Dimension(), rate::Float64 = 0.5,
                          shift::Bool = true, out = (), star::Bool = false, tap = (;))
    ps_limit = shift ? 0.3 : 0.0
    status   = isempty(out) ? true : nw_vector(dim, (n, c) -> n ∉ out)

    I = Dict{Int,AbstractNode}(1 => Node(; id = 1, type = REF, v_magn_set = 1.0),
                               2 => Node(; id = 2), 3 => Node(; id = 3))
    shifter = star ?
        Transformer(; id = 2, terminals = [1, 2, 4], r = 0.0, x = [0.05, 0.05, 0.1],
                    pst = [true, false, false],
                    t_angl_min = [-ps_limit, 0.0, 0.0], t_angl_max = [ps_limit, 0.0, 0.0], tap...) :
        Transformer(; id = 2, terminals = [1, 2], r = 0.0, x = 0.1, pst = true,
                    t_angl_min = -ps_limit, t_angl_max = ps_limit, tap...)
    star && (I[4] = Node(; id = 4))
    E = Dict{Int,AbstractEdge}(
        1 => Branch(; id = 1, terminals = [1, 3], r = 0.0, x = 0.1, s_max = rate),
        2 => shifter,
        3 => Branch(; id = 3, terminals = [2, 3], r = 0.0, x = 0.1, status = status))
    U = Dict{Int,AbstractUnit}(
        1 => Generator(; id = 1, node = 1, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 1.0, c = [0.0, 10.0]),
        2 => Generator(; id = 2, node = 3, p_max = 5.0, q_min = -5.0, q_max = 5.0,
                       p_set = 0.0, c = [0.0, 100.0]),
        3 => FixedLoad(; id = 3, node = 3, p_set = 1.0, q_set = 0.0))

    return NetworkData(Network(I, E, U; dim); name = "meshed", s_base_mva = 100.0)
end
