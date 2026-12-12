################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/prob/opf.jl                                                            #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

################################################################################
# Optimal power flow                                                           #
################################################################################

"""
    build_model!(nm::NetworkModel{<:OptimalPowerFlowProblem,<:IVRFormulation})

Build an optimal power flow in the current-voltage rectangular formulation.

Compare this builder with the one in `src/prob/lf.jl`: the calls are almost the
same, and the difference between a load flow and a dispatch problem lives in the
methods those calls resolve to. The voltage variables become bounded, the
reference node fixes an angle instead of a complex voltage, the `PV` magnitude
setpoint disappears in favour of magnitude limits, the generator setpoints
disappear in favour of operating limits, the edge limits appear, and the
objective stops being zero.

| stage      | what is added                                                     |
|:-----------|:------------------------------------------------------------------|
| variables  | as in a load flow, but the node voltages and the generator power are bounded |
| constraints| the angle anchor at the reference nodes, the voltage magnitude limits, Kirchhoff's current law, the physics and the limits of every edge, the behaviour of every unit |
| objective  | the total generation cost                                         |
"""
build_model!(nm::NetworkModel{P,F}) where {P<:OptimalPowerFlowProblem,F<:IVRFormulation} = _build_optimal_power_flow!(nm)
build_model!(nm::NetworkModel{P,F}) where {P<:OptimalPowerFlowProblem,F<:LPFFormulation} = _build_optimal_power_flow!(nm)

"""
    _build_optimal_power_flow!(nm)

The body both formulations share. Every call in it is a dispatch point, so the
definition of the problem says nothing about the formulation it is being built
in; swapping `IVRFormulation` for `LPFFormulation` changes which methods these
names resolve to and nothing else.
"""
function _build_optimal_power_flow!(nm::NetworkModel)
    for n in nw_ids(nm)
        variable_node_voltage(nm; nw = n)
        variable_edge(nm; nw = n)
        variable_unit(nm; nw = n)

        fnct_node_voltage_reference(nm; nw = n)
        fnct_node_voltage_limit(nm; nw = n)
        fnct_node_balance(nm; nw = n)
        fnct_edge(nm; nw = n)
        fnct_edge_limit(nm; nw = n)
        fnct_unit(nm; nw = n)
    end

    fnct_edge_coupling(nm)
    fnct_unit_coupling(nm)

    objective(nm)

    return nm
end

register_model!(OptimalPowerFlowProblem, IVRFormulation)
register_model!(OptimalPowerFlowProblem, LPFFormulation)

"""
    solve_opf(data, F, optimizer; kwargs...)

Solve an [`OptimalPowerFlowProblem`](@ref) in formulation `F`.
"""
solve_opf(data, ::Type{F}, optimizer; kwargs...) where {F<:AbstractFormulationType} =
    solve_model(data, OptimalPowerFlowProblem, F, optimizer; kwargs...)
