################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic optimal power flow on the optimal power flow builder   #
# v0.4.0 - the voltage-dependent magnetising current                           #
################################################################################

export AbstractHarmonicObjective, GenerationCost, VoltageDistortion
export solve_hopf

################################################################################
# Harmonic optimal power flow — objectives                                     #
################################################################################

"""
    AbstractHarmonicObjective

What a [`HarmonicOptimalPowerFlowProblem`](@ref) minimizes, given to
[`solve_hopf`](@ref) as `objective`.
"""
abstract type AbstractHarmonicObjective end

"""
    GenerationCost()

The total generation cost at the fundamental, as in an
[`OptimalPowerFlowProblem`](@ref).
"""
struct GenerationCost <: AbstractHarmonicObjective end

"""
    VoltageDistortion(nodes)

The sum of the squared harmonic voltages of `nodes`, i.e., their voltage
distortion, over every index that is not the fundamental,

```math
\\sum_{i \\in \\text{nodes}} \\sum_{n \\neq n_{1}} |v_{i,n}|^{2}.
```
"""
struct VoltageDistortion <: AbstractHarmonicObjective
    nodes::Vector{Int}
end

"the objective a harmonic optimal power flow was given, the generation cost by default"
harmonic_objective(nm::NetworkModel)::AbstractHarmonicObjective =
    get(nm.ext, :objective, GenerationCost())

"""
    objective(nm::NetworkModel{<:HarmonicOptimalPowerFlowProblem})

Minimize the [`AbstractHarmonicObjective`](@ref) the model was given.
"""
objective(nm::NetworkModel{P,F}) where {P<:HarmonicOptimalPowerFlowProblem,F} =
    objective!(nm, harmonic_objective(nm))

"set the objective `obj` on `nm`"
function objective! end

objective!(nm::NetworkModel, ::GenerationCost) = objective_generation_cost(nm)

function objective!(nm::NetworkModel, obj::VoltageDistortion)
    distortion = sum((v for n in nw_ids(nm) if !is_fundamental(nm, n)
                        for i in obj.nodes for v in (_voltage_sq(nm, i, n),) if v !== nothing); init = 0.0)

    return JuMP.@objective(nm.model, Min, distortion)
end

################################################################################
# Harmonic optimal power flow — builder                                        #
################################################################################

"""
    build_model!(nm::NetworkModel{<:HarmonicOptimalPowerFlowProblem,<:IVRFormulation})

Build a harmonic optimal power flow: the optimal power flow of
`src/prob/opf.jl` over every index of the `:harmonic` dimension, whose
harmonic behaviour is data, plus the limits over the harmonics, see
[`fnct_limit`](@ref), the voltage-dependent magnetising current of the
transformer cores where the data asks for it, see [`fnct_excitation`](@ref),
and the objective given to [`solve_hopf`](@ref).
"""
function build_model!(nm::NetworkModel{P,F}) where {P<:HarmonicOptimalPowerFlowProblem,F<:IVRFormulation}
    _build_optimal_power_flow!(nm)
    fnct_limit(nm)
    fnct_excitation(nm)

    return nm
end

register_model!(HarmonicOptimalPowerFlowProblem, HarmonicIVRFormulation)

"""
    solve_hopf(data, optimizer; objective = GenerationCost(), kwargs...)

Solve a [`HarmonicOptimalPowerFlowProblem`](@ref) in the
[`HarmonicIVRFormulation`](@ref), minimizing `objective`, an
[`AbstractHarmonicObjective`](@ref). Other keyword arguments go to
[`solve_model`](@ref). Every network index of the result holds its order under
`"h"`.
"""
solve_hopf(data::NetworkData, optimizer;
           objective::AbstractHarmonicObjective = GenerationCost(), kwargs...) =
    solve_model(data, HarmonicOptimalPowerFlowProblem, HarmonicIVRFormulation, optimizer;
                ext = Dict{Symbol,Any}(:objective => objective),
                solution_processors = [_harmonic_orders!], kwargs...)
