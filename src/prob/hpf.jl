################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic power flow on the load flow builder                    #
# v0.4.0 - the voltage-dependent magnetising current                           #
################################################################################

export solve_hpf

################################################################################
# Harmonic power flow                                                          #
################################################################################

"""
    build_model!(nm::NetworkModel{<:HarmonicPowerFlowProblem,<:IVRFormulation})

Build a harmonic power flow: the load flow of `src/prob/lf.jl` over every index
of the `:harmonic` dimension, and the voltage-dependent magnetising current of
the transformer cores where the data asks for it, see
[`fnct_excitation`](@ref). At a harmonic the generators are out of service,
their subtransient shunts and the harmonic sources in service, and a clean bus
is a reference node at zero volt, all of which is data. The spectrum of the
sources is their only equation, see `fnct_unit_coupling(nm, HarmonicSource)`.
"""
function build_model!(nm::NetworkModel{P,F}) where {P<:HarmonicPowerFlowProblem,F<:IVRFormulation}
    _build_load_flow!(nm)
    fnct_excitation(nm)

    return nm
end

register_model!(HarmonicPowerFlowProblem, HarmonicIVRFormulation)

"""
    solve_hpf(data, optimizer; kwargs...)

Solve a [`HarmonicPowerFlowProblem`](@ref) in the
[`HarmonicIVRFormulation`](@ref). `data` is a [`NetworkData`](@ref) over the
`:harmonic` dimension, e.g., from [`harmonic_data`](@ref). Keyword arguments go
to [`solve_model`](@ref). Every network index of the result holds its order
under `"h"`.
"""
solve_hpf(data::NetworkData, optimizer; kwargs...) =
    solve_model(data, HarmonicPowerFlowProblem, HarmonicIVRFormulation, optimizer;
                solution_processors = [_harmonic_orders!], kwargs...)
