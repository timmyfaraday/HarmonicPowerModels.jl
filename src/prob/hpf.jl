################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic power flow on the load flow builder                    #
################################################################################

export solve_hpf

################################################################################
# Harmonic power flow                                                          #
################################################################################

# A HarmonicPowerFlowProblem is a LoadFlowProblem, so the load flow builder of
# src/prob/lf.jl builds it unchanged: the fundamental is a load flow, and at a
# harmonic the generators are out of service, their subtransient shunts and the
# harmonic sources in service, and a clean bus is a reference node at zero
# volt, all of which is data. The spectrum of the sources is the only equation
# of its own, see `fnct_unit_coupling(nm, HarmonicSource)`.
register_model!(HarmonicPowerFlowProblem, HarmonicIVRFormulation)

"""
    solve_hpf(data, optimizer; kwargs...)

Solve a [`HarmonicPowerFlowProblem`](@ref) in the
[`HarmonicIVRFormulation`](@ref). `data` is a [`NetworkData`](@ref) over the
`:harmonic` dimension, e.g., from [`harmonic_data`](@ref). Keyword arguments go
to [`solve_model`](@ref).
"""
solve_hpf(data::NetworkData, optimizer; kwargs...) =
    solve_model(data, HarmonicPowerFlowProblem, HarmonicIVRFormulation, optimizer; kwargs...)
