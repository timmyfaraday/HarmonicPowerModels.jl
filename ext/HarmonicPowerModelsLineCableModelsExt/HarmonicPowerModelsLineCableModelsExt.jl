"""
    HarmonicPowerModelsLineCableModelsExt

Serve impedance per unit length from LCM \\[Ω/m\\] and shunt admittance \\[S/m\\] to HPM's
line models, see `PerLengthLine`, through the generalized Fortescue transformation.
"""
module HarmonicPowerModelsLineCableModelsExt

import HarmonicPowerModels: UncertainLines, PerLengthLine, ParameterBox, nominal_point, latent,
                            AbstractSequence, ZeroSequence, PositiveSequence, NegativeSequence
import LineCableModels: compute, validate, AbstractFormulation

include("sequence.jl")
include("circuit.jl")
include("entry.jl")

public Circuit, Fortescue

end
