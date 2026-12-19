################################################################################
# HarmonicPowerModelsLineCableModelsExt                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the entry point gives the uncertain lines of HarmonicPowerModels:   #
#          a `PerLengthLine` per branch at every parameter point (D4)          #
################################################################################

"""
    UncertainLines(branches, formulation, box; f1 = 50.0)

The uncertain lines of HPM whose per-unit-length data LCM computes. Each branch
record has `problem(p, f)`, which returns an LCM problem at the point `p` of
`box` and the frequency `f` \\[Hz\\], `len` \\[m\\] as a number or a function of
`p`, and `zbase` \\[Ω\\]. The optional `coordinates` tuple names the box
coordinates read by `problem`, every coordinate by default. Branches whose
problem functions are identical (`===`) share one `Circuit` and its table of
sequences.

At every point each branch is a `PerLengthLine`: LCM receives the formulation
unchanged, the circuit supplies the sequence impedance per unit length
\\[Ω/m\\] and shunt admittance \\[S/m\\] at `h f1`, and HPM forms the exact
π-section in per unit. `f1` is the fundamental frequency \\[Hz\\].
"""
function UncertainLines(branches::AbstractDict{Int,<:NamedTuple},
                        formulation::AbstractFormulation, box::ParameterBox; f1::Real = 50.0)
    circuits = IdDict{Function,Circuit}()
    for br in values(branches)
        coordinates = get(br, :coordinates, keys(nominal_point(box)))
        haskey(circuits, br.problem) ||
            (circuits[br.problem] = Circuit(br.problem, formulation, box, coordinates))
        validate(coordinates, circuits[br.problem])
    end

    lines(p) = Dict(b => PerLengthLine((f, s) -> circuits[br.problem](p, f, s),
                                       br.len isa Function ? br.len(p) : br.len, br.zbase; f1)
                    for (b, br) in branches)

    return UncertainLines(box, lines)
end
