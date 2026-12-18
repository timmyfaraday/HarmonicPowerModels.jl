################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - line models: the π-section parameters of a branch per harmonic     #
# v0.4.0 - from v0.3.0 ScaledBranchModel: a scaled line model                 #
################################################################################

export AbstractLineModel, LumpedLine, ExactPiLine, PerLengthLine, ScaledLine
export line_parameters

################################################################################
# Line models                                                                  #
################################################################################
# A branch has one set of equations, a π-section (D4). What a line or cable is
# at a harmonic is data: its series impedance and shunt admittance at that
# order, which a line model derives once, when the case becomes a network. The
# branch equations never ask which model wrote them.

"""
    AbstractLineModel

How the π-section parameters of a branch follow from its data at harmonic order
`h`. A subtype implements [`line_parameters`](@ref).
"""
abstract type AbstractLineModel end

"""
    line_parameters(model, row, h, sequence)

The π-section of a branch at harmonic order `h` and its `sequence`, as the
per-unit totals `(r, x, g, b)`: the series resistance and reactance and the shunt
conductance and susceptance, the latter split equally over both ends. `row` is
the branch row of the case, see [`read_case`](@ref).
"""
function line_parameters end

"""
    LumpedLine()

The lumped scaling of the fundamental π-section: the resistance grows with `√h`
for the skin effect, the reactance and the susceptance with `h`, and the shunt
conductance stays that of the column `g` of the branch row, zero where it has
none. In the zero sequence the columns `r0`, `x0`, `g0` and `b0` of the branch
row take the place of `r`, `x`, `g` and `b`, and missing zero-sequence data
other than `g0` are an error (D3). A branch with `x0 = Inf` carries no
zero-sequence current.
"""
struct LumpedLine <: AbstractLineModel end

function line_parameters(::LumpedLine, row::Dict{String,Any}, h::Integer, seq::AbstractSequence)
    r, x, b = _sequence_data(row, seq)
    return (r * sqrt(h), x * h, _shunt_conductance(row, seq), b * h)
end

"""
    ExactPiLine()

The exact π-equivalent of a uniform line whose total series impedance and
shunt admittance at order `h` are those of [`LumpedLine`](@ref), with the
hyperbolic correction of the line's electrical length, see
[`_exact_pi`](@ref). It tends to [`LumpedLine`](@ref) for a short line.
"""
struct ExactPiLine <: AbstractLineModel end

function line_parameters(::ExactPiLine, row::Dict{String,Any}, h::Integer, seq::AbstractSequence)
    r, x, b = _sequence_data(row, seq)
    z, y = _exact_pi(complex(r * sqrt(h), x * h), complex(_shunt_conductance(row, seq), b * h))
    return (real(z), imag(z), real(y), imag(y))
end

"""
    PerLengthLine(zy, length, z_base; f1 = 50.0)

The exact π-equivalent of a line of `length` [m] whose series impedance `z`
[Ω/m] and shunt admittance `y` [S/m] per unit length are given by
`zy(f, sequence) -> (z, y)` at the frequency `f` [Hz]. The result is in per unit
on the impedance base `z_base` [Ω]; `f1` is the fundamental frequency [Hz]. The
LineCableModels extension provides `zy` from a cable or line geometry.
"""
struct PerLengthLine{F} <: AbstractLineModel
    zy    ::F
    length::Float64
    z_base::Float64
    f1    ::Float64

    function PerLengthLine(zy::F, length::Real, z_base::Real; f1::Real = 50.0) where F
        length > 0 || throw(ArgumentError("a line length must be positive, got $length m"))
        z_base > 0 || throw(ArgumentError("an impedance base must be positive, got $z_base Ω"))
        f1 > 0 || throw(ArgumentError("a fundamental frequency must be positive, got $f1 Hz"))
        return new{F}(zy, Float64(length), Float64(z_base), Float64(f1))
    end
end

function line_parameters(m::PerLengthLine, ::Dict{String,Any}, h::Integer, seq::AbstractSequence)
    z, y = m.zy(h * m.f1, seq)
    zp, yp = _exact_pi(z * m.length / m.z_base, y * m.length * m.z_base)
    return (real(zp), imag(zp), real(yp), imag(yp))
end

"""
    ScaledLine(line; r = 1.0, x = 1.0, g = 1.0, b = 1.0)

The π-section of the line model `line` with its series resistance and
reactance and its shunt conductance and susceptance scaled by the factors `r`,
`x`, `g` and `b` at every harmonic: a cable of uncertain parameters, or of an
uncertain length when every factor is that length's ratio. With every factor 1
it is `line`.
"""
struct ScaledLine{L<:AbstractLineModel} <: AbstractLineModel
    line::L
    r   ::Float64
    x   ::Float64
    g   ::Float64
    b   ::Float64
end

ScaledLine(line::AbstractLineModel; r::Real = 1.0, x::Real = 1.0, g::Real = 1.0, b::Real = 1.0) =
    ScaledLine(line, Float64(r), Float64(x), Float64(g), Float64(b))

function line_parameters(m::ScaledLine, row::Dict{String,Any}, h::Integer, seq::AbstractSequence)
    r, x, g, b = line_parameters(m.line, row, h, seq)
    return (m.r * r, m.x * x, m.g * g, m.b * b)
end

"""
    _exact_pi(Z, Y)

The series impedance and total shunt admittance of the π-equivalent of a
uniform line with total series impedance `Z` and total shunt admittance `Y`:

```math
Z' = Z \\frac{\\sinh(\\gamma l)}{\\gamma l}, \\qquad
Y' = Y \\frac{\\tanh(\\gamma l / 2)}{\\gamma l / 2}, \\qquad
\\gamma l = \\sqrt{Z Y}.
```
"""
function _exact_pi(Z::Complex, Y::Complex)
    gl = sqrt(Z * Y)
    abs(gl) < 1e-8 && return (Z, Y)
    return (Z * sinh(gl) / gl, Y * tanh(gl / 2) / (gl / 2))
end

"the fundamental `(r, x, b)` of a branch row in the given sequence"
_sequence_data(row::Dict{String,Any}, ::Union{PositiveSequence,NegativeSequence}) =
    (Float64(row["r"]), Float64(row["x"]), Float64(row["b"]))

function _sequence_data(row::Dict{String,Any}, ::ZeroSequence)
    missing_cols = filter(c -> !haskey(row, c), ("r0", "x0", "b0"))
    isempty(missing_cols) ||
        throw(ArgumentError("branch $(row["fbus"])-$(row["tbus"]) has no zero-sequence " *
                            "data ($(join(missing_cols, ", ")) missing) for the triplen " *
                            "harmonics: give `r0`, `x0` and `b0` in its row, or `x0 = Inf` " *
                            "for a branch that carries no zero-sequence current"))
    return (Float64(row["r0"]), Float64(row["x0"]), Float64(row["b0"]))
end

"the fundamental shunt conductance of a branch row in the given sequence, zero where the row has none"
_shunt_conductance(row::Dict{String,Any}, ::Union{PositiveSequence,NegativeSequence}) =
    Float64(get(row, "g", 0.0))
_shunt_conductance(row::Dict{String,Any}, ::ZeroSequence) = Float64(get(row, "g0", 0.0))

"whether a branch row carries no zero-sequence current"
_zero_sequence_open(row::Dict{String,Any}) = isinf(Float64(get(row, "x0", 0.0)))
