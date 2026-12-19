################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 src/robust/network_model.jl and sampling.jl: the box of #
#          uncertain parameters, the uncertain lines as line models of a       #
#          parameter point (D4), the data at a point, the background points    #
################################################################################
#                                                                              #
# The robust hosting capacity holds at every point of a box of uncertain       #
# parameters. A point changes the π-sections of some branches, so the network  #
# at a point is the data with those branches written by their line models at   #
# that point, see [`AbstractLineModel`](@ref): nothing else of the network     #
# knows of the box.                                                            #
################################################################################

export ParameterBox, latent, nominal_point, nominal_latent, background_points
export UncertainLines, data_at, register_lines

################################################################################
# The box                                                                      #
################################################################################

"""
    ParameterBox(entries...)

Box of uncertain parameters. Each entry is `name => (nominal, lower, upper)` or
`name => (nominal, lower, upper, scale)`, with `lower ≤ nominal ≤ upper` and
`scale` either `:linear` (the default) or `:log`, affine in `log(value)`, for a
parameter spanning orders of magnitude, e.g., the earth resistivity. The latent
coordinates `ξ ∈ [-1, 1]^d` map onto the box through [`latent`](@ref).
"""
struct ParameterBox
    names  ::Vector{Symbol}
    nominal::Vector{Float64}
    lower  ::Vector{Float64}
    upper  ::Vector{Float64}
    scale  ::Vector{Symbol}

    function ParameterBox(names, nominal, lower, upper, scale)
        allunique(names) || throw(ArgumentError("parameter names must be unique: $names"))
        for (n, x, lo, hi, sc) in zip(names, nominal, lower, upper, scale)
            all(isfinite, (x, lo, hi)) ||
                throw(DomainError((lo, x, hi), "$n: the bounds must be finite"))
            lo <= x <= hi ||
                throw(DomainError((lo, x, hi), "$n: need lower ≤ nominal ≤ upper"))
            sc in (:linear, :log) ||
                throw(ArgumentError("$n: the scale must be :linear or :log, got :$sc"))
            sc === :log && lo <= 0.0 &&
                throw(DomainError(lo, "$n: a :log scale needs a positive lower bound"))
        end
        return new(collect(Symbol, names), collect(Float64, nominal), collect(Float64, lower),
                   collect(Float64, upper), collect(Symbol, scale))
    end
end

function ParameterBox(entries::Pair{Symbol}...)
    vals = last.(entries)
    return ParameterBox(first.(entries), getindex.(vals, 1), getindex.(vals, 2), getindex.(vals, 3),
                        [length(v) >= 4 ? v[4] : :linear for v in vals])
end

"the number of parameters of a box"
Base.length(box::ParameterBox) = length(box.names)

"the values `vals` of the parameters of `box` as a named tuple"
_named(box::ParameterBox, vals) = NamedTuple{Tuple(box.names)}(Tuple(vals))

"the nominal point of `box` as a named tuple"
nominal_point(box::ParameterBox) = _named(box, box.nominal)

"""
    latent(box, ξ) -> NamedTuple

The point of `box` at the latent coordinates `ξ ∈ [-1, 1]^d`: affine on a
`:linear` scale, affine in `log` on a `:log` scale, and exact at both bounds,
so a vertex evaluates the bounds of the box themselves.
"""
function latent(box::ParameterBox, ξ)
    length(ξ) == length(box) ||
        throw(DimensionMismatch("ξ has length $(length(ξ)), the box has $(length(box))"))
    vals = map(1:length(box)) do i
        lo, hi = box.lower[i], box.upper[i]
        box.scale[i] === :linear ? ((1 - ξ[i]) * lo + (1 + ξ[i]) * hi) / 2 :
                                   exp(((1 - ξ[i]) * log(lo) + (1 + ξ[i]) * log(hi)) / 2)
    end
    return _named(box, vals)
end

"""
    nominal_latent(box) -> Vector{Float64}

The latent coordinates of the nominal point of `box`, the inverse of
[`latent`](@ref) there: zero where the nominal value is the middle of its
interval, on the scale of the parameter, and zero for a parameter whose
interval is a single value.
"""
function nominal_latent(box::ParameterBox)
    return map(1:length(box)) do i
        lo, hi, x = box.lower[i], box.upper[i], box.nominal[i]
        hi == lo && return 0.0
        box.scale[i] === :linear ? (2x - lo - hi) / (hi - lo) :
                                   (2log(x) - log(lo) - log(hi)) / (log(hi) - log(lo))
    end
end

"""
    background_points(box, n; seed = 1) -> Vector{Vector{Float64}}

`n` latent points spread evenly over `[-1, 1]^d`: the additive recurrence of the
generalised golden ratio (Roberts, 2018), a low-discrepancy sequence in any
dimension, shifted by one uniform draw from `seed` modulo 1, so different seeds
give independent sets, e.g., for [`posterior_check`](@ref).
"""
function background_points(box::ParameterBox, n::Int; seed::Integer = 1)
    d = length(box)
    φ = 2.0
    for _ in 1:64                                # φ^(d+1) = φ + 1
        φ = (1 + φ)^(1 / (d + 1))
    end
    α = [mod(φ^-i, 1.0) for i in 1:d]
    s = rand(Random.MersenneTwister(seed), d)

    return [2 .* mod.(s .+ k .* α, 1.0) .- 1 for k in 1:n]
end

################################################################################
# The uncertain lines                                                          #
################################################################################

"""
    UncertainLines(box, lines)

The branches a [`ParameterBox`](@ref) changes: at the point `p` of `box`, a
named tuple, `lines(p)` gives the line model of every uncertain branch, a
`Dict` from branch id to [`AbstractLineModel`](@ref). E.g., a class of cables
with uncertain resistance and capacitance factors,

```julia
UncertainLines(ParameterBox(:kR => (1.0, 0.9, 1.2), :kC => (1.0, 0.95, 1.05)),
               p -> Dict(e => ScaledLine(LumpedLine(); r = p.kR, b = p.kC) for e in cables))
```

or a cable of [`PerLengthLine`](@ref) whose per-length data and length follow
`p`, e.g., from the LineCableModels extension.

The robust method evaluates points in parallel, so `lines` and its models must
allow calls from several threads at once, as those of the extension do.
"""
struct UncertainLines{F}
    box  ::ParameterBox
    lines::F
end

"""
    register_lines(dir, case, rows, names; f1 = 50.0, formulation) -> UncertainLines

The [`UncertainLines`](@ref) of the branches `rows` of `case`, computed by
LineCableModels from the line and cable register in the folder `dir`, over the
box of the coordinates `names`. Needs `using LineCableModels`, which loads the
extension.

Each row is a `Dict` with the `branch` id, its route length `length_m` [m], the
product `line`, a file of `dir/specs`, and its `formation`, a file of
`dir/formations`. Every branch is a [`PerLengthLine`](@ref) on the impedance
base of its from bus, at the fundamental frequency `f1` [Hz]. A coordinate is
named `<input>_<FAMILY>`, e.g., `R20_U33`, an input of the family file
`dir/families/<FAMILY>.toml`, its nominal value and interval those of the file.
Branches of the same product in the same formation share one circuit and its
table of LineCableModels solves. `formulation` defaults to LineCableModels'
`CoaxialFormulation(transposition = true)`, i.e., ideally transposed circuits.

The register holds screened single-core cables in touching trefoil, of a fixed
construction (family `TOM`) or of a catalogue (family `U33`), and aluminium
conductors steel reinforced (family `ACSR`) on a tower under a steel earth
wire (family `O132`), in a homogeneous earth (family `EARTH`), see
`examples/rhhc/data/register`.
"""
function register_lines end

"""
    data_at(data, uncertain, ξ)

`data` with the branches of `uncertain`, see [`UncertainLines`](@ref), written
by their line models at the latent point `ξ` at every harmonic of `data`. The
rest of the network is shared with `data`, not copied.
"""
function data_at(data::NetworkData, uncertain::UncertainLines, ξ)
    net   = network(data)
    rows  = data.ext[:case]["branch"]
    dim   = dimension(data)
    edges = copy(net.edge)
    for (e, model) in uncertain.lines(latent(uncertain.box, ξ))
        br = get(net.edge, e, nothing)
        br isa Branch ||
            throw(ArgumentError("edge $e is not a branch of the data, only a branch has a line model"))
        r, x, g, b = _line_pi(dim, rows[e], model)
        edges[e] = Branch(br.id, br.name, br.terminals, r, x, g, b, br.s_max, br.v_angl_min,
                          br.v_angl_max, br.l_km, br.status, br.ext)
    end
    # the statuses, and so the topology, do not depend on the parameters
    at = Network(net.dim, net.node, edges, net.unit, net.switchable, net.status, net.topology,
                 net.fixed, net.last, net.ext)

    return NetworkData(data.name, data.s_base_mva, at, data.ext)
end
