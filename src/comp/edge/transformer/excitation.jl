################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the magnetising current of a transformer core, fixed by default     #
#          and voltage dependent as an option, replacing util/xfmr_magn.jl     #
# v0.4.0 - refused as voltage dependent in a hosting capacity problem          #
################################################################################

export BHCurve, TransformerExcitation
export AbstractMagnetising, FixedMagnetising, VoltageDependentMagnetising
export magnetising_current, fnct_excitation

################################################################################
# Excitation — data                                                            #
################################################################################

"""
    BHCurve(b, h)

The magnetisation curve of a core material: the field intensity `h` [A/m] that
gives the flux density `b` [T], between the points as a monotone cubic Hermite
interpolation (Fritsch and Carlson), beyond them linear. The points must hold
both signs, e.g., `b = vcat(-reverse(b⁺), 0.0, b⁺)`, since a curve is not
assumed to be odd.

A `BHCurve` is plain Julia, so the derivatives a solver asks of the
voltage-dependent magnetising current pass through it.
"""
struct BHCurve
    b::Vector{Float64}
    h::Vector{Float64}
    m::Vector{Float64}

    function BHCurve(b::AbstractVector{<:Real}, h::AbstractVector{<:Real})
        length(b) == length(h) >= 2 ||
            throw(ArgumentError("a B-H curve needs as many flux densities as field intensities, and two at least"))
        p = sortperm(b)
        b, h = Float64.(b[p]), Float64.(h[p])
        all(diff(b) .> 0) || throw(ArgumentError("the flux densities of a B-H curve must be distinct"))
        all(diff(h) .>= 0) || throw(ArgumentError("the field intensity of a B-H curve must not decrease"))

        d = diff(h) ./ diff(b)
        m = similar(b)
        m[1], m[end] = d[1], d[end]
        for k in 2:length(b) - 1
            m[k] = d[k - 1] * d[k] <= 0 ? 0.0 : 2 / (1 / d[k - 1] + 1 / d[k])
        end
        return new(b, h, m)
    end
end

"the field intensity of flux density `x` on curve `c`"
function (c::BHCurve)(x)
    b, h, m = c.b, c.h, c.m
    x <= b[1]   && return h[1]   + m[1]   * (x - b[1])
    x >= b[end] && return h[end] + m[end] * (x - b[end])

    k  = searchsortedlast(b, x)
    Δ  = b[k + 1] - b[k]
    t  = (x - b[k]) / Δ
    t2 = t * t
    t3 = t2 * t
    return (2t3 - 3t2 + 1) * h[k] + (t3 - 2t2 + t) * Δ * m[k] +
           (-2t3 + 3t2) * h[k + 1] + (t3 - t2) * Δ * m[k + 1]
end

"""
    TransformerExcitation(; transformer, bh, l_core, a_core, n_turns)

The core of `transformer`, the identifier of a [`Transformer`](@ref) in the
data, i.e., `nbr + k` for row `k` of `xfmr` in a case with `nbr` branch rows.

# Fields
- `transformer`: the transformer.
- `bh`: the magnetisation curve of the core, a [`BHCurve`](@ref) or any
  function of the flux density [T] that gives the field intensity [A/m].
- `l_core`: the mean magnetic path length [m].
- `a_core`: the cross section [m²].
- `n_turns`: the number of turns of winding 1, whose node sets the voltage
  base.

How the core enters a problem is the [`AbstractMagnetising`](@ref) given to
[`harmonic_data`](@ref).
"""
Base.@kwdef struct TransformerExcitation{B}
    transformer::Int
    bh         ::B
    l_core     ::Float64
    a_core     ::Float64
    n_turns    ::Int

    function TransformerExcitation{B}(transformer, bh, l_core, a_core, n_turns) where {B}
        l_core > 0 && a_core > 0 && n_turns > 0 ||
            throw(ArgumentError("the core of transformer $transformer needs a positive length, cross section and number of turns"))
        return new{B}(transformer, bh, l_core, a_core, n_turns)
    end
end

TransformerExcitation(transformer, bh::B, l_core, a_core, n_turns) where {B} =
    TransformerExcitation{B}(transformer, bh, l_core, a_core, n_turns)

"""
    AbstractMagnetising

How the core of a transformer with a [`TransformerExcitation`](@ref) draws its
magnetising current: [`FixedMagnetising`](@ref), the default, or
[`VoltageDependentMagnetising`](@ref). The core loss conductance `gsh` of the
case holds in both.
"""
abstract type AbstractMagnetising end

"""
    FixedMagnetising(; f_hz = 50.0)

The magnetising current as a fixed admittance at the star point of the
transformer: the susceptance `b₁` that draws, at the fundamental and one per
unit, the fundamental magnetising current of the core, see
[`magnetising_current`](@ref), and `b₁ / h` at harmonic `h`. A transformer
without an excitation takes `b₁` from the column `bsh` of its `xfmr` row, zero
where there is none. `f_hz` is the fundamental frequency.
"""
Base.@kwdef struct FixedMagnetising <: AbstractMagnetising
    f_hz::Float64 = 50.0
end

"""
    VoltageDependentMagnetising(h_exc; f_hz = 50.0)

The magnetising current at every harmonic as the nonlinear function of the
star-point voltages at the excitation orders `h_exc` that
[`magnetising_current`](@ref) gives, written by [`fnct_excitation`](@ref). It
replaces the fixed susceptance of the core, its loss conductance stays.
`h_exc` holds the fundamental and no triplen order, since the excitation of a
core is its positive and negative sequence voltage. `f_hz` is the fundamental
frequency.
"""
struct VoltageDependentMagnetising <: AbstractMagnetising
    h_exc::Vector{Int}
    f_hz ::Float64

    function VoltageDependentMagnetising(h_exc::AbstractVector{<:Integer}; f_hz::Real = 50.0)
        1 in h_exc || throw(ArgumentError("the excitation orders must hold the fundamental, got $h_exc"))
        any(h -> mod(h, 3) == 0, h_exc) &&
            throw(ArgumentError("the excitation orders must not be triplen, got $h_exc"))
        return new(sort!(unique(Int.(h_exc))), Float64(f_hz))
    end
end

################################################################################
# Excitation — the magnetising current                                         #
################################################################################

"""
    magnetising_current(exc, v_base_kv, s_base_mva, h_exc, e, h_out; f_hz = 50.0)

The magnetising current [pu] the core `exc` draws at the orders `h_out`, as a
vector of complex numbers, when its winding 1 sees the voltages `e` [pu] at the
orders `h_exc`, given as `[real(e₁), imag(e₁), real(e₂), …]`. `v_base_kv` is
the line voltage base of the node of winding 1, `s_base_mva` the power base.

A phasor `x` stands for `√2 (re x sin ωt + im x cos ωt)`. Over one period of
the fundamental the flux density, the field intensity and the current are

```math
B(t) = \\frac{1}{A N} \\int E(t) \\, \\mathrm{d}t, \\qquad
H(t) = f^{\\text{BH}}(B(t)), \\qquad
i(t) = \\frac{l}{N} H(t),
```

with `E` the phase voltage, and the current at order `h` is the Fourier
coefficient of `i` there, in the phase base current. The bases are those of the
node of winding 1, so the voltage that turns the core is the voltage of the
network. v0.3.0 took the base voltage of the core from its own data instead,
e.g., 150 kV for a transformer on a 155 kV bus. The flux lags the voltage,
so the fundamental current of a core at one per unit is inductive. v0.3.0 took
`B = -∫E/(A N)`, which gives every harmonic of the current the opposite sign.
"""
function magnetising_current(exc::TransformerExcitation, v_base_kv::Real, s_base_mva::Real,
                             h_exc::AbstractVector{<:Integer}, e::AbstractVector,
                             h_out::AbstractVector{<:Integer}; f_hz::Real = 50.0)
    v_ph   = v_base_kv * 1e3 / sqrt(3)
    i_base = s_base_mva * 1e6 / (sqrt(3) * v_base_kv * 1e3)
    ω      = 2pi * f_hz
    K      = _samples(h_exc, h_out)
    T      = eltype(e)

    s = zeros(T, length(h_out))
    c = zeros(T, length(h_out))
    for k in 0:K - 1
        θ = 2pi * k / K                                         # ω t over one period
        b = zero(T)
        for (j, h) in enumerate(h_exc)
            # ∫ √2 (er sin hθ + ei cos hθ) dt = √2 (ei sin hθ - er cos hθ) / (h ω)
            b += sqrt(2) * v_ph * (e[2j] * sin(h * θ) - e[2j - 1] * cos(h * θ)) / (h * ω)
        end
        i = exc.l_core / exc.n_turns * exc.bh(b / (exc.a_core * exc.n_turns))
        for (j, h) in enumerate(h_out)
            s[j] += i * sin(h * θ)
            c[j] += i * cos(h * θ)
        end
    end

    return [complex(sqrt(2) * s[j] / K, sqrt(2) * c[j] / K) / i_base for j in eachindex(h_out)]
end

"""
    _samples(h_exc, h_out)

The number of samples over one period, at least 2048 and a hundred per period
of the highest order. It does not depend on which orders are asked for alone,
so that the current at one order is the same whatever others are asked with it.
"""
_samples(h_exc, h_out) = max(2048, 100 * maximum(vcat(h_exc, h_out)))

"the fundamental magnetising susceptance of `exc` at one per unit [pu]"
function _magnetising_susceptance(exc::TransformerExcitation, v_base_kv::Real, s_base_mva::Real,
                                  f_hz::Real)
    i1 = only(magnetising_current(exc, v_base_kv, s_base_mva, [1], [1.0, 0.0], [1]; f_hz))
    return imag(i1)
end

################################################################################
# Excitation — constraints                                                     #
################################################################################

"the excitations of a data set, those of a voltage-dependent magnetising model only"
excitations(data::NetworkData)::Vector{TransformerExcitation} =
    get(data.ext, :excitations, TransformerExcitation[])

"the magnetising model of a data set"
magnetising(data::NetworkData)::AbstractMagnetising = get(data.ext, :magnetising, FixedMagnetising())

"""
    fnct_excitation(nm)

Write the magnetising current of every core under a
[`VoltageDependentMagnetising`](@ref) model, once for every index `n₁` of the
fundamental over its harmonics, and nothing under a fixed one, whose current is
an admittance of the transformer.

The current `i^{\\text{m}}_{n}` of a core at index `n` is a variable pair
`:i_mgnt_real`, `:i_mgnt_imag`, held to [`magnetising_current`](@ref) of the
star-point voltages at the excitation orders, turned to the frame of the node
of winding 1, `e = T v^{\\text{s}}`. Where the transformer is in service, the
star point draws `\\overline{T} i^{\\text{m}}`. At a triplen order its
zero-sequence equivalent takes it: the star point of the twin transformer, or,
for a twin shunt, the node of the earthed winding draws the share
`κ_h i^{\\text{m}}` the delta windings do not keep. Where neither exists the
current circulates in the delta windings and does not reach the network.

A hosting capacity problem takes the fundamental as data, and refuses the
voltage-dependent model.
"""
fnct_excitation(nm::NetworkModel) = fnct_excitation(nm, magnetising(nm.data))

fnct_excitation(::NetworkModel, ::FixedMagnetising) = nothing

fnct_excitation(::NetworkModel{P,F}, ::VoltageDependentMagnetising
               ) where {P<:AbstractHostingCapacityProblem,F<:IVRFormulation} =
    throw(ArgumentError("a hosting capacity problem takes the fundamental as data and cannot hold " *
                        "a voltage-dependent magnetising current, use `FixedMagnetising()`"))

function fnct_excitation(nm::NetworkModel{P,F}, model::VoltageDependentMagnetising
                        ) where {P<:AbstractProblemType,F<:IVRFormulation}
    net = network(nm)
    for n1 in nw_ids(nm)
        fundamental_id(nm, n1) == n1 || continue
        ns     = harmonic_ids(nm, n1)
        orders = Dict(harmonic_order(nm, n) => n for n in ns)
        all(h -> haskey(orders, h), model.h_exc) ||
            throw(ArgumentError("the excitation orders $(model.h_exc) are not all harmonics of the data"))

        for exc in excitations(nm.data)
            _excitation!(nm, net, exc, model, ns, orders)
        end
    end

    return nothing
end

"the ratio of winding 1 of transformer `e` at index `n`, as a complex number"
_ratio(tf::Transformer) = tf.t_magn[1] * cis(tf.t_angl[1])

"write the magnetising current of core `exc` over the indices `ns`"
function _excitation!(nm::NetworkModel, net::Network, exc::TransformerExcitation,
                      model::VoltageDependentMagnetising, ns, orders)
    e   = exc.transformer
    dim = dimension(nm)
    tf1 = edge(nm, e; nw = orders[1])::Transformer
    vkv = node(nm, tf1.terminals[1]; nw = orders[1]).v_base_kv

    # the excitation, in the frame of the node of winding 1
    x = Any[]
    for h in model.h_exc
        n = orders[h]
        is_active(dim, net.edge[e], n) ||
            throw(ArgumentError("transformer $e is out of service at the excitation order $h"))
        T  = _ratio(edge(nm, e; nw = n)::Transformer)
        vr = var(nm, :v_star_real, e; nw = n)
        vi = var(nm, :v_star_imag, e; nw = n)
        push!(x, JuMP.@expression(nm.model, real(T) * vr - imag(T) * vi))
        push!(x, JuMP.@expression(nm.model, imag(T) * vr + real(T) * vi))
    end

    for n in ns
        target = _excitation_target(nm, net, e, n)
        target === nothing && continue

        h  = harmonic_order(nm, n)
        f  = (part, y...) -> (i = only(magnetising_current(exc, vkv, nm.data.s_base_mva, model.h_exc,
                                                           collect(y), [h]; f_hz = model.f_hz));
                             part == 1 ? real(i) : imag(i))
        op_real = JuMP.add_nonlinear_operator(nm.model, length(x), (y...) -> f(1, y...);
                                              name = Symbol("i_mgnt_real_", e, "_", n))
        op_imag = JuMP.add_nonlinear_operator(nm.model, length(x), (y...) -> f(2, y...);
                                              name = Symbol("i_mgnt_imag_", e, "_", n))

        variable_container!(nm, :i_mgnt_real, :i_mgnt_imag; nw = n)
        ir = variable!(nm, :i_mgnt_real, e; nw = n)
        ii = variable!(nm, :i_mgnt_imag, e; nw = n)
        constrain!(nm, :cstr_tf_excitation, (e, :real), JuMP.@build_constraint(ir == op_real(x...)); nw = n)
        constrain!(nm, :cstr_tf_excitation, (e, :imag), JuMP.@build_constraint(ii == op_imag(x...)); nw = n)

        _draw!(target..., ir, ii)
    end

    return nothing
end

"""
    _excitation_target(nm, net, e, n)

Where the magnetising current of transformer `e` is drawn at index `n`, as
`(real row, imaginary row, κ)`, the rows of the balance that draws it and the
complex factor of the current it draws, or `nothing`.
"""
function _excitation_target(nm::NetworkModel, net::Network, e::Int, n::Int)
    dim = dimension(nm)
    if is_active(dim, net.edge[e], n)
        rows = con(nm; nw = n)[:cstr_tf_star_balance][e]
        return (rows..., conj(_ratio(edge(nm, e; nw = n)::Transformer)))
    end

    for (e0, tf0) in net.edge
        get(tf0.ext, :zero_sequence_of, 0) == e && is_active(dim, tf0, n) || continue
        rows = con(nm; nw = n)[:cstr_tf_star_balance][e0]
        return (rows..., conj(_ratio(edge(nm, e0; nw = n)::Transformer)))
    end

    for (_, sh) in net.unit
        sh isa Shunt && get(sh.ext, :zero_sequence_of, 0) == e && is_active(dim, sh, n) || continue
        rows = con(nm; nw = n)[:cstr_node_balance][sh.node]
        return (rows..., -sh.ext[:excitation_share][harmonic_order(nm, n)])
    end

    return nothing
end

"""
    _draw!(row_real, row_imag, κ, ir, ii)

Let the balance whose rows are `row_real`, `row_imag`, written as what flows in
minus what flows out, lose the current `κ (ir + j ii)`.
"""
function _draw!(row_real, row_imag, κ::Complex, ir, ii)
    JuMP.set_normalized_coefficient(row_real, ir, -real(κ))
    JuMP.set_normalized_coefficient(row_real, ii,  imag(κ))
    JuMP.set_normalized_coefficient(row_imag, ir, -imag(κ))
    JuMP.set_normalized_coefficient(row_imag, ii, -real(κ))
    return nothing
end
