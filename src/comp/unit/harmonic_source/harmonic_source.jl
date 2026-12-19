################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the harmonic source unit, data                                      #
# v0.4.0 - the fixed spectrum of the power flow and optimal power flow         #
# v0.4.0 - the decided magnitude of the hosting capacity                       #
# v0.4.0 - the random angle of the stochastic hosting capacity                 #
################################################################################

export HarmonicSource
export AbstractAngleReference, LocalAngle, GlobalAngle

################################################################################
# Harmonic source — data                                                       #
################################################################################

"""
    HarmonicSource <: AbstractUnit

A unit `(u, i)` that injects a current at the harmonics, e.g., a converter. It is
in service at the harmonics only: its fundamental behaviour is that of the unit
it belongs to, its `host`, typically a [`FixedLoad`](@ref).

# Fields
- `id`, `name`: the identifier and a human readable label.
- `node`: the node the source is connected to.
- `host`: the unit whose fundamental current the spectrum is relative to.
- `i_magn_prop`: the spectrum, i.e., the magnitude of the harmonic current
  proportional to the fundamental current of `host` [pu/pu], per harmonic.
- `i_angl_set`: the angle of the harmonic current relative to the fundamental
  current of `host` [rad], per harmonic. The parser sets its sign by the
  sequence of the harmonic: kept in the positive, reversed in the negative and
  zero in the zero sequence (D7).
- `status`: whether the source is in service, `false` at the fundamental.
- `ext`: free-form storage.

What the problem does with the spectrum is a method on the problem type: a
power flow injects it as given, a hosting capacity problem decides the
magnitude instead. A rating of the source is a [`CurrentRMSLimit`](@ref) on
it and its host, see [`limits`](@ref).
"""
Base.@kwdef struct HarmonicSource <: AbstractUnit
    id         ::Int
    name       ::String                   = ""
    node       ::Int
    host       ::Int
    i_magn_prop::NetworkQuantity{Float64} = 0.0
    i_angl_set ::NetworkQuantity{Float64} = 0.0
    status     ::NetworkQuantity{Bool}    = true
    ext        ::Dict{Symbol,Any}         = Dict{Symbol,Any}()

    function HarmonicSource(id, name, node, host, i_magn_prop, i_angl_set, status, ext)
        all_nw(x -> isfinite(x) && x >= 0, i_magn_prop) ||
            throw(ArgumentError("harmonic source $id has a spectrum that is negative or not finite"))
        all_nw(isfinite, i_angl_set) ||
            throw(ArgumentError("harmonic source $id has a reference angle that is not finite"))
        return new(id, name, node, host, i_magn_prop, i_angl_set, status, ext)
    end
end

"a harmonic source injects, it does not need its island to be supplied"
_draws(::HarmonicSource) = false

register_unit_type!(HarmonicSource)

################################################################################
# Harmonic source — a fixed spectrum                                           #
################################################################################

"the problems in which a harmonic source injects its spectrum as given"
const _FixedSpectrumProblem = Union{HarmonicPowerFlowProblem,HarmonicOptimalPowerFlowProblem}

"""
    fnct_unit(nm, HarmonicSource; nw)

A harmonic source with a fixed spectrum has no constraint within one network
index: its current is tied to the fundamental current of its host, which lives
at another index, see [`fnct_unit_coupling`](@ref).
"""
fnct_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
         ) where {P<:_FixedSpectrumProblem,F<:IVRFormulation} = nothing

"""
    fnct_unit_coupling(nm, HarmonicSource)

Inject the spectrum of every in-service harmonic source `u` at network index
`n` as given, relative to the fundamental current of its host `d` at the index
`n₁` of the fundamental that shares every other coordinate of `n`,

```math
i_{u,n} = m_{u,n} \\, e^{\\mathrm{j} \\theta_{u,n}} \\, i_{d,n_{1}},
```

with `m` the spectrum `i_magn_prop` and `θ` the angle `i_angl_set`. Both
currents are injections, so a load that withdraws a current injects the
spectrum in proportion to that withdrawal.
"""
function fnct_unit_coupling(nm::NetworkModel{P,F}, ::Type{HarmonicSource}
                           ) where {P<:_FixedSpectrumProblem,F<:IVRFormulation}
    for n in nw_ids(nm)
        isempty(ids(nm, HarmonicSource; nw = n)) && continue
        n1 = fundamental_id(nm, n)
        i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw = n),  var(nm, :i_unit_imag; nw = n)
        i_host_real, i_host_imag = var(nm, :i_unit_real; nw = n1), var(nm, :i_unit_imag; nw = n1)

        for u in ids(nm, HarmonicSource; nw = n)
            hs = unit(nm, u; nw = n)::HarmonicSource
            ar = hs.i_magn_prop * cos(hs.i_angl_set)
            ai = hs.i_magn_prop * sin(hs.i_angl_set)
            d  = hs.host

            constrain!(nm, :cstr_unit_spectrum, (u, :real), JuMP.@build_constraint(
                i_unit_real[u] == ar * i_host_real[d] - ai * i_host_imag[d]); nw = n)
            constrain!(nm, :cstr_unit_spectrum, (u, :imag), JuMP.@build_constraint(
                i_unit_imag[u] == ai * i_host_real[d] + ar * i_host_imag[d]); nw = n)
        end
    end

    return nothing
end

################################################################################
# Harmonic source — a decided magnitude                                        #
################################################################################

"""
    AbstractAngleReference

What the angle `i_angl_set` of a [`HarmonicSource`](@ref) is measured against
in a hosting capacity problem, given to [`solve_hhc`](@ref) as
`angle_reference` (D7).
"""
abstract type AbstractAngleReference end

"""
    LocalAngle()

The angle of a harmonic is relative to the fundamental voltage of the node of
its source, as a converter model gives it. A shift of the fundamental by
`θᵢ` turns harmonic `h` by `h θᵢ`, so the angle in the frame of the network is

```math
\\theta_{u,n} = \\theta^{\\text{set}}_{u,n} + h_{n} \\, \\angle v_{i,1},
```

with `v_{i,1}` the voltage of the [`FundamentalPoint`](@ref). The default.
"""
struct LocalAngle <: AbstractAngleReference end

"""
    GlobalAngle()

The angle of a harmonic is relative to the frame of the network, i.e., the
reference node, whatever the position of its source:
`θ_{u,n} = θ^{set}_{u,n}`. Kept to reproduce earlier results, it ignores the
fundamental voltage at the terminal of the source.
"""
struct GlobalAngle <: AbstractAngleReference end

"the angle reference a hosting capacity model was given, the local one by default"
angle_reference(nm::NetworkModel)::AbstractAngleReference =
    get(nm.ext, :angle_reference, LocalAngle())

"the offset of the angle of order `h` of a source at node `i` into the frame of the network, around the point `fp`"
_angle_offset(::LocalAngle, fp::FundamentalPoint, i::Int, h::Int) = h * angle(fp.v[i])
_angle_offset(::GlobalAngle, ::FundamentalPoint, ::Int, ::Int) = 0.0

"""
    variable_unit(nm, HarmonicSource; nw)

The magnitude `i_unit_magn ≥ 0` of the current of every harmonic source in
service at `nw`, the decision of a [`HostingCapacityProblem`](@ref).
"""
function variable_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
                      ) where {P<:HostingCapacityProblem,F<:IVRFormulation}
    variable_container!(nm, :i_unit_magn; nw)
    for u in ids(nm, HarmonicSource; nw)
        variable!(nm, :i_unit_magn, u; nw, lower = 0.0)
    end

    return nothing
end

"""
    fnct_unit(nm, HarmonicSource; nw)

A harmonic source `u` at node `i` in a hosting capacity problem draws a current
of the magnitude `m_{u,n}` it decides at the angle of its reference, see
[`AbstractAngleReference`](@ref),

```math
i_{u,n} = -m_{u,n} \\, e^{\\mathrm{j} \\theta_{u,n}},
```

negative since `i_{u,n}` is an injection. Its spectrum `i_magn_prop` plays no
part: the magnitude is what the problem decides.
"""
function fnct_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
                  ) where {P<:HostingCapacityProblem,F<:IVRFormulation}
    i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw), var(nm, :i_unit_imag; nw)
    i_unit_magn              = var(nm, :i_unit_magn; nw)
    ref                      = angle_reference(nm)

    for u in ids(nm, HarmonicSource; nw)
        hs = unit(nm, u; nw)::HarmonicSource
        θ  = hs.i_angl_set + _angle_offset(ref, fundamental_point(nm), hs.node, harmonic_order(nm, nw))

        constrain!(nm, :cstr_unit_spectrum, (u, :real), JuMP.@build_constraint(
            i_unit_real[u] == -cos(θ) * i_unit_magn[u]); nw)
        constrain!(nm, :cstr_unit_spectrum, (u, :imag), JuMP.@build_constraint(
            i_unit_imag[u] == -sin(θ) * i_unit_magn[u]); nw)
    end

    return nothing
end

"the magnitude a harmonic source decided in a hosting capacity problem, `i_unit_magn`"
function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel{P,F}, ::Type{HarmonicSource},
                        u::Int, nw::Int) where {P<:HostingCapacityProblem,F<:IVRFormulation}
    sol["i_unit_magn"] = JuMP.value(var(nm, :i_unit_magn, u; nw))

    return nothing
end

################################################################################
# Harmonic source — a random angle                                             #
################################################################################

"""
    variable_unit(nm, HarmonicSource; nw)

The magnitude `i_unit_magn ≥ 0` of the current of every harmonic source in
service at `nw`, the decision of a [`StochasticHostingCapacityProblem`](@ref).
The magnitude is deterministic and the angle random, so the magnitude lives at
the mean of the expansion only, see [`mean_id`](@ref).
"""
function variable_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
                      ) where {P<:StochasticHostingCapacityProblem,F<:IVRFormulation}
    variable_container!(nm, :i_unit_magn; nw)
    is_mean(nm, nw) || return nothing
    for u in ids(nm, HarmonicSource; nw)
        variable!(nm, :i_unit_magn, u; nw, lower = 0.0)
    end

    return nothing
end

"""
    fnct_unit(nm, HarmonicSource; nw)

A harmonic source with a random angle has no constraint within one network
index: every coefficient of its current is tied to its magnitude, which lives
at the mean, see [`fnct_unit_coupling`](@ref).
"""
fnct_unit(nm::NetworkModel{P,F}, ::Type{HarmonicSource}; nw::Int = nw_id_default(nm)
         ) where {P<:StochasticHostingCapacityProblem,F<:IVRFormulation} = nothing

"""
    fnct_unit_coupling(nm, HarmonicSource)

A harmonic source `u` in a stochastic hosting capacity problem draws a current
of the magnitude `m_{u,h}` it decides at a random angle `φ_{u,h}`, see
[`AngleUncertainty`](@ref). The coefficient of the expansion at index `n`, of
order `h` and basis row `k`, is

```math
i_{u,n} = -m_{u,h} \\, a_{u,h,k},
```

with `a_{u,h,k}` the coefficient of `e^{\\mathrm{j} φ_{u,h}}` on row `k`, see
[`PCESetup`](@ref), and `m_{u,h}` the magnitude at the mean index of order `h`.
"""
function fnct_unit_coupling(nm::NetworkModel{P,F}, ::Type{HarmonicSource}
                           ) where {P<:StochasticHostingCapacityProblem,F<:IVRFormulation}
    setup = pce_setup(nm)
    for n in nw_ids(nm)
        c = coordinates(dimension(nm), n)
        i_unit_real, i_unit_imag = var(nm, :i_unit_real; nw = n), var(nm, :i_unit_imag; nw = n)
        i_unit_magn              = var(nm, :i_unit_magn; nw = mean_id(nm, n))

        for u in ids(nm, HarmonicSource; nw = n)
            a = setup.coef[(u, c.harmonic)][c.pce]

            constrain!(nm, :cstr_unit_spectrum, (u, :real), JuMP.@build_constraint(
                i_unit_real[u] == -real(a) * i_unit_magn[u]); nw = n)
            constrain!(nm, :cstr_unit_spectrum, (u, :imag), JuMP.@build_constraint(
                i_unit_imag[u] == -imag(a) * i_unit_magn[u]); nw = n)
        end
    end

    return nothing
end

"the magnitude a harmonic source decided in a stochastic hosting capacity problem, at the mean"
function solution_unit!(sol::Dict{String,Any}, nm::NetworkModel{P,F}, ::Type{HarmonicSource},
                        u::Int, nw::Int) where {P<:StochasticHostingCapacityProblem,F<:IVRFormulation}
    is_mean(nm, nw) && (sol["i_unit_magn"] = JuMP.value(var(nm, :i_unit_magn, u; nw)))

    return nothing
end
