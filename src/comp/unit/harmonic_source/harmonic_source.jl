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
################################################################################

export HarmonicSource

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
