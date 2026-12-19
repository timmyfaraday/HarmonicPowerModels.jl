################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 sHHC_QCQP: the stochastic hosting capacity as the       #
#          deterministic model over the `:pce` dimension, chance constraints   #
#          on the lifted coefficients of the squares                           #
################################################################################

export solve_shhc

################################################################################
# Stochastic hosting capacity — the decisions                                  #
################################################################################

decision_ids(nm::NetworkModel{P,F}) where {P<:StochasticHostingCapacityProblem,F<:AbstractFormulationType} =
    filter(n -> is_mean(nm, n), nw_ids(nm))

register_model!(StochasticHostingCapacityProblem, HarmonicIVRFormulation)

################################################################################
# Stochastic hosting capacity — the chance constraint of a limit               #
################################################################################

"""
    _limit_sum_sq!(nm::NetworkModel{<:StochasticHostingCapacityProblem}, name, key, xs, rhs; nw)

The chance constraint that the sum `X` of the squared magnitudes of `xs`,
pairs `n => (r, i)` over the orders and the coefficients of the expansion, is
at most `rhs` (D6). `X` is a quadratic of the germs, so its coefficient on
basis row `l` is lifted into a variable, `w_lim`,

```math
w_{l} = \\sum_{h} \\sum_{a \\le b} t_{a,b,l} \\left(r_{h,a} r_{h,b} + i_{h,a} i_{h,b}\\right),
```

see [`PCESetup`](@ref), and the mean `w_1` and the variance
`∑_{l>1} ⟨Ψ_l,Ψ_l⟩ w_l²` are bounded by the factor `λ` of the chance bound,
see [`risk_factor`](@ref),

```math
w_{1} \\le \\text{rhs}, \\qquad
λ^{2} \\sum_{l > 1} ⟨Ψ_{l},Ψ_{l}⟩ \\, w_{l}^{2} \\le \\left(\\text{rhs} - w_{1}\\right)^{2},
```

the second scaled by `1/rhs` so both sides are of order one, where they
would otherwise fall below the tolerance of the solver. The rows are the mean,
registered as `name`, `key`, the chance row, `cstr_lim_chance`, and the
lifting, `cstr_lim_lifting`.
"""
function _limit_sum_sq!(nm::NetworkModel{P,F}, name::Symbol, key, xs, rhs; nw::Int
                       ) where {P<:StochasticHostingCapacityProblem,F<:AbstractFormulationType}
    setup = pce_setup(nm)
    label = string(name, "[", join(_id_parts(key), ","), "]")

    # the coefficients of the quantity per order, by coordinate of `:pce`
    orders = Dict{Int,Dict{Int,Any}}()
    for (n, x) in xs
        c = coordinates(dimension(nm), n)
        get!(Dict{Int,Any}, orders, c.harmonic)[c.pce] = x
    end

    w = Dict{Int,JuMP.VariableRef}()
    for (l, terms) in setup.products
        w_l = JuMP.@expression(nm.model, sum(t * (x[a][1] * x[b][1] + x[a][2] * x[b][2])
                                             for (a, b, t) in terms for x in values(orders)
                                             if haskey(x, a) && haskey(x, b); init = 0.0))
        w[l] = variable!(nm, :w_lim, (label, l); nw)
        constrain!(nm, :cstr_lim_lifting, (label, l), JuMP.@build_constraint(w[l] == w_l); nw)
    end

    λ  = risk_factor(setup.bound, name, key)
    s  = rhs > 0 ? 1 / rhs : 1.0
    σ² = JuMP.@expression(nm.model, sum(setup.basis.sp2[l] * w[l]^2 for l in keys(w) if l != 1; init = 0.0))
    constrain!(nm, name, key, JuMP.@build_constraint(w[1] <= rhs); nw)
    constrain!(nm, :cstr_lim_chance, label,
               JuMP.@build_constraint(s^2 * λ^2 * σ² <= s^2 * (rhs - w[1])^2); nw)

    return nothing
end

################################################################################
# Stochastic hosting capacity — solve                                          #
################################################################################

"""
    solve_shhc(data, optimizer, fundamental, angles; principle = MaximumEfficiency(),
               angle_reference = LocalAngle(), bound = CantelliBound(0.05), kwargs...)

Solve a [`StochasticHostingCapacityProblem`](@ref) in the
[`HarmonicIVRFormulation`](@ref) over the harmonics of `data`, see
[`harmonics_only`](@ref), around the [`FundamentalPoint`](@ref)
`fundamental`, with the random angles `angles`, an [`AngleUncertainty`](@ref).
`principle` is an [`AbstractFairnessPrinciple`](@ref), `angle_reference` an
[`AbstractAngleReference`](@ref) and `bound` the
[`AbstractChanceBound`](@ref) every limit holds by. The program is nonconvex,
so `optimizer` is a local solver that takes quadratic constraints, e.g.,
Ipopt. Other keyword arguments go to [`solve_model`](@ref).

The network indices of the result are those of the window over one more
dimension, `:pce`, see [`add_pce_dimension`](@ref), each holding its order
under `"h"` and its basis row under `"k"`. The magnitudes of the sources are at
the mean, `"k" == 1`.

# Examples
```julia
julia> data = harmonic_data(case; harmonics = [1, 5, 7]);

julia> fp = fundamental_point(data, Ipopt.Optimizer);

julia> angles = AngleUncertainty(; support = Dict(5 => (-0.2, 0.2), 7 => (-0.3, 0.3)),
                                   shape = (2.0, 2.0));

julia> result = solve_shhc(data, Ipopt.Optimizer, fp, angles; principle = AbsoluteEquality());
```
"""
function solve_shhc(data::NetworkData, optimizer, fundamental::FundamentalPoint, angles::AngleUncertainty;
                    principle::AbstractFairnessPrinciple = MaximumEfficiency(),
                    angle_reference::AbstractAngleReference = LocalAngle(),
                    bound::AbstractChanceBound = CantelliBound(0.05), kwargs...)
    hd    = harmonics_only(data)
    setup = pce_setup(hd, angles, fundamental, angle_reference, bound)
    sd    = add_pce_dimension(hd, setup)
    ext   = Dict{Symbol,Any}(:fundamental => fundamental, :principle => principle,
                             :angle_reference => angle_reference, :pce => setup)
    merge!(ext, _principle_data(principle, StochasticHostingCapacityProblem, sd, optimizer, ext))

    return solve_model(sd, StochasticHostingCapacityProblem, HarmonicIVRFormulation, optimizer;
                       ext, solution_processors = [_harmonic_orders!, _pce_rows!], kwargs...)
end

"write the basis row `k` of every network index into a solution"
function _pce_rows!(nm::NetworkModel, result::Dict{String,Any})
    haskey(result, "solution") || return nothing
    for (n, sol) in result["solution"]["nw"]
        sol["k"] = pce_row(nm, parse(Int, n))
    end

    return nothing
end
