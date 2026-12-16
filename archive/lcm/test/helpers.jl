# Shared checks of the studies on HPM v0.4.

"""
    solved(s)

The nominal capacity of the study `s` (a box of zero width), the posterior check
of that solution at the nominal point, and the robust capacity over its box.
"""
function solved(s)
    nominal = nominal_capacity(s)
    fixed = robust_setup(s; lines = nominal_lines(s))
    check = posterior_check(fixed, nominal["solution"]["i_unit_magn"]; n = 1)
    physical = robust(s; posterior = s.config.posterior)
    return (; nominal, check, physical)
end

"the solves of `s` sign off and hold at the nominal point and at the random points"
function test_solved(s)
    r = solved(s)
    @test r.nominal["signed_off"]
    @test r.check.max_violation <= 1e-12 # zero to roundoff where a limit binds
    @test r.physical["signed_off"]
    @test r.physical["posterior"].violated_fraction == 0
    @test r.physical["posterior"].max_violation <= 1e-12
    return r
end

"""
    within_ratings(s)

Whether the fundamental terminal current of every rated branch of the study `s`
is within its limit, `rateA / Vmin` with `Vmin` the lower of its buses'.
"""
function within_ratings(s)
    vmin(i) = s.case["bus"][bus_index(s.case, i)]["Vmin"]
    return all(enumerate(s.case["branch"])) do (e, br)
        br["status"] > 0 && br["rateA"] > 0 || return true
        limit = br["rateA"] / s.case["baseMVA"] /
                min(vmin(Int(br["fbus"])), vmin(Int(br["tbus"])))
        all(abs(c) <= limit * (1 + 1e-9) for ((k, _), c) in s.fp.i_term if k == e)
    end
end

"the largest fundamental terminal current of branch `e` of the study `s` [pu]"
terminal_current(s, e) = maximum(abs(c) for ((k, _), c) in s.fp.i_term if k == e)

"the π-section of the exact line of total series impedance `z len` and admittance `y len`"
function exact_pi(z, y, len, zbase)
    γ, zc = sqrt(z * y), sqrt(z / y)
    Z = zc * sinh(γ * len) / zbase
    Y = 2tanh(γ * len / 2) / zc * zbase
    return (r = real(Z), x = imag(Z), g = real(Y), b = imag(Y))
end

"whether two angle uncertainties are the same, field by field"
same_angles(a, b) = all(getfield(a, f) == getfield(b, f) for f in fieldnames(AngleUncertainty))

"the value of `f()`, or the type of the exception it throws"
outcome(f) = try
    f()
catch err
    typeof(err)
end

"the table of `T`, `pce_params.jl`, at order `h` as a support"
table(T, h) = Tuple(Float64.(Tuple(T["harmonics"][h])))
"the shape of the table `T`"
shape(T) = (Float64(T["alpha_hat"]), Float64(T["beta_hat"]))
