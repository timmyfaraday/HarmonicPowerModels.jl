################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 src/core/exact_moments.jl                               #
# v0.4.0 - the sums over the Gauss nodes once per set of angles, not per       #
#          quantity                                                            #
################################################################################
#                                                                              #
# Exact mean and covariance of squared harmonic magnitudes                     #
#                                                                               #
# A bus voltage or branch current at harmonic h, per unit of hosting current,   #
#   Y_h = Σ_u r_{h,u} · exp(j φ_{h,u}(ω_u)),                                    #
# is a sum of independent unit contributions: unit u has its own germ ω_u, and  #
# that germ drives all harmonics of u, so φ_{h,u} and φ_{h',u} are dependent.   #
# The chance constraints need E|Y_h|² and Cov(|Y_h|², |Y_h'|²).                    #
# A polynomial chaos expansion of total degree δ truncates the angle functions, #
# which loses variance for wide angle supports (e.g., 39 % kept at δ = 2 for   #
# the 25th harmonic of a phase-controlled bridge). These moments are instead    #
# computed exactly from the Hoeffding decomposition of the quadratic form:      #
#                                                                               #
#   a_u = r_u e^{jφ_u} = μ_u + ã_u,   M = Σ_u μ_u,                              #
#   |Y|² = c + Σ_u f_u(ω_u) + Σ_{u<v} 2 Re(ã_u conj(ã_v)),                      #
#   c    = |M|² + Σ_u E|ã_u|²,                                                  #
#   f_u  = 2 Re(conj(M) ã_u) + |ã_u|² − E|ã_u|²,                                #
#                                                                               #
# whose terms are mutually orthogonal. Hence                                    #
#   E|Y_h|²               = |M_h|² + Σ_u |r_{h,u}|² (1 − |E e^{jφ_{h,u}}|²),    #
#   Cov(|Y_h|², |Y_h'|²)  = Σ_u E[f_{h,u} f_{h',u}]                              #
#                           + 2 (‖Σ_u S_u‖²_F − Σ_u ‖S_u‖²_F),                  #
# with S_u the 2×2 matrix E[(Re, Im) ã_{h,u} (Re, Im) ã_{h',u}ᵀ]. Only moments  #
# of a single germ up to the fourth order enter; they are integrated by a      #
# Gauss rule for the unit's own Beta measure, whose error is at machine         #
# precision for the angle supports of interest (it does not truncate).          #
################################################################################

export exact_quadratic_moments

"""
    exact_quadratic_moments(R, ranges, shapes; nquad = 60)
        -> (mean, cov)

Exact mean and covariance over the harmonics of the squared magnitude |Y_h|² of

    Y_h = Σ_u R[h][u] · exp(j φ_{h,u}),   φ_{h,u} = lo_{h,u} + (hi_{h,u} − lo_{h,u}) ω_u,
    ω_u ~ Beta(shapes[u]...) independent across units u,

for one quantity (a bus voltage or a branch current).

# Arguments
- `R`      — `Vector` over the harmonics of `Vector{ComplexF64}` over the units.
- `ranges` — `Vector` over the harmonics of `Vector{Tuple}` (lo, hi) [rad] per unit.
- `shapes` — `Vector{Tuple}` of Beta shapes (α̂, β̂) per unit.
- `nquad`  — Gauss nodes per germ.

Returns `mean::Vector{Float64}` (length H) and `cov::Matrix{Float64}` (H × H).
See the file header for the derivation.
"""
function exact_quadratic_moments(R::AbstractVector, ranges::AbstractVector,
                                 shapes::AbstractVector; nquad::Int = 60)
    return _exact_quadratic_moments([R], _PhasorGrams(ranges, shapes; nquad), 1:length(ranges))[1]
end

"the Gauss rule of each distinct Beta shape, nodes on [0, 1] and weights summing to one"
function _beta_gauss_rules(shapes, nquad)
    rules = Dict{Tuple{Float64,Float64}, Tuple{Vector{Float64},Vector{Float64}}}()
    for s in unique(shapes)
        op = PolyChaos.Beta01OrthoPoly(1, s...; Nrec = nquad + 1)
        rules[s] = (Vector{Float64}(op.quad.nodes), Vector{Float64}(op.quad.weights))
    end
    return rules
end

"""
    _PhasorGrams(ranges, shapes; nquad)

What [`exact_quadratic_moments`](@ref) needs of the angles, whatever the
responses, computed once. With `P = e^{jφ_{h,u}}` and `p = P − E[P]`:

- `μ[h, u]`: `E[P]`.
- `G[u]`: the covariances of `Re p`, `Im p` and `|p|²` at every harmonic, in
  this order per harmonic, for unit `u`, by the Gauss rule of its shape.
"""
struct _PhasorGrams
    μ::Matrix{ComplexF64}
    G::Vector{Matrix{Float64}}
end

function _PhasorGrams(ranges::AbstractVector, shapes::AbstractVector; nquad::Int = 60)
    rules = _beta_gauss_rules(shapes, nquad)
    H, U  = length(ranges), length(shapes)
    μ     = zeros(ComplexF64, H, U)
    G     = map(1:U) do u
        x, w = rules[shapes[u]]
        Φ    = zeros(length(x), 3H)
        for h in 1:H
            lo, hi  = ranges[h][u]
            P       = cis.(lo .+ (hi - lo) .* x)
            μ[h, u] = sum(w .* P)
            p       = P .- μ[h, u]
            Φ[:, 3h - 2], Φ[:, 3h - 1] = real.(p), imag.(p)
            Φ[:, 3h] = abs2.(p) .- sum(w .* abs2.(p))
        end
        Φ' * (w .* Φ)
    end

    return _PhasorGrams(μ, G)
end

"""
    _exact_quadratic_moments(Rs, grams, at)

[`exact_quadratic_moments`](@ref) of several quantities `Rs[q][h][u]` that
share the angles of the units, `grams` the [`_PhasorGrams`](@ref) and `at` the
positions there of the harmonics `h`.

With `M_h = ∑_u R_{h,u} μ_{h,u}` and `a = R_{h,u} p_{h,u}`, the first-order
Hoeffding term of unit `u` in `|Y_h|²` is `2 Re(M_h* a) + |a|² − E|a|²`, a
combination of the three columns of `grams` at `h`, and the second-order terms
need the covariances of `Re a` and `Im a`, both at any two harmonics, so no sum
over the nodes of a Gauss rule is left.
"""
function _exact_quadratic_moments(Rs::AbstractVector, grams::_PhasorGrams, at::AbstractVector{Int})
    H, U = length(at), length(grams.G)

    return map(Rs) do R
        M    = [sum(R[h][u] * grams.μ[at[h], u] for u in 1:U; init = 0.0im) for h in 1:H]
        mean = [abs2(M[h]) for h in 1:H]
        C    = zeros(H, H)
        for h in 1:H, u in 1:U
            a = 3at[h]
            mean[h] += abs2(R[h][u]) * (grams.G[u][a - 2, a - 2] + grams.G[u][a - 1, a - 1])
        end
        for h in 1:H, k in h:H
            a, b = 3at[h], 3at[k]
            c1, norm2 = 0.0, 0.0
            rr, ri, ir, ii = 0.0, 0.0, 0.0, 0.0                 # ∑_u Cov(Re/Im a_h, Re/Im a_k)
            for u in 1:U
                G, x, y = grams.G[u], R[h][u], R[k][u]
                g11, g12, g13 = G[a - 2, b - 2], G[a - 2, b - 1], G[a - 2, b]
                g21, g22, g23 = G[a - 1, b - 2], G[a - 1, b - 1], G[a - 1, b]
                g31, g32, g33 = G[a, b - 2], G[a, b - 1], G[a, b]

                # the first-order terms over `(Re p, Im p, |p|²)`
                m, n = conj(M[h]) * x, conj(M[k]) * y
                f1, f2, f3 = 2real(m), -2imag(m), abs2(x)
                e1, e2, e3 = 2real(n), -2imag(n), abs2(y)
                c1 += f1 * (g11 * e1 + g12 * e2 + g13 * e3) + f2 * (g21 * e1 + g22 * e2 + g23 * e3) +
                      f3 * (g31 * e1 + g32 * e2 + g33 * e3)

                # Re a = x_r Re p − x_i Im p, Im a = x_i Re p + x_r Im p
                xr, xi, yr, yi = real(x), imag(x), real(y), imag(y)
                p1, p2 = xr * g11 - xi * g21, xr * g12 - xi * g22
                q1, q2 = xi * g11 + xr * g21, xi * g12 + xr * g22
                srr, sri = p1 * yr - p2 * yi, p1 * yi + p2 * yr
                sir, sii = q1 * yr - q2 * yi, q1 * yi + q2 * yr
                rr += srr; ri += sri; ir += sir; ii += sii
                norm2 += srr^2 + sri^2 + sir^2 + sii^2
            end
            C[h, k] = C[k, h] = c1 + 2 * (rr^2 + ri^2 + ir^2 + ii^2 - norm2)
        end
        (mean, C)
    end
end

"""
    _moment_coefficients(mean, cov) -> Vector{Vector{Float64}}

Coefficients over the harmonics, in the layout the reduction uses for its expansions
with unit basis norms: entry 1 is the mean of |Y_h|², entries 2:H+1 a factor L
with L Lᵀ = cov (symmetric square root, negative eigenvalues of round-off
clipped). Then Var(Σ_h g_h |Y_h|²) = Σ_k (Σ_h L[h,k] g_h)², as for an expansion.
"""
function _moment_coefficients(mean::AbstractVector, cov::AbstractMatrix)
    F = LinearAlgebra.eigen(LinearAlgebra.Symmetric(cov))
    L = F.vectors * LinearAlgebra.Diagonal(sqrt.(max.(F.values, 0.0)))
    return [vcat(mean[h], L[h, :]) for h in eachindex(mean)]
end
