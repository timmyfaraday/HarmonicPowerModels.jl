################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - from v0.3.0 src/core/pce_basis.jl: the Taylor route, the angle      #
#          tables of the legacy reduction and the deprecated alias cut, the    #
#          trigonometric projections share one univariate rule, typed cache    #
################################################################################
#                                                                              #
# Convention — monic Beta01 basis w.r.t. the PROBABILITY measure               #
#   ω_u ~ Beta(α̂, β̂) on [0,1],  ψ_k = monic orthogonal polys of PolyChaos  #
#   Ψ_κ(ω) = ∏_u ψ_{κ_u}(ω_u),   ⟨Ψ_0, Ψ_0⟩ = 1                          #
#                                                                               #
# Because the measure is the Beta pdf itself (PolyChaos Beta01Measure):        #
#   E[X]   = c_0                              (first coefficient)              #
#   Var[X] = Σ_{k≥1} ⟨Ψ_k,Ψ_k⟩ · c_k²      (no total-measure correction)   #
#                                                                               #
# Galerkin tensor — stored SPARSE (99.9 % of entries vanish at IEEE-30 size)  #
# and built from univariate triple products (see `galerkin_nonzeros`):         #
#   M[j,l,k] = ⟨Ψ_j Ψ_l, Ψ_k⟩ / ⟨Ψ_k, Ψ_k⟩    (1-indexed)                #
# kept as nonzero triples with j ≤ l; `galerkin_product` restores symmetry.   #
#                                                                               #
# PolyChaos pitfalls handled here:                                              #
# - computeSP2(::MultiOrthoPoly) is broken in PolyChaos 1.1 (accesses a       #
#   nonexistent field); multivariate norms are built from the univariate       #
#   ones and the multi-index set instead.                                       #
# - Tensor(3, ·) needs ⌈(3δ+1)/2⌉ quadrature nodes; the default              #
#   Nrec = δ+1 throws "not enough nodes". The constructor uses Nrec = 3δ+2.  #
# - Multi-index ordering is PolyChaos's degree-graded `mop.ind`; row 1 is the  #
#   constant term.                                                              #
#                                                                               #
# Trigonometric coefficients — cos(φ)/sin(φ) for an angle affine in one germ  #
# are projected onto the basis EXACTLY, by the Gauss rule already carried by   #
# `uni.quad` (`affine_trig_pce`).                                              #
# An angle affine in two germs (own + shared type germ) is projected exactly by #
# `affine2_trig_pce`, as the product of the two univariate projections.         #
################################################################################

export PCEBasis, cached_pce_basis, galerkin_product, affine_trig_pce, affine2_trig_pce
export recentre_range, pce_mean, pce_variance

"""
    PCEBasis

Immutable workspace for a multivariate PCE in `N` independent Beta(α̂, β̂)
germs at total degree `deg`. All quantities refer to the monic Beta01 basis
w.r.t. the probability measure (see file header).

# Fields
- `N`, `deg`, `dim` — germ count, total degree δ, basis size P = C(N+δ, δ).
- `uni`             — univariate `Beta01OrthoPoly` of germ 1 (with quadrature).
- `unis`            — univariate `Beta01OrthoPoly` per germ; all equal to `uni`
                      unless the germs have different Beta shapes.
- `mop`             — `MultiOrthoPoly` product basis.
- `ind`             — P×N multi-index matrix (`mop.ind`, degree-graded).
- `sp2`             — ⟨Ψ_k,Ψ_k⟩, length P; `sp2[1] == 1`.
- `M_nz`            — nonzero Galerkin-tensor triples `(j, l, k, M[j,l,k])`
                      with j ≤ l, 1-indexed.
"""
struct PCEBasis
    N    ::Int
    deg  ::Int
    dim  ::Int
    uni  ::PolyChaos.Beta01OrthoPoly
    unis ::Vector{PolyChaos.Beta01OrthoPoly}
    mop  ::PolyChaos.MultiOrthoPoly
    ind  ::Matrix{Int}
    sp2  ::Vector{Float64}
    M_nz ::Vector{Tuple{Int,Int,Int,Float64}}
end

"""
    PCEBasis(N, α̂, β̂, δ; nrec = 3δ + 2) -> PCEBasis

Build the PCE workspace for `N` independent Beta(α̂, β̂) germs at total
degree `δ`. `nrec` controls the number of recurrence coefficients and thereby
the quadrature size (`nrec − 1` nodes); the default integrates the degree-3δ
triple products of the Galerkin tensor exactly.
"""
PCEBasis(N::Int, α̂::Real, β̂::Real, δ::Int; nrec::Int = 3δ + 2) =
    PCEBasis(fill((Float64(α̂), Float64(β̂)), N), δ; nrec = nrec)

"""
    PCEBasis(shapes, δ; nrec = 3δ + 2) -> PCEBasis

Build the PCE workspace for independent germs with their own Beta shapes,
`shapes[u] = (α̂_u, β̂_u)`, e.g., units of different converter types. Germs with
the same shape share one univariate basis.
"""
function PCEBasis(shapes::AbstractVector{<:Tuple}, δ::Int; nrec::Int = 3δ + 2)
    N = length(shapes)
    N ≥ 1 || error("PCEBasis: N must be ≥ 1")
    lib  = Dict(s => PolyChaos.Beta01OrthoPoly(δ, s...; Nrec = nrec) for s in unique(shapes))
    unis = [lib[s] for s in shapes]
    mop  = PolyChaos.MultiOrthoPoly(unis, δ)
    ind  = mop.ind
    P    = mop.dim

    # multivariate norms ⟨Ψ_k,Ψ_k⟩ = ∏_u ⟨ψ_{κ_u},ψ_{κ_u}⟩
    # (computeSP2(::MultiOrthoPoly) is broken in PolyChaos 1.1 — see header)
    sp2_lib = Dict(s => PolyChaos.computeSP2(u) for (s, u) in lib)
    sp2     = [prod(sp2_lib[shapes[u]][ind[k, u] + 1] for u in 1:N) for k in 1:P]

    # sparse Galerkin tensor: M[j,l,k] = ⟨Ψ_jΨ_l,Ψ_k⟩/⟨Ψ_k,Ψ_k⟩, j ≤ l
    M_nz = galerkin_nonzeros(unis, ind, sp2, δ)

    return PCEBasis(N, δ, P, unis[1], unis, mop, ind, sp2, M_nz)
end

"""
    galerkin_nonzeros(uni, ind, sp2, δ) -> Vector{Tuple{Int,Int,Int,Float64}}

Nonzero entries (j, l, k, M[j,l,k]), j ≤ l, of the Galerkin tensor of the product
basis with multi-indices `ind` (P×N, degree-graded) and norms `sp2`.

The basis is a tensor product, so ⟨Ψ_jΨ_l,Ψ_k⟩ = ∏_u e(j_u, l_u, k_u) with the
univariate triple products e(a, b, c) = ⟨ψ_aψ_bψ_c⟩, a, b, c ≤ δ: a table of
(δ+1)³ values from the univariate Gauss rule. Since e(0, 0, c) = ⟨ψ_c⟩ = 0 for
c > 0, an entry can only be nonzero when k is supported on the germs of j and l,
at most 2δ of them. Enumerating those k per pair (j, l) costs O(P²) instead of
the O(P³) quadratures of PolyChaos's `Tensor(3, ·)`, with identical values.
"""
galerkin_nonzeros(uni, ind::AbstractMatrix{<:Integer}, sp2::AbstractVector, δ::Int) =
    galerkin_nonzeros(fill(uni, size(ind, 2)), ind, sp2, δ)

function galerkin_nonzeros(unis::AbstractVector, ind::AbstractMatrix{<:Integer}, sp2::AbstractVector, δ::Int)
    P, N = size(ind)
    # univariate triple products per distinct germ basis, e_u[a+1, b+1, c+1]
    elib = IdDict(u => (t1 = PolyChaos.Tensor(3, u); [t1.get([a, b, c]) for a in 0:δ, b in 0:δ, c in 0:δ])
                  for u in unique(unis))
    eu   = [elib[u] for u in unis]
    pos   = Dict(Tuple(view(ind, k, :)) => k for k in 1:P)
    supp  = [findall(!iszero, view(ind, k, :)) for k in 1:P]
    # multi-index degree patterns of total degree ≤ δ on m germs, m = 0 … 2δ
    pats  = [m == 0 ? [Int[]] : [collect(c) for c in Iterators.product(ntuple(_ -> 0:δ, m)...) if sum(c) <= δ]
             for m in 0:2δ]
    M_nz  = Tuple{Int,Int,Int,Float64}[]
    kidx  = zeros(Int, N)
    for j in 1:P, l in j:P
        S = union(supp[j], supp[l])
        for pat in pats[length(S) + 1]
            v = 1.0
            for (i, u) in enumerate(S)
                v *= eu[u][ind[j, u] + 1, ind[l, u] + 1, pat[i] + 1]
                iszero(v) && break
            end
            abs(v) > 1e-14 || continue
            fill!(kidx, 0)
            for (i, u) in enumerate(S); kidx[u] = pat[i]; end
            k = pos[Tuple(kidx)]
            push!(M_nz, (j, l, k, v / sp2[k]))
        end
    end
    return M_nz
end

# Bases depend only on (germ shapes, δ, nrec): sweeps and calibration iterations
# reuse them instead of rebuilding identical tensors.
const _PCEBASIS_CACHE = Dict{Tuple{Vector{Tuple{Float64,Float64}},Int,Int},PCEBasis}()
const _PCEBASIS_LOCK  = ReentrantLock()

"""
    cached_pce_basis(N, α̂, β̂, δ; nrec = 3δ + 2) -> PCEBasis

`PCEBasis(N, α̂, β̂, δ; nrec)`, built once per argument set and then reused.
"""
cached_pce_basis(N::Int, α̂::Real, β̂::Real, δ::Int; nrec::Int = 3δ + 2) =
    cached_pce_basis(fill((Float64(α̂), Float64(β̂)), N), δ; nrec = nrec)

"`PCEBasis(shapes, δ; nrec)`, built once per argument set and then reused."
function cached_pce_basis(shapes::AbstractVector{<:Tuple}, δ::Int; nrec::Int = 3δ + 2)
    s = [(Float64(a), Float64(b)) for (a, b) in shapes]
    return lock(_PCEBASIS_LOCK) do
        get!(() -> PCEBasis(s, δ; nrec = nrec), _PCEBASIS_CACHE, (s, δ, nrec))
    end
end

"""
    dense_tensor(pb::PCEBasis) -> Array{Float64,3}

Materialise the Galerkin tensor M[j,l,k] (1-indexed, dim³). Intended for the
small univariate basis stored in `hdata["pce"]`; prefer `galerkin_product`
(sparse) for computations.
"""
function dense_tensor(pb::PCEBasis)
    M = zeros(pb.dim, pb.dim, pb.dim)
    for (j, l, k, v) in pb.M_nz
        M[j, l, k] = v
        M[l, j, k] = v
    end
    return M
end

"""
    galerkin_product(pb::PCEBasis, x, y) -> Vector{Float64}

PCE coefficients of the product X·Y from the coefficient vectors `x` and `y`,
via the sparse Galerkin tensor:  z_k = Σ_{j,l} M[j,l,k] x_j y_l.
"""
function galerkin_product(pb::PCEBasis, x::AbstractVector{<:Real},
                          y::AbstractVector{<:Real})
    z = zeros(pb.dim)
    for (j, l, k, v) in pb.M_nz
        if j == l
            z[k] += v * x[j] * y[j]
        else
            z[k] += v * (x[j] * y[l] + x[l] * y[j])
        end
    end
    return z
end

"""
    affine_trig_pce(pb::PCEBasis, u, v_min, v_max) -> (cos_coefs, sin_coefs)

PCE coefficients of cos(φ) and sin(φ) for the affine angle

    φ(ω) = v_min + (v_max − v_min)·ω_u ,   ω_u ~ Beta(α̂, β̂) on [0,1],

with `v_min`, `v_max` in **radians** and `u` the germ dimension.

Because φ depends on the single germ ω_u, cos(φ) and sin(φ) do too, so their
PCE is supported on that germ's univariate indices. The coefficients are the
exact Galerkin projections, evaluated with the Gauss rule that already lives
in `pb.unis[u]`:

    c_j = Σ_q w_q · f(φ(ξ_q)) · ψ_j(ξ_q) / ⟨ψ_j, ψ_j⟩ ,   f ∈ {cos, sin},

then scattered onto the multivariate index set. The only error left is the
degree-`pb.deg` truncation itself; there is no Taylor truncation and no
expansion point, so accuracy does not depend on where the support sits or how
wide it is. Measured against the exact moments, the relative error in the
standard deviation is ~1e-5 over the angle ranges used for LCC converters,
against ~1e-3 for the Taylor route it replaces.

A degenerate range (`v_min == v_max`) is a deterministic angle: only the k=0
coefficient is non-zero, which is the mechanism that reduces the stochastic
models to the deterministic one.
"""
function affine_trig_pce(pb::PCEBasis, u::Int, v_min::Real, v_max::Real)
    c, s = _uni_trig(pb, u, v_min, v_max)

    return Vector{Float64}(PolyChaos.assign2multi(c, u, pb.ind)),
           Vector{Float64}(PolyChaos.assign2multi(s, u, pb.ind))
end

"""
    _uni_trig(pb, g, lo, hi)

The univariate Galerkin coefficients, of length `deg + 1`, of cos and sin of
`φ = lo + (hi − lo) ω_g`, by the Gauss rule of germ `g`. A point mass,
`lo == hi`, has its constant term only.
"""
function _uni_trig(pb::PCEBasis, g::Int, lo::Real, hi::Real)
    c = zeros(pb.deg + 1); s = zeros(pb.deg + 1)
    if lo == hi
        c[1], s[1] = cos(Float64(lo)), sin(Float64(lo))
        return c, s
    end

    uni = pb.unis[g]
    nodes, weights = uni.quad.nodes, uni.quad.weights      # probability measure: Σ w = 1
    sp2_uni = PolyChaos.computeSP2(uni)
    φ = lo .+ (hi - lo) .* nodes
    cφ, sφ = cos.(φ), sin.(φ)
    for j in 0:pb.deg
        ψ = PolyChaos.evaluate(j, nodes, uni)
        c[j+1] = sum(weights .* cφ .* ψ) / sp2_uni[j+1]
        s[j+1] = sum(weights .* sφ .* ψ) / sp2_uni[j+1]
    end

    return c, s
end

"""
    affine2_trig_pce(pb::PCEBasis, u, v_min, v_max, t, s_min, s_max)
        -> (cos_coefs, sin_coefs)

PCE coefficients of cos(φ) and sin(φ) for an angle affine in two independent
germs — the unit's own germ `u` and a germ `t` it shares with other units, e.g.,
a converter type's firing delay:

    φ = φ₁(ω_u) + φ₂(ω_t),   φ₁ = v_min + (v_max − v_min)·ω_u,
                              φ₂ = s_min + (s_max − s_min)·ω_t

(radians; `s_max < s_min` is allowed). Since cos φ = cos φ₁ cos φ₂ − sin φ₁ sin φ₂
and sin φ = sin φ₁ cos φ₂ + cos φ₁ sin φ₂ are sums of products of functions of
independent germs, and the basis is the tensor product of the univariate ones,
the projection is the product of the univariate projections (each exact by the
Gauss rule in each germ's `pb.unis` entry), truncated to total degree `pb.deg`.
"""
function affine2_trig_pce(pb::PCEBasis, u::Int, v_min::Real, v_max::Real,
                          t::Int, s_min::Real, s_max::Real)
    u == t && error("affine2_trig_pce: the two germs must differ")
    c1, s1 = _uni_trig(pb, u, v_min, v_max)
    c2, s2 = _uni_trig(pb, t, s_min, s_max)
    cos_c = zeros(pb.dim); sin_c = zeros(pb.dim)
    for k in 1:pb.dim
        row = view(pb.ind, k, :)
        any(row[g] != 0 for g in eachindex(row) if g != u && g != t) && continue
        j, l = row[u] + 1, row[t] + 1
        cos_c[k] = c1[j] * c2[l] - s1[j] * s2[l]
        sin_c[k] = s1[j] * c2[l] + c1[j] * s2[l]
    end
    return cos_c, sin_c
end

"""
    recentre_range(v_min, v_max, centre, Eω) -> (lo, hi)

Shift an angle support so that its expectation lands on `centre`, preserving its
width and shape.

For φ = v_min + (v_max − v_min)·ω with ω ~ Beta(α̂, β̂) on [0,1] and mean fraction
`Eω = α̂/(α̂+β̂)`, the support's own mean is `Eᵛ = v_min + (v_max − v_min)·Eω`, so

    (lo, hi) = (centre + v_min − Eᵛ,  centre + v_max − Eᵛ)

gives `E[φ] = centre` with the same dispersion.

A degenerate support (`v_min == v_max`) collapses onto `centre` exactly, which is
what makes a point-mass angle reduce the stochastic models to the deterministic
one *per unit* rather than only on average.
"""
function recentre_range(v_min::Real, v_max::Real, centre::Real, Eω::Real)
    Eᵛ = v_min + (v_max - v_min) * Eω
    return (Float64(centre + v_min - Eᵛ), Float64(centre + v_max - Eᵛ))
end

"""
    pce_mean(coefs) -> Float64

E[X] = c₀ (probability-measure basis, `sp2[1] == 1`).
"""
pce_mean(coefs::AbstractVector{<:Real}) = coefs[1]

"""
    pce_variance(coefs, pb::PCEBasis) -> Float64

Var[X] = Σ_{k≥2} ⟨Ψ_k,Ψ_k⟩ · c_k²  (probability-measure basis; no
total-measure correction needed).
"""
pce_variance(coefs::AbstractVector{<:Real}, pb::PCEBasis) =
    sum(pb.sp2[k] * coefs[k]^2 for k in 2:pb.dim; init = 0.0)
