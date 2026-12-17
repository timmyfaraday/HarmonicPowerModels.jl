################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the polynomial chaos basis, the exact moments and the chance        #
#          bounds, from v0.3.0 test/test_pce.jl and test_exact_moments.jl      #
################################################################################

"the shapes of the Beta germs of the v0.3.0 tests: a diode and a thyristor bridge"
const PCE_SHAPES = [(3.731, 4.439), (4.1612, 3.5541)]

"the mean and variance of `f(φ)`, `φ = lo + (hi − lo) ω`, `ω ~ Beta(shape)`, by a dense Gauss rule"
function pce_reference(f, shape, lo, hi)
    x, w = _HPM._beta_gauss_rules([shape], 200)[shape]
    y = f.(lo .+ (hi - lo) .* x)
    μ = sum(w .* y)

    return μ, sum(w .* (y .- μ) .^ 2)
end

@testset "polynomial chaos" begin

    @testset "the basis and its Galerkin tensor" begin
        pb = PCEBasis(PCE_SHAPES, 2)
        @test pb.dim == binomial(2 + 2, 2)
        @test pb.sp2[1] ≈ 1.0 atol = 1e-12          # a quadrature sum, one up to rounding
        @test cached_pce_basis(PCE_SHAPES, 2) === cached_pce_basis(PCE_SHAPES, 2)

        # multiplying by the constant leaves a vector unchanged
        x = randn(pb.dim)
        e0 = [1.0; zeros(pb.dim - 1)]
        @test galerkin_product(pb, e0, x) ≈ x

        # the sparse product agrees with the dense tensor, and is symmetric
        M = _HPM.dense_tensor(pb)
        y = randn(pb.dim)
        @test galerkin_product(pb, x, y) ≈ [sum(M[j, l, k] * x[j] * y[l] for j in 1:pb.dim, l in 1:pb.dim) for k in 1:pb.dim]
        @test galerkin_product(pb, x, y) ≈ galerkin_product(pb, y, x)
    end

    @testset "cos and sin of an angle affine in one germ" begin
        pb = PCEBasis(PCE_SHAPES, 2)
        lo, hi = deg2rad(-20.0), deg2rad(40.0)
        c, s = affine_trig_pce(pb, 2, lo, hi)

        # the projection keeps the mean exactly and the variance up to the degree
        for (coefs, f) in ((c, cos), (s, sin))
            μ, σ² = pce_reference(f, PCE_SHAPES[2], lo, hi)
            @test pce_mean(coefs) ≈ μ atol = 1e-12
            @test pce_variance(coefs, pb) ≈ σ² rtol = 1e-3
            @test pce_variance(coefs, pb) <= σ² * (1 + 1e-12)
        end

        # supported on germ 2 only
        @test all(iszero(c[k]) for k in 1:pb.dim if pb.ind[k, 1] != 0)

        # a point mass is a constant
        c0, s0 = affine_trig_pce(pb, 1, 0.3, 0.3)
        @test c0[1] == cos(0.3) && s0[1] == sin(0.3)
        @test pce_variance(c0, pb) == 0.0 && pce_variance(s0, pb) == 0.0
    end

    @testset "cos and sin of an angle affine in two germs" begin
        pb = PCEBasis(PCE_SHAPES, 4)
        c, s = affine2_trig_pce(pb, 1, 0.0, 0.5, 2, -0.2, 0.1)
        c1, s1 = affine_trig_pce(pb, 1, 0.0, 0.5)
        c2, s2 = affine_trig_pce(pb, 2, -0.2, 0.1)
        # cos(a + b) = cos a cos b − sin a sin b, in expectation over independent germs
        @test pce_mean(c) ≈ pce_mean(c1) * pce_mean(c2) - pce_mean(s1) * pce_mean(s2) atol = 1e-12
        @test pce_mean(s) ≈ pce_mean(s1) * pce_mean(c2) + pce_mean(c1) * pce_mean(s2) atol = 1e-12
        @test_throws ErrorException affine2_trig_pce(pb, 1, 0.0, 0.5, 1, -0.2, 0.1)
    end

    @testset "a support recentred on its mean" begin
        lo, hi = recentre_range(0.0, 1.0, 2.0, 0.25)
        @test hi - lo ≈ 1.0 && lo + 0.25 * (hi - lo) ≈ 2.0
        @test recentre_range(0.5, 0.5, 2.0, 0.4) == (2.0, 2.0)
    end

    @testset "the chance bounds" begin
        @test risk_factor(CantelliBound(0.05)) ≈ sqrt(19.0)
        @test risk_factor(CantelliBound(0.10)) ≈ 3.0
        @test risk_factor(GaussianBound(0.05)) ≈ 1.6448536269514722
        @test_throws ArgumentError CantelliBound(0.0)
        @test_throws ArgumentError GaussianBound(1.0)

        # a factor per limit, and one for every limit under the other bounds
        own = LimitFactors(Dict((:cstr_node_ihd, (3, 5)) => 1.2))
        @test risk_factor(own, :cstr_node_ihd, (3, 5)) == 1.2
        @test risk_factor(CantelliBound(0.10), :cstr_node_ihd, (3, 5)) ≈ 3.0
        @test_throws ArgumentError risk_factor(own, :cstr_node_ihd, (3, 7))
        @test_throws ArgumentError LimitFactors(Dict((:cstr_node_ihd, (3, 5)) => -1.0))
    end

    @testset "the exact moments of squared magnitudes" begin
        # point masses reduce to the deterministic magnitude
        R      = [ComplexF64[1.0 + 0.5im, -0.3 + 2.0im], ComplexF64[0.7, 1.0im]]
        φ      = [[0.3, 1.1], [2.0, -0.4]]
        ranges = [[(φ[h][u], φ[h][u]) for u in 1:2] for h in 1:2]
        m, C   = exact_quadratic_moments(R, ranges, PCE_SHAPES)
        @test m ≈ [abs2(sum(R[h] .* cis.(φ[h]))) for h in 1:2] atol = 1e-12
        @test all(abs.(C) .< 1e-12)

        # a single unit has a deterministic magnitude
        m, C = exact_quadratic_moments([ComplexF64[2.0 - 1.0im]], [[(0.0, 11.5)]], [PCE_SHAPES[2]])
        @test m[1] ≈ 5.0 atol = 1e-12
        @test abs(C[1, 1]) < 1e-12

        # they agree with a converged expansion: two units, one harmonic, degree 5
        R      = [ComplexF64[1.0 + 0.2im, 0.6 - 0.8im]]
        ranges = [[(0.2, 0.2 + deg2rad(99.4)), (-1.0, -1.0 + deg2rad(133.8))]]
        m, C   = exact_quadratic_moments(R, ranges, PCE_SHAPES)
        pb = PCEBasis(PCE_SHAPES, 5)
        cs = [affine_trig_pce(pb, u, ranges[1][u]...) for u in 1:2]
        yr = sum(real(R[1][u]) .* cs[u][1] .- imag(R[1][u]) .* cs[u][2] for u in 1:2)
        yi = sum(imag(R[1][u]) .* cs[u][1] .+ real(R[1][u]) .* cs[u][2] for u in 1:2)
        q  = galerkin_product(pb, yr, yr) .+ galerkin_product(pb, yi, yi)
        @test m[1] ≈ q[1] rtol = 1e-6
        @test C[1, 1] ≈ sum(pb.sp2[2:end] .* q[2:end] .^ 2) rtol = 1e-4

        # the moment coefficients reproduce the covariance
        C = [2.0 0.5 0.1; 0.5 1.0 0.2; 0.1 0.2 0.5]
        c = _HPM._moment_coefficients([1.0, 2.0, 3.0], C)
        L = reduce(vcat, [ci[2:end]' for ci in c])
        @test [ci[1] for ci in c] == [1.0, 2.0, 3.0]
        @test L * L' ≈ C
    end
end
