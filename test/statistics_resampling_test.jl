using Test
using LinearAlgebra
using Random
using Statistics
using DataProcessforDQMC: covariance_factor, CorrelatedGaussian, draw_correlated,
    delta_gradient, delta_covariance, precision_matrix, gls_line, gls_line_bootstrap

@testset "correlated resampling, delta method, GLS" begin
    @testset "covariance_factor" begin
        C = [4.0 1.2 0.0; 1.2 1.0 0.3; 0.0 0.3 0.5]
        A = covariance_factor(C)
        @test A * A' ≈ C
        v = [1.0, 2.0, -1.0]
        R = v * v'                                     # rank one
        @test covariance_factor(R) * covariance_factor(R)' ≈ R atol = 1e-12
        @test_throws ArgumentError covariance_factor([1.0 2.0; 2.0 1.0])
        @test_throws DimensionMismatch covariance_factor(ones(2, 3))
    end

    @testset "draw_correlated" begin
        m, C = [1.0, -2.0], [1.0 0.8; 0.8 2.0]
        d = CorrelatedGaussian(m, C)
        @test draw_correlated(Xoshiro(7), d) == draw_correlated(Xoshiro(7), d)
        rng = Xoshiro(2024)
        S = reduce(hcat, [draw_correlated(rng, d) for _ in 1:40_000])'
        @test vec(mean(S; dims = 1)) ≈ m atol = 0.03
        @test cov(S; dims = 1) ≈ C atol = 0.05
        table = [d, CorrelatedGaussian([0.0], fill(0.25, 1, 1))]
        draw = draw_correlated(Xoshiro(3), table)
        @test length(draw) == 2 && length(draw[2]) == 1
        rng = Xoshiro(3)
        @test draw == [draw_correlated(rng, table[1]), draw_correlated(rng, table[2])]   # points in order
        @test_throws DimensionMismatch CorrelatedGaussian([0.0, 1.0], ones(3, 3))
    end

    @testset "delta method" begin
        p, C = [2.0, 0.5], [0.04 0.01; 0.01 0.09]
        f(q) = q[1] * q[2]
        g(q) = q[1] / q[2]
        @test delta_gradient(f, p, C) ≈ [0.5, 2.0] rtol = 1e-8
        @test delta_covariance(f, p, C) ≈ [0.5, 2.0]' * C * [0.5, 2.0] rtol = 1e-8
        @test delta_covariance(f, g, p, C) ≈ [0.5, 2.0]' * C * [2.0, -8.0] rtol = 1e-6
        @test delta_gradient(f, p, [0.04 0.0; 0.0 0.0])[2] == 0.0          # zero variance: no step
        lin(q) = 3q[1] - 2q[2]
        @test delta_covariance(lin, p, C) ≈ [3, -2]' * C * [3, -2]          # exact for linear maps
    end

    @testset "gls_line" begin
        x = [0.0, 0.1, 0.2, 0.3, 0.4]
        @test gls_line(x, 1.5 .- 2.0 .* x, I(5)).intercept ≈ 1.5
        y = [1.02, 0.79, 0.61, 0.38, 0.21]
        ols = gls_line(x, y, Matrix(1.0I, 5, 5))
        xm, ym = mean(x), mean(y)
        b = sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
        @test ols.slope ≈ b && ols.intercept ≈ ym - b * xm
        @test ols.chi2 ≈ sum(abs2, y .- (ols.intercept .+ ols.slope .* x))
        @test ols.slope_sigma ≈ sqrt(1 / sum((x .- xm) .^ 2))
        # Correlated covariance: GLS equals OLS after whitening with the Cholesky factor
        C = [0.04^2 * 0.6^abs(i - j) for i in 1:5, j in 1:5]
        fit = gls_line(x, y, precision_matrix(C))
        Linv = inv(cholesky(C).L)
        X = Linv * hcat(ones(5), x)
        beta = X \ (Linv * y)
        @test [fit.intercept, fit.slope] ≈ beta
        @test fit.parameter_covariance ≈ inv(X' * X)
        @test fit.chi2 ≈ sum(abs2, Linv * y .- X * beta)
        @test_throws ArgumentError gls_line(fill(0.1, 5), y, I(5))
        @test_throws ArgumentError gls_line(x, [y[1:4]; NaN], I(5))
        @test_throws ArgumentError precision_matrix([1.0 1.0; 1.0 1.0])
    end

    @testset "gls_line_bootstrap" begin
        rng = Xoshiro(11)
        x = [1 / 24, 1 / 30, 1 / 36, 1 / 42]
        C = [0.01^2 * 0.7^abs(i - j) for i in 1:4, j in 1:4]
        d = CorrelatedGaussian(0.8 .+ 1.5 .* x, C)
        S = reduce(hcat, [draw_correlated(rng, d) for _ in 1:4000])'
        res = gls_line_bootstrap(x, S)
        @test res.plugin.intercept ≈ 0.8 atol = 0.01
        @test res.plugin.slope ≈ 1.5 atol = 0.3
        @test length(res.intercepts) == 4000 && res.precision ≈ inv(res.covariance)
        @test std(res.intercepts) ≈ res.plugin.intercept_sigma rtol = 0.05   # frozen-precision GLS is consistent
        @test gls_line_bootstrap(x, S; covariance = C).covariance == C
        @test_throws ArgumentError gls_line_bootstrap(x, S[1:4, :])
        @test_throws DimensionMismatch gls_line_bootstrap(x[1:3], S)
    end
end
