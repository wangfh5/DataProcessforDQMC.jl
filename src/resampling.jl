# Correlated Gaussian resampling, delta-method error propagation and a linear GLS fit with a
# frozen precision matrix: the statistics behind a window-joint bootstrap
# (BSAHelper.WindowJoint), independent of any collapse code.

using LinearAlgebra
using Random

export covariance_factor, CorrelatedGaussian, draw_correlated
export delta_gradient, delta_covariance
export precision_matrix, gls_line, gls_line_bootstrap

## -------------------------------------------------------------------------- ##
##                        Correlated Gaussian resampling                      ##
## -------------------------------------------------------------------------- ##

"""
    covariance_factor(C) -> Matrix{Float64}

Matrix `A` with `A * A' ≈ C` for a symmetric positive semi-definite covariance `C`, from its
eigen-decomposition. Valid when `C` is rank deficient (e.g. estimated from few bins); tiny
negative eigenvalues from round-off are clamped to zero.
"""
function covariance_factor(C::AbstractMatrix{<:Real})
    size(C, 1) == size(C, 2) || throw(DimensionMismatch("covariance must be square"))
    E = eigen(Symmetric(Matrix{Float64}(C)))
    tol = 1e-12 * max(maximum(abs, E.values; init = 0.0), eps())
    minimum(E.values; init = 0.0) >= -tol ||
        throw(ArgumentError("covariance is not positive semi-definite (eigenvalue $(minimum(E.values)))"))
    return E.vectors * Diagonal(sqrt.(max.(E.values, 0.0)))
end

"""
    CorrelatedGaussian(mean, cov)

Multivariate normal `N(mean, cov)` of one data point (e.g. its vector of Monte Carlo
primitives with their jackknife covariance). Draw from it with [`draw_correlated`](@ref).
"""
struct CorrelatedGaussian
    mean::Vector{Float64}
    factor::Matrix{Float64}   # A with A Aᵀ = cov
    function CorrelatedGaussian(mean::AbstractVector{<:Real}, cov::AbstractMatrix{<:Real})
        size(cov) == (length(mean), length(mean)) || throw(DimensionMismatch("cov must be length(mean) × length(mean)"))
        return new(Float64.(mean), covariance_factor(cov))
    end
end

"""
    draw_correlated(rng, d::CorrelatedGaussian) -> Vector{Float64}
    draw_correlated(rng, ds::AbstractVector{CorrelatedGaussian}) -> Vector{Vector{Float64}}

One draw of `d`, or one independent draw of every point of `ds` in order (one resample of a
whole table whose points are mutually independent but internally correlated).
"""
draw_correlated(rng::AbstractRNG, d::CorrelatedGaussian) = d.mean .+ d.factor * randn(rng, length(d.mean))
draw_correlated(rng::AbstractRNG, ds::AbstractVector{CorrelatedGaussian}) = [draw_correlated(rng, d) for d in ds]

## -------------------------------------------------------------------------- ##
##                          Delta-method propagation                          ##
## -------------------------------------------------------------------------- ##

"""
    delta_gradient(f, p, cov; rel_step = 1e-4) -> Vector{Float64}

Central-difference gradient of the scalar function `f` at `p`. The step of component `j`
is `rel_step * sqrt(cov[j, j])`, i.e. scaled to the statistical error of `p[j]`; components
with zero variance get a zero derivative (they do not contribute to the propagated error).
"""
function delta_gradient(f, p::AbstractVector{<:Real}, cov::AbstractMatrix{<:Real}; rel_step::Real = 1e-4)
    size(cov) == (length(p), length(p)) || throw(DimensionMismatch("cov must be length(p) × length(p)"))
    g = zeros(length(p))
    for j in eachindex(p)
        h = rel_step * sqrt(max(cov[j, j], 0.0))
        h > 0 || continue
        up, down = Float64.(p), Float64.(p)
        up[j] += h
        down[j] -= h
        g[j] = (f(up) - f(down)) / (2h)
    end
    return g
end

"""
    delta_covariance(f, g, p, cov; rel_step = 1e-4) -> Float64
    delta_covariance(f, p, cov; rel_step = 1e-4) -> Float64

Delta-method covariance `∇f' cov ∇g` of two derived quantities `f(p)` and `g(p)` of
primitives `p` with covariance `cov` (the variance of `f` for the 3-argument form).
"""
delta_covariance(f, g, p::AbstractVector{<:Real}, cov::AbstractMatrix{<:Real}; rel_step::Real = 1e-4) =
    dot(delta_gradient(f, p, cov; rel_step), cov, delta_gradient(g, p, cov; rel_step))
delta_covariance(f, p::AbstractVector{<:Real}, cov::AbstractMatrix{<:Real}; rel_step::Real = 1e-4) =
    (gr = delta_gradient(f, p, cov; rel_step); dot(gr, cov, gr))

## -------------------------------------------------------------------------- ##
##                      Linear GLS with a frozen precision                    ##
## -------------------------------------------------------------------------- ##

"""
    precision_matrix(C) -> Matrix{Float64}

Inverse of a positive definite covariance `C` (via Cholesky); throws if `C` is not positive
definite, e.g. when there are not more bootstrap replicates than observations.
"""
function precision_matrix(C::AbstractMatrix{<:Real})
    F = cholesky(Symmetric(Matrix{Float64}(C)); check = false)
    issuccess(F) || throw(ArgumentError("covariance is not positive definite"))
    return inv(F)
end

"""
    gls_line(x, y, W) -> NamedTuple

Generalised least squares fit of `y = intercept + slope * x` with precision matrix `W`
(the inverse covariance of `y`), in closed form. Returns `intercept`, `slope`,
`intercept_sigma`, `slope_sigma`, `parameter_covariance = (Xᵀ W X)⁻¹` and
`chi2 = rᵀ W r`.
"""
function gls_line(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, W::AbstractMatrix{<:Real})
    n = length(x)
    length(y) == n || throw(DimensionMismatch("x and y must have equal length"))
    size(W) == (n, n) || throw(DimensionMismatch("W must be square with one row per observation"))
    n >= 2 || throw(ArgumentError("need at least two points"))
    all(isfinite, x) && all(isfinite, y) || throw(ArgumentError("GLS inputs must be finite"))
    allequal(x) && throw(ArgumentError("x must take at least two distinct values"))
    X = hcat(ones(n), Float64.(x))
    Ws = Symmetric(Matrix{Float64}(W))
    A = Symmetric(X' * Ws * X)
    F = cholesky(A; check = false)
    issuccess(F) || throw(ArgumentError("XᵀWX is not positive definite (check W)"))
    beta = F \ (X' * (Ws * Float64.(y)))
    pcov = Matrix(inv(F))
    r = Float64.(y) .- X * beta
    return (intercept = beta[1], slope = beta[2],
            intercept_sigma = sqrt(pcov[1, 1]), slope_sigma = sqrt(pcov[2, 2]),
            parameter_covariance = pcov, chi2 = dot(r, Ws, r))
end

"""
    gls_line_bootstrap(x, samples; covariance = nothing) -> NamedTuple

Linear GLS extrapolation of bootstrap samples (`samples`: replicate × observation, e.g.
replicate × fit window of a window-joint bootstrap, with `x = 1/Lmax`). The covariance of
the observations — the sample covariance of `samples` unless given — is inverted once and
frozen; the plug-in fit of the column means and the fit of every replicate row all use it.
Returns `mean_vector`, `covariance`, `precision`, `plugin` (a [`gls_line`](@ref) result),
and the per-replicate `intercepts` and `slopes`.
"""
function gls_line_bootstrap(x::AbstractVector{<:Real}, samples::AbstractMatrix{<:Real}; covariance = nothing)
    S = Matrix{Float64}(samples)
    size(S, 2) == length(x) || throw(DimensionMismatch("sample columns must match x"))
    all(isfinite, S) || throw(ArgumentError("samples must be finite"))
    covariance === nothing && size(S, 1) <= size(S, 2) &&
        throw(ArgumentError("more bootstrap replicates than observations are needed for the sample covariance"))
    C = covariance === nothing ? Matrix(cov(S; dims = 1)) : Matrix{Float64}(covariance)
    W = precision_matrix(C)
    mean_vector = vec(mean(S; dims = 1))
    plugin = gls_line(x, mean_vector, W)
    fits = [gls_line(x, view(S, k, :), W) for k in axes(S, 1)]
    return (; mean_vector, covariance = C, precision = W, plugin,
            intercepts = [f.intercept for f in fits], slopes = [f.slope for f in fits])
end
