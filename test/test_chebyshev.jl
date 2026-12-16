@testset "Chebyshev nodes and integration matrix" begin
    @testset "nodes" begin
        τ = cgl_nodes(8)
        @test τ[1] == -1 && τ[end] == 1 && issorted(τ)
        @test τ ≈ -cos.((0:8) .* π ./ 8)
    end
    c = ChebyshevNodes(16)
    @test_throws ArgumentError ChebyshevNodes(1)
    @testset "interpolation reproduces Tₖ" begin
        # node values of T_k map to the k-th unit coefficient (degree ≤ N exact)
        for k in (0, 1, 5, 16)
            g = cos.(k .* acos.(clamp.(c.τ, -1, 1)))
            a = c.M * g
            @test a[k+1] ≈ 1 atol = 1e-13
            @test maximum(abs, a[setdiff(1:17, k + 1)]) < 1e-13
            @test PicardChebyshevNRHO.chebyshev_eval(a, 0.37) ≈ cos(k * acos(0.37)) atol = 1e-13
        end
    end
    @testset "integration is exact for polynomials of degree ≤ N" begin
        # ∫₋₁^τ s^m ds = (τ^{m+1} − (−1)^{m+1})/(m + 1); tolerance: a few ulps × N
        for m in (0, 1, 7, 16)
            v = c.A * (c.τ .^ m)
            @test maximum(abs, v .- (c.τ .^ (m + 1) .- (-1)^(m + 1)) ./ (m + 1)) < 1e-14
        end
        @test all(iszero, c.A[1, :])
    end
    @testset "spectral accuracy for a smooth integrand" begin
        # ∫₋₁^τ cos = sin τ + sin 1; Chebyshev coefficients of cos fall below
        # eps by degree 16, so the error is round-off
        v = c.A * cos.(c.τ)
        @test maximum(abs, v .- (sin.(c.τ) .+ sin(1))) < 1e-15
        e8 = let c8 = ChebyshevNodes(8)
            maximum(abs, c8.A * exp.(3 .* c8.τ) .- (exp.(3 .* c8.τ) .- exp(-3)) ./ 3)
        end
        e16 = maximum(abs, c.A * exp.(3 .* c.τ) .- (exp.(3 .* c.τ) .- exp(-3)) ./ 3)
        @test e16 < 1e-6 * e8          # geometric convergence in N
    end
    @testset "dense output of the integral" begin
        g = exp.(c.τ)
        a = c.M * g
        @test integral_eval(a, 0.2) ≈ exp(0.2) - exp(-1) atol = 1e-14
        @test [integral_eval(a, τ) for τ in c.τ] ≈ c.A * g atol = 1e-14
    end
end
