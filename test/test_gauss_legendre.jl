@testset "Gauss-Legendre collocation" begin
    @testset "tableau" begin
        for s in (1, 2, 4, 8)
            gl = GaussLegendre(s)
            @test sum(gl.b) ≈ 1 atol = 1e-15
            # quadrature order 2s: b·c^k = 1/(k+1) for k < 2s (entries are
            # rounded once from BigFloat; a sum of s terms is good to ~s eps)
            @test all(abs(sum(gl.b .* gl.c .^ k) - 1 / (k + 1)) < 1e-14 for k in 0:2s-1)
            # stage order s: A c^k = c^{k+1}/(k+1) for k < s
            @test all(maximum(abs, gl.A * gl.c .^ k .- gl.c .^ (k + 1) ./ (k + 1)) < 1e-15 for k in 0:s-1)
            # symplecticity condition bᵢaᵢⱼ + bⱼaⱼᵢ = bᵢbⱼ (Hairer et al. 2006,
            # Thm. VI.4.3), to the rounding of the entries (|aᵢⱼ| up to ~1)
            B = gl.b .* gl.A
            @test maximum(abs, B + B' - gl.b * gl.b') < 1e-15 * 100
        end
        @test GaussLegendre(1).c ≈ [0.5]                         # implicit midpoint
    end
    f = KeplerField(1.0)
    x0 = kepler_periapsis(0.3)
    xexact = kepler_closed_form(x0, 2π, 1.0)
    @testset "order 2s on Kepler" begin
        for s in (2, 3)
            gl = GaussLegendre(s)
            e1 = maximum(abs, gl_propagate(f, x0, 2π, 40, gl)[1] - xexact)
            e2 = maximum(abs, gl_propagate(f, x0, 2π, 80, gl)[1] - xexact)
            # convergence slope within 0.3 of the nominal order
            @test abs(log2(e1 / e2) - 2s) < 0.3
        end
    end
    @testset "symplectic STM, independent of the step" begin
        J6 = symplectic_form_canonical(6)
        gl = GaussLegendre(3)
        for nsteps in (20, 80)
            y, Φ, _ = gl_propagate(f, x0, 2π, nsteps, gl)
            # round-off floor: a few eps per step on ‖Φ‖² ≈ 10²
            @test scaled_symplectic_defect(Φ, J6) < 1e-14
        end
        # a quadratic invariant (angular momentum) is conserved to round-off
        y, _, _ = gl_propagate(f, x0, 20π, 200, gl)
        h(x) = cross(SVector(x[1], x[2], x[3]), SVector(x[4], x[5], x[6]))
        @test maximum(abs, h(y) - h(x0)) < 1e-13
    end
    @testset "STM is the derivative of the numerical map" begin
        gl = GaussLegendre(4)
        y, Φ, _ = gl_propagate(f, x0, 1.0, 5, gl; tol = 1e-16)
        Φad = ForwardDiff.jacobian(u -> gl_propagate(f, SVector{6}(u), 1.0, 5, gl; tol = 1e-16)[1], Vector(x0))
        @test Φ ≈ Φad rtol = 1e-12
    end
    @testset "fixed-point divergence is an error" begin
        # y' = −1000 y with h = 1: the iteration map has gain ~1000·‖A‖
        stiff(y, σ) = (SVector(-1000.0 * y[1]), SMatrix{1,1}(-1000.0))
        @test_throws ErrorException gl_step(stiff, SVector(1.0), 0.0, 1.0, GaussLegendre(2))
    end
end
