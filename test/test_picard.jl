@testset "Picard-Chebyshev segment" begin
    nodes = ChebyshevNodes(20)
    @testset "linear test equation" begin
        # y' = λ y, y(0) = 1: y(h) = exp(λh); STM = exp(λh)
        λ = -1.3
        field(y, σ) = (SVector(λ * y[1]), SMatrix{1,1}(λ))
        seg = picard_segment(field, SVector(1.0), 0.0, 0.5, nodes)
        @test seg.y[1] ≈ exp(0.5λ) rtol = 1e-15
        @test seg.Φ[1, 1] ≈ exp(0.5λ) rtol = 1e-15
        y, Φ = segment_eval(seg, 0.2)
        @test y[1] ≈ exp(0.2λ) rtol = 1e-14
        @test seg.evaluations == 1 + nodes.N * seg.iterations
        # a warm start from the converged segment needs at most two iterations
        warm = picard_segment(field, SVector(1.0), 0.0, 0.5, nodes; guess = seg)
        @test warm.iterations <= 2
        @test warm.y[1] ≈ exp(0.5λ) rtol = 1e-15
    end
    @testset "divergence is an error, not a silent result" begin
        # Picard iteration contracts only for |λ| h below a few units
        field(y, σ) = (SVector(-50.0 * y[1]), SMatrix{1,1}(-50.0))
        @test_throws ErrorException picard_segment(field, SVector(1.0), 0.0, 2.0, nodes)
        # and a cap on iterations is enforced
        @test_throws ErrorException picard_segment((y, σ) -> (SVector(-y[1]), SMatrix{1,1}(-1.0)),
                                                   SVector(1.0), 0.0, 1.0, nodes; maxiter = 2)
    end
    @testset "time-dependent field" begin
        # y' = cos σ, y(0) = 0: y = sin σ
        field(y, σ) = (SVector(cos(σ)), SMatrix{1,1}(0.0))
        seg = picard_segment(field, SVector(0.0), 0.0, 2.0, nodes)
        @test seg.y[1] ≈ sin(2.0) atol = 1e-15
    end
end

@testset "MCPI on the two-body problem (analytic)" begin
    f = KeplerField(1.0)
    J6 = symplectic_form_canonical(6)
    for (e, K, N) in ((0.0, 4, 40), (0.6, 16, 40))
        x0 = kepler_periapsis(e)
        P = 2π
        p = mcpi_propagate(f, x0, [P / 2, P], range(0, 1, length = K ÷ 2 + 1), ChebyshevNodes(N))
        xexact = kepler_closed_form(x0, P, 1.0)
        Φexact = ForwardDiff.jacobian(x -> kepler_closed_form(x, P, 1.0), Vector(x0))
        # state to 1e-12 after one orbit (round-off grows with the iteration
        # count); STM relative to 1e-10 (it grows linearly in time along track)
        @test maximum(abs, p.states[end] - xexact) < 1e-12
        @test opnorm(p.stms[end] - Φexact) / opnorm(Φexact) < 1e-10
        @test p.states[end] ≈ x0 atol = 1e-12                  # periodic
        @test scaled_symplectic_defect(p.stms[end], J6) < 1e-13
        @test p.stms[end] ≈ p.step_stms[2] * p.step_stms[1]
    end
    @testset "spectral convergence with the degree" begin
        x0 = kepler_periapsis(0.6)
        xexact = kepler_closed_form(x0, 2π, 1.0)
        err(N) = maximum(abs, mcpi_propagate(f, x0, [2π], range(0, 1, length = 9), ChebyshevNodes(N)).states[end] - xexact)
        e8, e16, e24 = err(8), err(16), err(24)
        @test e16 < 1e-3 * e8
        @test e24 < 1e-3 * e16 || e24 < 1e-12
    end
end
