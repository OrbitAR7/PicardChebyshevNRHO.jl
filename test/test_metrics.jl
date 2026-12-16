@testset "metrics" begin
    Ω = symplectic_form_rv()
    J = symplectic_form_canonical(6)
    # exp of a Hamiltonian matrix is symplectic: Φ = exp(Ω⁻¹ S) for symmetric S
    S = Symmetric([1.0 0.2 0 0 0.1 0; 0.2 2 0 0 0 0; 0 0 1 0.3 0 0; 0 0 0.3 1 0 0; 0.1 0 0 0 1 0; 0 0 0 0 0 0.5])
    Φ = exp(Matrix(inv(Matrix(Ω)) * S))
    @test symplectic_defect(Φ) < 1e-13
    @test symplectic_defect(Φ, J) > 1e-2               # the wrong structure matrix fails
    Φbad = Φ * Diagonal([1 + 1e-6; ones(5)])
    @test 1e-8 < scaled_symplectic_defect(Φbad) < 1e-5
    P0 = Diagonal([1.0, 2, 3, 4, 5, 6]) |> Matrix
    Ps = propagate_covariance([Φ, Φ], P0, [0.1I(6), 0.1I(6)])
    @test Ps[2] ≈ Φ * (Φ * P0 * Φ' + 0.1I) * Φ' + 0.1I
    e = covariance_error(Ps[2], Ps[2])
    @test e.relative == 0 && e.sigma_position == 0 && e.whitened < 1e-12
    e2 = covariance_error(1.01 * P0, P0)
    @test e2.whitened ≈ 0.01 rtol = 1e-10
    @test e2.sigma_position ≈ sqrt(1.01) - 1 rtol = 1e-10
    @test mahalanobis([1.0, 0, 0, 0, 0, 2], P0) ≈ sqrt(1 + 4 / 6)
    # Double64 arithmetic for a badly conditioned reference
    Pd = Matrix{Double64}(Diagonal([1e20, 1, 1, 1, 1, 1e-10]))
    @test mahalanobis([0, 0, 0, 0, 0, 1e-5], Pd) ≈ 1e-5 / 1e-5 rtol = 1e-12
end
