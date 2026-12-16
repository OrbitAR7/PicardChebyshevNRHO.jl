using HaloKeeping: to_km, from_km, from_mm_per_s

# The 9:2 NRHO from HaloKeeping.jl, built once. Reference: Vern9 in Double64 at
# 1e-26 over two revolutions (agrees with 1e-24 to below 1e-18).
const CASE = nrho_case()
const T92 = CASE.period
const X0 = CASE.x0
const TOUT = [T92, 2T92]
const TRUTH = vern9_propagate(SVector{6,Double64}(X0), TOUT, CASE.μ; tol = 1e-26)
const XT = [Float64.(x) for x in TRUTH.states]
const ΦT = [Float64.(Φ) for Φ in TRUTH.stms]
relΦ(p, k) = opnorm(p.stms[k] - ΦT[k]) / opnorm(ΦT[k])

# Tolerances: one revolution of a Float64 method near its round-off floor
# leaves ~1e-15 in the state and ~1e-12 relative in the STM; the second
# revolution multiplies the state error by up to |λmax| ≈ 2.2, and the
# relative STM error of the product Φ₂Φ₁ by up to ‖Φ₂‖‖Φ₁‖/‖Φ₂Φ₁‖ ≈ 7.
function check_accuracy(p; state = 1e-13, stm = 1e-11)
    @test norm(p.states[1] - XT[1]) < state
    @test norm(p.states[2] - XT[2]) < 3state
    @test relΦ(p, 1) < stm
    @test relΦ(p, 2) < 10stm
end

@testset "9:2 NRHO against the Double64 reference" begin
    @testset "case" begin
        @test norm(XT[1] - X0) < 1e-10                         # the reference closes
        @test to_km(moon_distance_nd(X0, CASE.μ)) ≈ 71222 rtol = 1e-4
        @test sqrt(CASE.P0[1, 1]) ≈ from_km(1 / 3) && sqrt(CASE.P0[4, 4]) ≈ from_mm_per_s(10 / 3)
        @test scaled_symplectic_defect(TRUTH.stms[end]) < 1e-26   # in Double64
        Q = process_noise(CASE, XT[1:1])[1]
        @test issymmetric(Q) || Q ≈ Q'
        @test all(>(0), eigvals(Symmetric(Q)))
    end
    @testset "Vern9 (Float64)" begin
        p = vern9_propagate(X0, TOUT, CASE.μ; tol = 1e-13)
        check_accuracy(p)
        @test p.evaluations > 0 && p.iterations == 0
        @test p.stms[2] ≈ p.step_stms[2] * p.step_stms[1]
    end
    @testset "MCPI, uniform segments" begin
        p = mcpi_propagate(CR3BPField(CASE.μ), X0, TOUT, range(0, 1, length = 101), ChebyshevNodes(30))
        check_accuracy(p)
        @test scaled_symplectic_defect(p.step_stms[1]) < 1e-13
    end
    sf = SundmanField(CASE.μ)
    @testset "MCPI, segments equally spaced in Sundman time" begin
        sched = sundman_boundaries(sf, X0, T92, 20) ./ T92
        @test issorted(sched) && sched[1] == 0 && sched[end] == 1
        # the orbit is symmetric about perilune, and so is the schedule;
        # segments are shortest there
        @test diff(sched) ≈ reverse(diff(sched)) rtol = 1e-8
        @test diff(sched)[10] < diff(sched)[1] / 5
        cold = mcpi_propagate(CR3BPField(CASE.μ), X0, TOUT, sched, ChebyshevNodes(30))
        warm = mcpi_propagate(CR3BPField(CASE.μ), X0, TOUT, sched, ChebyshevNodes(30); warm = true)
        check_accuracy(cold)
        check_accuracy(warm)
        @test warm.evaluations < cold.evaluations
    end
    @testset "MCPI on the Sundman-transformed equations" begin
        S = sundman_period(sf, X0, T92)
        @test 16 < S < 17
        cold = mcpi_sundman_propagate(sf, X0, TOUT, S / 20, ChebyshevNodes(30))
        warm = mcpi_sundman_propagate(sf, X0, TOUT, S / 20, ChebyshevNodes(30); warm = true)
        check_accuracy(cold)
        check_accuracy(warm)
        @test warm.evaluations < cold.evaluations
        # the fixed-time STM matches central differences of the propagation
        # (step 1e-7: truncation ~1e-14 ‖∂³x‖, round-off ~1e-16/1e-7)
        h = 1e-7
        prop(x) = mcpi_sundman_propagate(sf, x, [T92], S / 20, ChebyshevNodes(30)).states[1]
        Φfd = hcat([(prop(X0 + h * I[1:6, j]) - prop(X0 - h * I[1:6, j])) / 2h for j in 1:6]...)
        @test opnorm(Φfd - cold.stms[1]) / opnorm(cold.stms[1]) < 1e-7
    end
    @testset "Sundman exponents other than 1" begin
        # dt = r₂^α ds with α = 1.5 and 2: same accuracy with suitable segments,
        # and the extended-space Gauss-Legendre map stays symplectic
        for α in (1.5, 2.0)
            sfα = SundmanField(CASE.μ, α)
            Sα = sundman_period(sfα, X0, T92)
            p = mcpi_sundman_propagate(sfα, X0, TOUT, Sα / 20, ChebyshevNodes(30))
            check_accuracy(p)
            g, ext = gl_poincare_propagate(PoincareField(CASE.μ, α), X0, [T92], Sα / 40, GaussLegendre(8))
            @test norm(g.states[1] - XT[1]) < 1e-12
            @test all(<(1e-14), ext)
        end
    end
    @testset "Gauss-Legendre with the Poincaré time transformation" begin
        S = sundman_period(sf, X0, T92)
        p, ext = gl_poincare_propagate(PoincareField(CASE.μ), X0, TOUT, S / 40, GaussLegendre(8))
        check_accuracy(p; stm = 1e-12)
        @test all(<(1e-14), ext)          # scaled defect: symplectic in the extended space to round-off
        @test scaled_symplectic_defect(p.step_stms[1]) < 1e-13
        # with a lower order the extended map stays symplectic while the
        # fixed-time STM picks up a defect, still well below its own error
        p4, ext4 = gl_poincare_propagate(PoincareField(CASE.μ), X0, [T92], S / 40, GaussLegendre(4))
        @test all(<(1e-14), ext4)
        @test scaled_symplectic_defect(p4.stms[1]) > 1e-13
        @test relΦ(p4, 1) > 10 * scaled_symplectic_defect(p4.stms[1])
    end
    @testset "covariance measures on the NRHO" begin
        p = vern9_propagate(X0, TOUT, CASE.μ; tol = 1e-10)
        Q = process_noise(CASE, [X0, XT[1]])
        Pt = propagate_covariance(TRUTH.step_stms, CASE.P0, Q)
        Pm = propagate_covariance(p.step_stms, CASE.P0, Q)
        e = covariance_error(Pm[2], Pt[2])
        @test e.relative < 1e-7 && e.whitened < 1e-6
        @test mahalanobis(p.states[2] - XT[2], Pt[2]) < 1e-5
    end
    @testset "outputs" begin
        @test_throws ArgumentError vern9_propagate(X0, [T92, T92 / 2], CASE.μ)
        @test_throws ArgumentError mcpi_propagate(CR3BPField(CASE.μ), X0, [T92], [0.0, 0.5], ChebyshevNodes(8))
    end
end
