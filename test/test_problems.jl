import OrbitalMechanics
import LiouvilleMixtures
using HaloKeeping: SYSTEM

const μEM = SYSTEM.μ
# a state near the 9:2 NRHO perilune and one near apolune (rotating frame)
const X_PERI = SVector(1.0198, 0.0, 0.0080, 0.0, -1.51, 0.0)
const X_APO = SVector(1.0220282134547962, 0.0, -0.18210139365925737, 0.0, -0.10327094636568539, 0.0)

@testset "vector fields and structure matrices" begin
    @testset "CR3BP field wraps OrbitalMechanics" begin
        f, J = CR3BPField(μEM)(X_APO, 0.0)
        @test f == OrbitalMechanics.cr3bp_eom(X_APO, μEM)
        @test J ≈ ForwardDiff.jacobian(x -> OrbitalMechanics.cr3bp_eom(SVector{6}(x), μEM), Vector(X_APO)) rtol = 1e-12
    end
    @testset "Sundman field" begin
        for α in (1.0, 1.5), x in (X_PERI, X_APO)
            sf = SundmanField(μEM, α)
            y = vcat(x, SVector(0.3))
            dy, Jy = sf(y, 0.0)
            g = moon_distance_nd(x, μEM)^α
            @test dy[1:6] ≈ g * OrbitalMechanics.cr3bp_eom(x, μEM)
            @test dy[7] ≈ g
            Jad = ForwardDiff.jacobian(u -> sf(SVector{7}(u), 0.0)[1], Vector(y))
            @test Jy ≈ Jad rtol = 1e-11
        end
    end
    @testset "Hamiltonian, momenta and Ω" begin
        Tc = canonical_transform()
        z = Tc * X_APO
        @test z[4:6] ≈ X_APO[4:6] + SVector(-X_APO[2], X_APO[1], 0.0)     # p = v + ẑ × r
        @test cr3bp_hamiltonian(z, μEM) ≈ -OrbitalMechanics.jacobi_constant(X_APO, μEM) / 2 rtol = 1e-14
        Ω = symplectic_form_rv()
        @test Ω ≈ LiouvilleMixtures.symplectic_form(LiouvilleMixtures.CR3BP(SYSTEM))
        @test Ω ≈ -Ω'
        J8 = extended_symplectic_form()
        @test J8 ≈ -J8' && J8^2 ≈ -I
    end
    @testset "Poincaré-transformed field" begin
        Tc = canonical_transform()
        for α in (1.0, 1.5), x in (X_PERI, X_APO)
            pf = PoincareField(μEM, α)
            zc = Tc * x
            z = vcat(zc, SVector(0.7, -cr3bp_hamiltonian(zc, μEM)))
            dz, Jz = pf(z, 0.0)
            g = moon_distance_nd(x, μEM)^α
            # on pₜ = −H the transformed flow is g times the CR3BP flow
            @test inv(Tc) * dz[1:6] / g ≈ OrbitalMechanics.cr3bp_eom(x, μEM) rtol = 1e-12
            @test dz[7] ≈ g && dz[8] == 0
            Jad = ForwardDiff.jacobian(u -> pf(SVector{8}(u), 0.0)[1], Vector(z))
            @test Jz ≈ Jad rtol = 1e-11
            # a Hamiltonian vector field: J8 ∂F is symmetric
            J8 = extended_symplectic_form()
            @test J8 * Jz ≈ (J8 * Jz)' rtol = 1e-12
        end
    end
    @testset "Kepler field" begin
        x = kepler_periapsis(0.3)
        f, J = KeplerField(1.0)(x, 0.0)
        @test J ≈ ForwardDiff.jacobian(u -> KeplerField(1.0)(SVector{6}(u), 0.0)[1], Vector(x)) rtol = 1e-13
    end
end
