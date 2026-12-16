# =============================================================================
# The study setup: the 9:2 NRHO and published uncertainty levels
# =============================================================================
#
# Units: nondimensional Earth-Moon CR3BP (HaloKeeping.SYSTEM, built from the
# constants of OrbitalMechanics.jl), rotating frame, x = [r; v].

"""
    NRHOCase

The propagation case of the studies.

# Fields
- `μ::Float64`: Earth-Moon mass ratio.
- `x0::SVector{6,Float64}`: initial state, at apolune on the xz-plane.
- `period::Float64`: nondimensional period of the 9:2 NRHO (two synodic
  months divided by nine).
- `P0::Matrix{Float64}`: navigation covariance at `x0`.
- `q::Float64`: power spectral density of the white process-noise
  acceleration per axis (nondimensional).
"""
struct NRHOCase
    μ::Float64
    x0::SVector{6,Float64}
    period::Float64
    P0::Matrix{Float64}
    q::Float64
end

"""
    nrho_case(; navigation = :low) -> NRHOCase

The southern 9:2 L2 NRHO converged by multiple shooting in HaloKeeping.jl
(`reference_orbit()`, Vern9 at 1e-13; perilune radius 3249 km, apolune
71 222 km; largest Floquet multiplier −2.19), started at apolune.

Navigation covariance: Davis et al. (AAS 17-269, 2017, p. 9, Table 1), 3σ of
1 km and 1 cm/s (`:low`), 10 km and 10 cm/s (`:medium`) or 100 km and
100 cm/s (`:high`), read per axis as in `HaloKeeping.davis2017_navigation`
(per-axis 1σ = a third of each value), isotropic and uncorrelated.

Process noise: the SRP-mismodelling equivalent of Davis et al. (2017, p. 10,
Table 4), 3.0444e-16 m²/s³ per axis, from `HaloKeeping.davis2017_srp_process_noise`.
"""
function nrho_case(; navigation::Symbol = :low)
    ref = HaloKeeping.reference_orbit()
    nav = HaloKeeping.davis2017_navigation(navigation)
    σr, σv = nav.σ_r, nav.σ_v
    P0 = Matrix(Diagonal([σr^2, σr^2, σr^2, σv^2, σv^2, σv^2]))
    q = HaloKeeping.davis2017_srp_process_noise().q
    return NRHOCase(ref.system.μ, ref.states[1], ref.period, P0, q)
end

"""
    process_noise(case, states) -> Vector{Matrix{Float64}}

Discrete process-noise covariance of each revolution, `Qₖ = ∫ Φ(tₖ, τ) B q Bᵀ Φᵀ dτ`
over one period starting from `states[k]` (the reference trajectory at the
start of revolution `k`), with `B = [0; I]`. Computed by
`HaloKeeping.process_noise_cov` (Vern9 at 1e-13); the same matrices are used
for every integrator, so they enter the comparisons as a fixed input.
"""
function process_noise(case::NRHOCase, states::AbstractVector)
    noise = HaloKeeping.ProcessNoise(case.q)
    return [Matrix(HaloKeeping.process_noise_cov(noise, SVector{6,Float64}(Float64.(x)), case.period))
            for x in states]
end
