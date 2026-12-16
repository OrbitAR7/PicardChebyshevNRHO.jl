# =============================================================================
# Vector fields and symplectic forms
# =============================================================================
#
# CR3BP: nondimensional Earth-Moon units, rotating frame, x = [r; v] with r
# measured from the barycentre; the Moon sits at (1 − μ, 0, 0). The equations
# of motion and their Jacobian are those of OrbitalMechanics.jl (`cr3bp_eom`,
# `cr3bp_jacobian`), the same as HaloKeeping.jl uses.
#
# Canonical coordinates: the momentum conjugate to r in the rotating frame is
# p = v + ω × r with ω = ẑ, so p = v + W r with W = [0 −1 0; 1 0 0; 0 0 0], and
#
#     H(r, p) = ½|p|² − pᵀ W r − U(r),   U = (1 − μ)/r₁ + μ/r₂,
#
# with H = −C/2 for the Jacobi constant C (Szebehely, Theory of Orbits, 1967,
# ch. 1; the derivation is in docs/derivations.md).
#
# Sundman time s: dt = g ds with g = r₂^α, r₂ the distance from the Moon
# (Sundman 1912; for α = 1 in the two-body problem s is proportional to the
# eccentric anomaly).

const W_ROT = @SMatrix [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 0.0]

"""
    moon_distance_nd(r, μ) -> distance

Distance from the Moon at `(1 − μ, 0, 0)` of the position `r` (first three
components of a rotating-frame state), nondimensional.
"""
moon_distance_nd(r::AbstractVector, μ::Real) = sqrt((r[1] - 1 + μ)^2 + r[2]^2 + r[3]^2)

"""
    CR3BPField(μ)

The CR3BP in physical time: `field(x, t) = (f(x), ∂f/∂x)` for the rotating-frame
state `x = [r; v]` (nondimensional). Wraps `OrbitalMechanics.cr3bp_eom` and
`cr3bp_jacobian`.
"""
struct CR3BPField
    μ::Float64
end
(c::CR3BPField)(x::SVector{6}, t) = (cr3bp_eom(x, c.μ), cr3bp_jacobian(x, c.μ))

"""
    SundmanField(μ, α = 1.0)

The CR3BP in Sundman time `s`, `dt = g ds`, `g = r₂^α`: the state is
`y = [r; v; t]` (7 components) and

    y' = g(r) [f(x); 1],    ∂y'/∂y = [g ∂f/∂x + f ∇gᵀ   0;  ∇gᵀ   0],

with `∇g = α r₂^{α−2} (r − r_Moon)` padded with zeros for `v`. Autonomous, so
the second argument (`s`) is ignored. Not a Hamiltonian vector field: use
[`PoincareField`](@ref) for a symplectic integrator.
"""
struct SundmanField
    μ::Float64
    α::Float64
end
SundmanField(μ::Real) = SundmanField(μ, 1.0)

function (c::SundmanField)(y::SVector{7,T}, s) where {T}
    x = SVector{6,T}(y[1], y[2], y[3], y[4], y[5], y[6])
    f = cr3bp_eom(x, c.μ)
    J = cr3bp_jacobian(x, c.μ)
    d = SVector{3,T}(x[1] - 1 + c.μ, x[2], x[3])
    r2 = sqrt(sum(abs2, d))
    g = r2^c.α
    ∇g = c.α * r2^(c.α - 2) * d
    ∇g6 = SVector{6,T}(∇g[1], ∇g[2], ∇g[3], 0, 0, 0)
    dy = vcat(g * f, SVector(g))
    top = g * J + f * ∇g6'
    Jy = vcat(hcat(top, zero(SVector{6,T})), hcat(∇g6', zero(SMatrix{1,1,T})))
    return dy, Jy
end

"""
    cr3bp_hamiltonian(z, μ) -> H

`H = ½|p|² − pᵀ W q − U(q)` for the canonical rotating-frame state
`z = [q; p]` (nondimensional). Equal to `−C/2` for the Jacobi constant `C` of
`OrbitalMechanics.jacobi_constant` at the same point.
"""
function cr3bp_hamiltonian(z::AbstractVector, μ::Real)
    q = SVector(z[1], z[2], z[3])
    p = SVector(z[4], z[5], z[6])
    r1 = sqrt((q[1] + μ)^2 + q[2]^2 + q[3]^2)
    r2 = sqrt((q[1] - 1 + μ)^2 + q[2]^2 + q[3]^2)
    return sum(abs2, p) / 2 - p' * (W_ROT * q) - (1 - μ) / r1 - μ / r2
end

"""
    canonical_transform() -> SMatrix{6,6}

`T` with `[q; p] = T [r; v]` in the rotating frame: `T = [I 0; W I]`,
`W r = ẑ × r`. Its inverse is `[I 0; −W I]`.
"""
canonical_transform() = vcat(hcat(SMatrix{3,3}(1.0I), zero(SMatrix{3,3})), hcat(W_ROT, SMatrix{3,3}(1.0I)))

"""
    symplectic_form_canonical(n = 6) -> SMatrix{n,n}

The standard symplectic matrix `J = [0 I; −I 0]` of size `n` (even), for
canonical coordinates `[q; p]`.
"""
function symplectic_form_canonical(n::Integer = 6)
    iseven(n) || throw(ArgumentError("n must be even"))
    m = n ÷ 2
    return SMatrix{n,n,Float64}([zeros(m, m) I(m); -I(m) zeros(m, m)])
end

"""
    symplectic_form_rv() -> SMatrix{6,6}

The structure matrix of the rotating-frame CR3BP in position-velocity
coordinates: `Ω = Tᵀ J T = [W − Wᵀ  I; −I  0]` with `T` from
[`canonical_transform`](@ref). Every exact STM satisfies `Φᵀ Ω Φ = Ω`. The same
matrix as `LiouvilleMixtures.symplectic_form(CR3BP)`.
"""
function symplectic_form_rv()
    T = canonical_transform()
    return T' * symplectic_form_canonical(6) * T
end

"""
    PoincareField(μ, α = 1.0)

The CR3BP Hamiltonian after a Poincaré time transformation, for symplectic
integration in Sundman time (Hairer, Lubich & Wanner, Geometric Numerical
Integration, 2nd ed., 2006, sec. VIII.2). Extended canonical state
`z = [q; p; t; pₜ]` (8 components), Hamiltonian `K = g(q) (H(q, p) + pₜ)`,
`g = r₂^α`, so

    q' = g H_p,  p' = −g H_q − (H + pₜ) ∇g,  t' = g,  pₜ' = 0.

On `pₜ = −H(z₀)` the flow is the CR3BP flow with `dt = g ds`. `field(z, s)`
returns `(z', ∂z'/∂z)` with the Jacobian written out analytically (tested
against automatic differentiation).
"""
struct PoincareField
    μ::Float64
    α::Float64
end
PoincareField(μ::Real) = PoincareField(μ, 1.0)

function (c::PoincareField)(z::SVector{8,T}, s) where {T}
    μ, α = c.μ, c.α
    q = SVector{3,T}(z[1], z[2], z[3])
    p = SVector{3,T}(z[4], z[5], z[6])
    pt = z[8]
    d1 = SVector{3,T}(q[1] + μ, q[2], q[3])
    d2 = SVector{3,T}(q[1] - 1 + μ, q[2], q[3])
    r1 = sqrt(sum(abs2, d1))
    r2 = sqrt(sum(abs2, d2))
    m1, m2 = 1 - μ, μ
    ∇U = -(m1 / r1^3) * d1 - (m2 / r2^3) * d2
    E3 = SMatrix{3,3,T}(I)
    ∇²U = m1 * (3 * d1 * d1' / r1^5 - E3 / r1^3) + m2 * (3 * d2 * d2' / r2^5 - E3 / r2^3)
    W = SMatrix{3,3,T}(W_ROT)
    Hp = p - W * q
    Hq = W * p - ∇U
    H = sum(abs2, p) / 2 - p' * (W * q) - m1 / r1 - m2 / r2
    Eh = H + pt
    g = r2^α
    ∇g = α * r2^(α - 2) * d2
    ∇²g = α * r2^(α - 2) * E3 + α * (α - 2) * r2^(α - 4) * d2 * d2'

    dq = g * Hp
    dp = -g * Hq - Eh * ∇g
    dz = vcat(dq, dp, SVector(g, zero(T)))

    # Hessian blocks of H: H_pp = I, H_pq = −W, H_qp = W, H_qq = −∇²U
    Jqq = Hp * ∇g' - g * W
    Jqp = g * E3
    Jpq = -(Hq * ∇g' - g * ∇²U) - (∇g * Hq' + Eh * ∇²g)
    Jpp = -g * W - ∇g * Hp'
    Z3 = zero(SMatrix{3,3,T})
    z3 = zero(SVector{3,T})
    o = zero(T)
    Jac = vcat(hcat(Jqq, Jqp, z3, z3),
               hcat(Jpq, Jpp, z3, -∇g),
               hcat(∇g', z3', SMatrix{1,2,T}(o, o)),
               SMatrix{1,8,T}(ntuple(_ -> o, 8)))
    return dz, Jac
end

"""
    KeplerField(μ)

Two-body problem, inertial Cartesian `x = [r; v]` in units with gravitational
parameter `μ`: `f = [v; −μ r/|r|³]`, `∂f/∂x = [0 I; μ(3 r̂ r̂ᵀ − I)/|r|³ 0]`.
`(r, v)` are canonical, so the structure matrix is `J`.
"""
struct KeplerField
    μ::Float64
end

function (c::KeplerField)(x::SVector{6,T}, t) where {T}
    r = SVector{3,T}(x[1], x[2], x[3])
    v = SVector{3,T}(x[4], x[5], x[6])
    ρ = sqrt(sum(abs2, r))
    a = -(c.μ / ρ^3) * r
    G = (c.μ / ρ^3) * (3 * r * r' / ρ^2 - SMatrix{3,3,T}(I))
    Z = zero(SMatrix{3,3,T})
    return vcat(v, a), vcat(hcat(Z, SMatrix{3,3,T}(I)), hcat(G, Z))
end
