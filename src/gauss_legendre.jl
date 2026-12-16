# =============================================================================
# Gauss-Legendre collocation (implicit Runge-Kutta), fixed step
# =============================================================================
#
# The s-stage Gauss-Legendre method has order 2s and is symplectic for every
# Hamiltonian system (Sanz-Serna 1988; Hairer, Lubich & Wanner, Geometric
# Numerical Integration, 2006, sec. II.1.3 and VI.4). Its variational STM is
# the derivative of the numerical map (Runge-Kutta methods commute with
# linearisation; Bochev & Scovel 1994), so it is symplectic too. The stage
# equations are solved by fixed-point iteration (Hairer et al. 2006,
# sec. VIII.6.1). Units are those of the vector field.

"""
    GaussLegendre(s)

Butcher tableau of the `s`-stage Gauss-Legendre method: nodes `c` (zeros of the
shifted Legendre polynomial on `[0, 1]`), `aᵢⱼ = ∫₀^{cᵢ} ℓⱼ`, `bⱼ = ∫₀¹ ℓⱼ` with
`ℓⱼ` the Lagrange basis on `c`. Computed in 256-bit `BigFloat` (Newton on the
Legendre polynomial, then a Vandermonde solve) and rounded once.
"""
struct GaussLegendre
    s::Int
    c::Vector{Float64}
    b::Vector{Float64}
    A::Matrix{Float64}
end

function GaussLegendre(s::Integer)
    s >= 1 || throw(ArgumentError("need at least one stage"))
    c, b, A = setprecision(BigFloat, 256) do
        x = [_legendre_root(s, k) for k in 1:s]           # on [-1, 1], ascending
        c = (x .+ 1) ./ 2
        V = [c[i]^(k - 1) for i in 1:s, k in 1:s]
        Vint = [c[i]^k / k for i in 1:s, k in 1:s]
        A = Vint / V
        b = vec((BigFloat[1 / k for k in 1:s])' / V)
        c, b, A
    end
    return GaussLegendre(s, Float64.(c), Float64.(b), Float64.(A))
end

Base.show(io::IO, g::GaussLegendre) = print(io, "GaussLegendre(", g.s, " stages, order ", 2g.s, ")")

# k-th root (ascending) of the Legendre polynomial Pₙ, by Newton from the
# Tricomi-type initial guess cos(π (4k − 1)/(4n + 2)), in BigFloat
function _legendre_root(n::Integer, k::Integer)
    x = -cos(BigFloat(π) * (4k - 1) / (4n + 2))
    for _ in 1:100
        p0, p1 = one(x), x
        for m in 2:n
            p0, p1 = p1, ((2m - 1) * x * p1 - (m - 1) * p0) / m
        end
        dp = n * (x * p1 - p0) / (x^2 - 1)
        Δ = p1 / dp
        x -= Δ
        abs(Δ) < eps(x) * 4 && return x
    end
    error("_legendre_root: Newton did not converge for n = $n, k = $k")
end

"""
    gl_step(field, y0, σ0, h, gl::GaussLegendre; tol = 1e-15, floor_tol = 1e-12, maxiter = 100)
        -> (y1, Φ1, iterations, evaluations)

One Gauss-Legendre step of size `h` for `y' = F(y, σ)` with its STM: stage
values `Yᵢ = y₀ + h Σⱼ aᵢⱼ F(Yⱼ)` and `Φᵢ = I + h Σⱼ aᵢⱼ ∂F/∂y(Yⱼ) Φⱼ`, solved by
fixed-point iteration from `Yᵢ = y₀`, `Φᵢ = I`. `field(y, σ)` returns
`(F, ∂F/∂y)`. Same stopping rule as [`picard_segment`](@ref); throws if the
iteration diverges or does not converge in `maxiter` iterations. Each iteration
costs `s` evaluations; the update `y₁ = y₀ + h Σ bⱼ F(Yⱼ)` reuses the last
iteration's derivatives, so it costs none (Hairer et al. 2006, sec. VIII.6).
"""
function gl_step(field, y0::SVector{n,T}, σ0::Real, h::Real, gl::GaussLegendre;
                 tol::Real = 1e-15, floor_tol::Real = 1e-12, maxiter::Integer = 100) where {n,T}
    s = gl.s
    E = SMatrix{n,n,T}(I)
    Y = fill(y0, s)
    P = fill(E, s)
    F = Vector{SVector{n,T}}(undef, s)
    G = Vector{SMatrix{n,n,T,n * n}}(undef, s)
    δprev = T(Inf)
    evals = 0
    for iter in 1:maxiter
        for j in 1:s
            Fj, Jj = field(Y[j], σ0 + gl.c[j] * h)
            F[j] = Fj
            G[j] = Jj * P[j]
        end
        evals += s
        δy = zero(real(T)); δΦ = zero(real(T))
        sy = one(real(T)); sΦ = one(real(T))
        for i in 1:s
            Yi = y0 + h * sum(gl.A[i, j] * F[j] for j in 1:s)
            Pi = E + h * sum(gl.A[i, j] * G[j] for j in 1:s)
            δy = max(δy, maximum(abs, Yi - Y[i])); δΦ = max(δΦ, maximum(abs, Pi - P[i]))
            sy = max(sy, maximum(abs, Yi)); sΦ = max(sΦ, maximum(abs, Pi))
            Y[i] = Yi
            P[i] = Pi
        end
        δ = max(δy / sy, δΦ / sΦ)
        (isfinite(δ) && δ < 1e3) || error("gl_step: fixed-point iteration diverged (step $h); reduce the step")
        if δ <= tol || (δ <= floor_tol && δ >= δprev)
            # update with the stage derivatives of the last iteration, which
            # differ from those of the converged stages by the change δ
            y1 = y0 + h * sum(gl.b[j] * F[j] for j in 1:s)
            Φ1 = E + h * sum(gl.b[j] * G[j] for j in 1:s)
            return y1, Φ1, iter, evals
        end
        δprev = δ
    end
    error("gl_step: fixed-point iteration not converged after $maxiter iterations")
end

"""
    gl_propagate(field, y0, σ_end, nsteps, gl::GaussLegendre; kwargs...)
        -> (y, Φ, evaluations)

`nsteps` equal Gauss-Legendre steps from `σ = 0` to `σ_end`, with the STM
composed step by step. For test problems in physical time.
"""
function gl_propagate(field, y0::SVector{n,T}, σ_end::Real, nsteps::Integer, gl::GaussLegendre; kwargs...) where {n,T}
    h = σ_end / nsteps
    y, Φ = y0, SMatrix{n,n,T}(I)
    evals = 0
    for k in 0:nsteps-1
        y, Φk, _, e = gl_step(field, y, k * h, h, gl; kwargs...)
        Φ = Φk * Φ
        evals += e
    end
    return y, Φ, evals
end

"""
    gl_poincare_propagate(field::PoincareField, x0, t_out, h, gl; kwargs...)
        -> (Propagation, extended_defect)

Symplectic propagation of the CR3BP: Gauss-Legendre with fixed steps `h` in
Sundman time `s`, applied to the Poincaré-transformed Hamiltonian in extended
canonical coordinates `z = [q; p; t; pₜ]`. Each interval `[tₖ₋₁, tₖ]` starts
afresh from `z = [T x(tₖ₋₁); tₖ₋₁; −H(x(tₖ₋₁))]` with the extended STM `Ψ = I`.

The last step of each interval is shortened so that it lands on `tₖ`: the step
that would pass `tₖ` is the first trial and its length is corrected by the
secant method (every trial is a full Gauss-Legendre step, counted in the
evaluations). That step is still a symplectic map of the extended space.

Fixed-time STM of an interval: with `Ψ = ∂z(s)/∂z(0)` and `pₜ(0) = −H(x(tₖ₋₁))`,
the columns with respect to the canonical initial state are
`Ψ₆ = Ψ[:, 1:6] − Ψ[:, 8] ∇Hᵀ`, and the STM at fixed time is
`Ψ₆[1:6, :] − (z'/g) Ψ₆[7, :]`, mapped to `[r; v]` by `T⁻¹ (·) T` with `T` from
[`canonical_transform`](@ref).

`extended_defect` holds the scaled defect `‖ΨᵀJₑΨ − Jₑ‖₂ / ‖Ψ‖₂²` of each
interval, with `Jₑ` from [`extended_symplectic_form`](@ref): the structure the
method preserves exactly, to round-off.
The fixed-time STM is not exactly symplectic, because the projection uses the
vector field at the end point rather than the derivative of the numerical map
(Hairer et al. 2006, sec. VIII.2).
"""
function gl_poincare_propagate(field::PoincareField, x0::SVector{6,T}, t_out::AbstractVector, h::Real,
                               gl::GaussLegendre; kwargs...) where {T}
    _check_outputs(t_out)
    h > 0 || throw(ArgumentError("h must be positive"))
    μ = field.μ
    Tc = SMatrix{6,6,T}(canonical_transform())
    Tinv = SMatrix{6,6,T}(inv(canonical_transform()))
    Je = SMatrix{8,8,T}(extended_symplectic_form())
    xs, steps, defects = SVector{6,T}[], SMatrix{6,6,T,36}[], Float64[]
    evals = iters = nsteps = 0
    x = x0
    t0 = zero(T)
    for tk in t_out
        zc = Tc * x
        ∇H = _grad_hamiltonian(zc, μ)
        z = vcat(zc, SVector(T(t0), -cr3bp_hamiltonian(zc, μ)))
        Ψ = SMatrix{8,8,T}(I)
        s = zero(T)
        # regular steps until one would pass tk; that step is the first secant trial
        local z1, Ψ1
        while true
            z1, Ψ1, it, e = gl_step(field, z, s, h, gl; kwargs...)
            evals += e; iters += it
            z1[7] < tk || break
            z, Ψ, s = z1, Ψ1 * Ψ, s + h
            nsteps += 1
        end
        # landing step: secant on the step length so that t(z1) = tk
        h0, r0 = zero(T), z[7] - tk
        h1, r1 = T(h), z1[7] - tk
        for _ in 1:30
            abs(r1) <= 4 * eps(T(tk)) && break
            h0, h1, r0 = h1, h1 - r1 * (h1 - h0) / (r1 - r0), r1
            z1, Ψ1, it, e = gl_step(field, z, s, h1, gl; kwargs...)
            evals += e; iters += it
            r1 = z1[7] - tk
        end
        abs(r1) <= 1e3 * eps(T(tk)) || error("gl_poincare_propagate: landing on t = $tk failed (residual $r1)")
        z, Ψ, s = z1, Ψ1 * Ψ, s + h1
        nsteps += 1
        # fixed-time STM of the interval
        Ψ6 = Ψ[:, SVector{6}(1:6)] - Ψ[:, 8] * ∇H'
        dz, _ = field(z, s)
        zdot = SVector{6,T}(ntuple(i -> dz[i] / dz[7], 6))
        Φc = Ψ6[SVector{6}(1:6), :] - zdot * Ψ6[7, :]'
        x = Tinv * SVector{6,T}(ntuple(i -> z[i], 6))
        push!(xs, x)
        push!(steps, Tinv * Φc * Tc)
        push!(defects, scaled_symplectic_defect(Ψ, Je))
        t0 = T(tk)
    end
    return Propagation(t_out, xs, steps, evals, iters, nsteps), defects
end

# ∇H in canonical coordinates [q; p]
function _grad_hamiltonian(z::SVector{6,T}, μ::Real) where {T}
    q = SVector{3,T}(z[1], z[2], z[3])
    p = SVector{3,T}(z[4], z[5], z[6])
    d1 = SVector{3,T}(q[1] + μ, q[2], q[3])
    d2 = SVector{3,T}(q[1] - 1 + μ, q[2], q[3])
    ∇U = -((1 - μ) / sqrt(sum(abs2, d1))^3) * d1 - (μ / sqrt(sum(abs2, d2))^3) * d2
    W = SMatrix{3,3,T}(W_ROT)
    return vcat(W * p - ∇U, p - W * q)
end

"""
    extended_symplectic_form() -> SMatrix{8,8}

Structure matrix of the extended canonical coordinates `[q; p; t; pₜ]` of
[`PoincareField`](@ref): block-diagonal `J₆` for `(q, p)` and `[0 1; −1 0]`
for the conjugate pair `(t, pₜ)`.
"""
function extended_symplectic_form()
    Je = zeros(8, 8)
    Je[1:6, 1:6] = symplectic_form_canonical(6)
    Je[7, 8] = 1.0
    Je[8, 7] = -1.0
    return SMatrix{8,8,Float64}(Je)
end
