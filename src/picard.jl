# =============================================================================
# Picard-Chebyshev iteration on one segment, with the variational equations
# =============================================================================
#
# Solves y' = F(y, σ) on [σ₀, σ₁] from y(σ₀) = y₀, together with the STM
# Φ' = (∂F/∂y) Φ, Φ(σ₀) = I. The independent variable σ is physical time or
# Sundman time; the units are those of the vector field. Method: Bai & Junkins
# (J. Astronaut. Sci. 58, 2011) and Junkins, Bani Younes, Woollands & Bai
# (J. Astronaut. Sci. 60, 2013), first-order form:
#
#     Y⁽ᵏ⁺¹⁾ = y₀ + (h/2) A F(Y⁽ᵏ⁾),   h = σ₁ − σ₀,
#
# with A the CGL integration matrix of `chebyshev.jl`. At the fixed point the
# node values satisfy the collocation equations of a Chebyshev-Lobatto
# collocation method, and the STM iterated alongside is the exact derivative of
# that discrete map (linearising the collocation equations gives the
# collocation equations of the variational system).

"""
    PicardResult

A converged Picard-Chebyshev segment.

# Fields
- `σ0`, `σ1`: segment end points of the independent variable.
- `y`, `Φ`: solution and segment STM `∂y(σ₁)/∂y(σ₀)` at `σ₁`.
- `ay`, `aΦ`: Chebyshev coefficients of `dy/dτ` and `dΦ/dτ` on the segment
  (`τ ∈ [-1, 1]`), for dense output with [`segment_eval`](@ref).
- `y0`: the initial value.
- `Y`, `P`: node values of the solution and of the segment STM, usable as the
  initial guess of a later segment (`guess` in [`picard_segment`](@ref)).
- `iterations::Int`: Picard iterations taken.
- `evaluations::Int`: evaluations of the vector field (each one of `F` and
  `∂F/∂y` together).
"""
struct PicardResult{n,T,L}
    σ0::T
    σ1::T
    y0::SVector{n,T}
    y::SVector{n,T}
    Φ::SMatrix{n,n,T,L}
    ay::Vector{SVector{n,T}}
    aΦ::Vector{SMatrix{n,n,T,L}}
    Y::Vector{SVector{n,T}}
    P::Vector{SMatrix{n,n,T,L}}
    iterations::Int
    evaluations::Int
end

"""
    segment_eval(seg::PicardResult, σ) -> (y, Φ)

Dense output of a converged segment at `σ ∈ [σ₀, σ₁]`: the Picard solution is
the polynomial `y(τ) = y₀ + ∫₋₁^τ Σ aₖ Tₖ`, evaluated exactly.
"""
function segment_eval(seg::PicardResult{n,T}, σ::Real) where {n,T}
    τ = clamp(2 * (σ - seg.σ0) / (seg.σ1 - seg.σ0) - 1, -1, 1)
    y = seg.y0 + integral_eval(seg.ay, τ)
    Φ = SMatrix{n,n,T}(I) + integral_eval(seg.aΦ, τ)
    return y, Φ
end

"""
    picard_segment(field, y0, σ0, σ1, nodes::ChebyshevNodes;
                   tol = 1e-14, floor_tol = 1e-12, maxiter = 300) -> PicardResult

Solve one segment by Picard-Chebyshev iteration, with the state and the STM
iterated together. `field(y, σ)` must return `(F, ∂F/∂y)` as an `SVector{n}` and
an `SMatrix{n,n}`.

Initial guess (cold start): `Y⁽⁰⁾(σ) = y₀ + (σ − σ₀) F(y₀, σ₀)` and
`Φ⁽⁰⁾ = I + (σ − σ₀) ∂F/∂y`. With `guess`, a converged segment of the same
degree, the guess is its node values shifted by `y₀ − guess.y0` and its node
STMs (warm start). Either way the first node never changes, so its one
evaluation is reused and each iteration costs `N` evaluations.

Stopping rule (applied to the largest node change of `y`, relative to
`max(1, ‖Y‖∞)`, and of `Φ`, relative to `max(1, ‖Φ‖∞)`):
- converged when both changes are below `tol`; or
- converged at the round-off floor when both are below `floor_tol` and the
  change stopped shrinking (it is no smaller than the previous one).

Throws an error if neither happens within `maxiter` iterations or if the
iteration diverges (a non-finite value, or a change above 1e3). A diverging
segment means it is too long for the local Lipschitz constant (Picard
iteration converges only when `h‖∂F/∂y‖` is small enough).
"""
function picard_segment(field, y0::SVector{n,T}, σ0::Real, σ1::Real, nodes::ChebyshevNodes;
                        tol::Real = 1e-14, floor_tol::Real = 1e-12, maxiter::Integer = 300,
                        guess::Union{Nothing,PicardResult} = nothing) where {n,T}
    N = nodes.N
    h = T(σ1) - T(σ0)
    half_h = h / 2
    σ = [T(σ0) + (T(τ) + 1) * half_h for τ in nodes.τ]
    A = nodes.A
    E = SMatrix{n,n,T}(I)

    F0, J0 = field(y0, σ[1])
    evals = 1
    if guess === nothing
        Y = [y0 + (σ[j] - σ[1]) * F0 for j in 1:N+1]
        P = [E + (σ[j] - σ[1]) * J0 for j in 1:N+1]
    else
        length(guess.Y) == N + 1 || throw(DimensionMismatch("guess has a different degree"))
        Y = [y0 + (guess.Y[j] - guess.y0) for j in 1:N+1]
        P = copy(guess.P)
    end
    G = Vector{SVector{n,T}}(undef, N + 1)
    GΦ = Vector{SMatrix{n,n,T,n * n}}(undef, N + 1)
    G[1] = half_h * F0
    GΦ[1] = half_h * J0
    Ynew = similar(Y)
    Pnew = similar(P)
    δprev = T(Inf)
    for iter in 1:maxiter
        for j in 2:N+1
            Fj, Jj = field(Y[j], σ[j])
            G[j] = half_h * Fj
            GΦ[j] = half_h * (Jj * P[j])
        end
        evals += N
        δy = zero(real(T))
        δΦ = zero(real(T))
        sy = one(real(T))
        sΦ = one(real(T))
        for i in 1:N+1
            accy = zero(SVector{n,T})
            accΦ = zero(SMatrix{n,n,T,n * n})
            for j in 1:N+1
                a = A[i, j]
                a == 0 && continue
                accy += a * G[j]
                accΦ += a * GΦ[j]
            end
            Ynew[i] = y0 + accy
            Pnew[i] = E + accΦ
            δy = max(δy, maximum(abs, Ynew[i] - Y[i]))
            δΦ = max(δΦ, maximum(abs, Pnew[i] - P[i]))
            sy = max(sy, maximum(abs, Ynew[i]))
            sΦ = max(sΦ, maximum(abs, Pnew[i]))
        end
        δ = max(δy / sy, δΦ / sΦ)
        (isfinite(δ) && δ < 1e3) ||
            error("picard_segment: iteration diverged on [$σ0, $σ1] (change $δ at iteration $iter); shorten the segment")
        Y, Ynew = Ynew, Y
        P, Pnew = Pnew, P
        if δ <= tol || (δ <= floor_tol && δ >= δprev)
            ay = _coefficients(nodes, G)
            aΦ = _coefficients(nodes, GΦ)
            return PicardResult{n,T,n * n}(T(σ0), T(σ1), y0, Y[end], P[end], ay, aΦ, copy(Y), copy(P), iter, evals)
        end
        δprev = δ
    end
    error("picard_segment: not converged on [$σ0, $σ1] after $maxiter iterations")
end

# Chebyshev coefficients of node values g (vectors or matrices)
function _coefficients(nodes::ChebyshevNodes, g::AbstractVector)
    M = nodes.M
    return [sum(M[k, j] * g[j] for j in eachindex(g)) for k in axes(M, 1)]
end
