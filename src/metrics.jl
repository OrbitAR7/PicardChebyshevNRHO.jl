# =============================================================================
# Error measures: symplectic defect and covariance errors
# =============================================================================
#
# Matrices are in rotating-frame [r; v] coordinates (nondimensional) unless a
# structure matrix for another coordinate set is passed.

_opnorm64(M) = opnorm(Matrix{Float64}(Float64.(M)))

"""
    symplectic_defect(Φ, Ω = symplectic_form_rv()) -> Float64

`‖Φᵀ Ω Φ − Ω‖₂`, the departure of `Φ` from the symplectic group of `Ω`. Zero
for an exact STM of a Hamiltonian flow. Computed in the arithmetic of `Φ`, so
for a `Float64` matrix the round-off floor is about `eps ‖Φ‖₂²`.
"""
symplectic_defect(Φ::AbstractMatrix, Ω::AbstractMatrix = symplectic_form_rv()) =
    _opnorm64(Φ' * Ω * Φ - Ω)

"""
    scaled_symplectic_defect(Φ, Ω = symplectic_form_rv()) -> Float64

`‖Φᵀ Ω Φ − Ω‖₂ / ‖Φ‖₂²`: the defect relative to the size of the terms that
cancel in it. On an unstable orbit `‖Φ‖` grows exponentially and the absolute
defect with it; the scaled defect is the relative accuracy of the structure.
"""
scaled_symplectic_defect(Φ::AbstractMatrix, Ω::AbstractMatrix = symplectic_form_rv()) =
    symplectic_defect(Φ, Ω) / _opnorm64(Φ)^2

"""
    propagate_covariance(step_stms, P0, Q) -> Vector{Matrix}

Linear covariance through successive intervals: `Pₖ = Φₖ Pₖ₋₁ Φₖᵀ + Qₖ` with
`Φₖ = Φ(tₖ, tₖ₋₁)`. `Q` is a vector of process-noise covariances, one per
interval, or `nothing` for none. Computed in the arithmetic of the STMs
promoted with `P0`.
"""
function propagate_covariance(steps::AbstractVector, P0::AbstractMatrix, Q = nothing)
    R = promote_type(eltype(eltype(steps)), eltype(P0))
    P = Matrix{R}(P0)
    out = Matrix{R}[]
    for k in eachindex(steps)
        Φ = Matrix{R}(steps[k])
        P = Φ * P * Φ'
        Q === nothing || (P += Matrix{R}(Q[k]))
        P = (P + P') / 2
        push!(out, P)
    end
    return out
end

"""
    covariance_error(P, Pref) -> NamedTuple

Errors of the covariance `P` against `Pref`, both in the arithmetic of `Pref`
(use `Double64`: after many revolutions `Pref` is badly conditioned):

- `relative`: `‖P − Pref‖₂ / ‖Pref‖₂`, dominated by the largest (unstable)
  direction.
- `sigma_position`: relative error of the RSS position σ, `√tr Pᵣᵣ`.
- `whitened`: `‖L⁻¹ P L⁻ᵀ − I‖₂` with `Pref = L Lᵀ`, the relative error in
  every direction, including those in which `Pref` is smallest.
"""
function covariance_error(P::AbstractMatrix, Pref::AbstractMatrix{R}) where {R}
    Pr = Matrix{R}(Pref)
    Pm = Matrix{R}(R.(P))
    rel = _opnorm64(Pm - Pr) / _opnorm64(Pr)
    σ = sqrt(sum(Pm[i, i] for i in 1:3))
    σref = sqrt(sum(Pr[i, i] for i in 1:3))
    L = cholesky(Symmetric(Pr)).L
    Wd = L \ Pm / L' - I
    return (relative = rel, sigma_position = Float64(abs(σ - σref) / σref), whitened = _opnorm64(Wd))
end

"""
    mahalanobis(δx, Pref) -> Float64

`√(δxᵀ Pref⁻¹ δx)` in the arithmetic of `Pref`: how many standard deviations of
the propagated uncertainty a state error `δx` (here the integrator's) amounts
to, in the direction in which it lies.
"""
function mahalanobis(δx::AbstractVector, Pref::AbstractMatrix{R}) where {R}
    L = cholesky(Symmetric(Matrix{R}(Pref))).L
    return Float64(norm(L \ Vector{R}(R.(δx))))
end
