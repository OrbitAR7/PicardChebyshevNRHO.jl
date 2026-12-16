# =============================================================================
# Chebyshev-Gauss-Lobatto nodes, interpolation and the integration matrix
# =============================================================================
#
# Everything here lives on the reference interval τ ∈ [-1, 1]; a segment
# [σ₀, σ₁] of the independent variable maps to it by σ = σ₀ + (τ + 1)(σ₁ - σ₀)/2.
# Formulas: Bai & Junkins (J. Astronaut. Sci. 58, 2011) and Junkins, Bani Younes,
# Woollands & Bai (J. Astronaut. Sci. 60, 2013), sections on the vector-matrix
# form of MCPI; the Chebyshev identities are standard (Mason & Handscomb,
# Chebyshev Polynomials, 2003, ch. 2 and 6).

"""
    ChebyshevNodes(N)

Precomputed data for Picard-Chebyshev iteration with an integrand of degree `N`
on the `N + 1` Chebyshev-Gauss-Lobatto (CGL) nodes `τⱼ = -cos(jπ/N)`,
`j = 0..N`, ordered from -1 to 1.

# Fields
- `N::Int`: polynomial degree of the integrand.
- `τ::Vector{Float64}`: the nodes.
- `M::Matrix{Float64}`: `(N+1)×(N+1)` map from node values `gⱼ` to the
  coefficients `aₖ` of the interpolant `p(τ) = Σₖ aₖ Tₖ(τ)` (discrete
  orthogonality of `Tₖ` on the CGL nodes, end terms halved).
- `A::Matrix{Float64}`: `(N+1)×(N+1)` integration matrix:
  `(A g)ᵢ = ∫₋₁^{τᵢ} p(τ) dτ`. Its first row is zero.

Built in `BigFloat` and rounded once, so the only round-off in `A` and `M` is
the final conversion.
"""
struct ChebyshevNodes
    N::Int
    τ::Vector{Float64}
    M::Matrix{Float64}
    A::Matrix{Float64}
end

function ChebyshevNodes(N::Integer)
    N >= 2 || throw(ArgumentError("need degree N ≥ 2, got $N"))
    τ, M, A = setprecision(BigFloat, 256) do
        τ = cgl_nodes(N, BigFloat)
        M = _coefficient_matrix(N, BigFloat)
        F = [_antiderivative(k, τᵢ) for τᵢ in τ, k in 0:N]
        τ, M, F * M
    end
    return ChebyshevNodes(N, Float64.(τ), Float64.(M), Float64.(A))
end

Base.show(io::IO, c::ChebyshevNodes) = print(io, "ChebyshevNodes(N = ", c.N, ")")

"""
    cgl_nodes(N, T = Float64) -> Vector{T}

The `N + 1` Chebyshev-Gauss-Lobatto nodes `τⱼ = -cos(jπ/N)`, `j = 0..N`,
ascending from -1 to 1.
"""
cgl_nodes(N::Integer, ::Type{T} = Float64) where {T} = [-cos(T(j) * T(π) / N) for j in 0:N]

# Tₖ(τⱼ) on the CGL nodes, exactly as a cosine of a multiple of π/N
_tk_node(k, j, N, ::Type{T}) where {T} = cos(T(k) * T(N - j) * T(π) / N)

function _coefficient_matrix(N, ::Type{T}) where {T}
    M = zeros(T, N + 1, N + 1)
    for k in 0:N, j in 0:N
        w = (j == 0 || j == N) ? T(1) / 2 : T(1)
        M[k+1, j+1] = 2 * w * _tk_node(k, j, N, T) / N
    end
    M[1, :] ./= 2          # p = Σ'' cₖ Tₖ: halve the first and last coefficient
    M[end, :] ./= 2
    return M
end

# Tₖ(τ) for |τ| ≤ 1 by the three-term recurrence (exact at τ = ±1)
function _chebT(k::Integer, τ::T) where {T}
    k == 0 && return one(T)
    t0, t1 = one(T), τ
    for _ in 2:k
        t0, t1 = t1, 2τ * t1 - t0
    end
    return t1
end

# ∫₋₁^τ Tₖ(s) ds
function _antiderivative(k::Integer, τ::T) where {T}
    k == 0 && return τ + 1
    k == 1 && return (τ^2 - 1) / 2
    F(x) = (_chebT(k + 1, x) / (k + 1) - _chebT(k - 1, x) / (k - 1)) / 2
    return F(τ) - F(-one(T))
end

"""
    chebyshev_eval(a, τ) -> value

`Σₖ aₖ Tₖ(τ)` by Clenshaw's recurrence, for coefficients `a = (a₀, …, a_N)`
(scalars or vectors) and `τ ∈ [-1, 1]`.
"""
function chebyshev_eval(a::AbstractVector, τ::Real)
    N = length(a) - 1
    N == 0 && return a[1]
    b1 = zero(a[1])
    b2 = zero(a[1])
    for k in N:-1:1
        b1, b2 = 2τ * b1 - b2 + a[k+1], b1
    end
    return τ * b1 - b2 + a[1]
end

"""
    integral_eval(a, τ) -> value

`∫₋₁^τ Σₖ aₖ Tₖ(s) ds` for coefficients `a = (a₀, …, a_N)`, through the
antiderivatives of `Tₖ` (Mason & Handscomb 2003, eq. 2.43). Used for dense
output of a converged Picard segment: the solution is exactly this polynomial
of degree `N + 1`.
"""
function integral_eval(a::AbstractVector, τ::Real)
    s = zero(a[1])
    for k in 0:length(a)-1
        s += a[k+1] * _antiderivative(k, float(τ))
    end
    return s
end

"""
    integration_matrix(c::ChebyshevNodes) -> Matrix{Float64}

The matrix `A` with `(A g)ᵢ = ∫₋₁^{τᵢ} p(τ) dτ`, `p` the degree-`N`
interpolant of the node values `g`. See [`ChebyshevNodes`](@ref).
"""
integration_matrix(c::ChebyshevNodes) = c.A
