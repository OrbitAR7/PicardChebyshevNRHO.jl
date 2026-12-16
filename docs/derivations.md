# Derivations

Units: the Earth-Moon circular restricted three-body problem (CR3BP),
nondimensional (length = Earth-Moon distance, time = 1/mean motion, mass ratio
μ = 0.0121506), rotating frame with the barycentre at the origin and the Moon
at (1 − μ, 0, 0). The state is x = [r; v].

## 1. Canonical coordinates and the structure matrix

In the rotating frame the Lagrangian of a unit mass is
L = ½|v + ω × r|² + U(r), with ω = ẑ and U = (1 − μ)/r₁ + μ/r₂
(Szebehely 1967, ch. 1). The conjugate momentum is

    p = ∂L/∂v = v + ω × r = v + W r,   W = [0 −1 0; 1 0 0; 0 0 0],

and the Hamiltonian is

    H(r, p) = ½|p|² − pᵀ W r − U(r).

Hamilton's equations give ṙ = p − W r = v and ṗ = W p + ∇U, which in v are
the usual CR3BP equations. In terms of v, H = ½|v|² − ½(x² + y²) − U = −C/2,
with C the Jacobi constant. (Tested: `test_problems.jl`.)

With z = [r; p] = T x, T = [I 0; W I], every exact STM in canonical
coordinates satisfies Φ_zᵀ J Φ_z = J, J = [0 I; −I 0]. Since Φ_z = T Φ_x T⁻¹,

    Φ_xᵀ Ω Φ_x = Ω,   Ω = Tᵀ J T = [W − Wᵀ  I; −I  0].

Using J in position-velocity coordinates would report a large "defect" for an
exact STM; Ω is the matrix of `symplectic_form_rv()`, the same as
`LiouvilleMixtures.symplectic_form(CR3BP)`.

Runge-Kutta methods are equivariant under linear changes of variables, so a
Gauss-Legendre step applied to x is the same map as applied to z, and its STM
preserves Ω exactly when the stage equations are solved exactly.

## 2. Picard-Chebyshev iteration

For y' = F(y, σ) on [σ₀, σ₁], map σ = σ₀ + (τ + 1) h/2, h = σ₁ − σ₀, and write
the solution in integral form, y(τ) = y₀ + (h/2) ∫₋₁^τ F(y(s), σ(s)) ds. On the
N + 1 Chebyshev-Gauss-Lobatto nodes τⱼ = −cos(jπ/N) the integrand is
interpolated by p(τ) = Σₖ aₖ Tₖ(τ), with

    aₖ = (2/N) Σⱼ'' gⱼ Tₖ(τⱼ)   (first and last terms of the sum halved),
    a₀ and a_N halved again,

and integrated term by term with ∫Tₖ = ½[Tₖ₊₁/(k + 1) − Tₖ₋₁/(k − 1)]
(k ≥ 2), ∫T₀ = T₁, ∫T₁ = T₂/4 (Mason & Handscomb 2003, ch. 2). Together these
give a fixed (N + 1) × (N + 1) integration matrix A and the iteration

    Y⁽ⁱ⁺¹⁾ = y₀ + (h/2) A F(Y⁽ⁱ⁾)

(Bai & Junkins 2011; Junkins et al. 2013). At the fixed point the node values
satisfy the collocation conditions of a polynomial of degree N + 1 whose
derivative matches F at the Chebyshev-Lobatto nodes: a collocation method
whose nodes are not the Gauss points, so it is **not symplectic** (only Gauss
collocation is; Sanz-Serna 1988; Hairer et al. 2006, sec. VI.4). Its defect is
expected at the level of its truncation error.

The iteration is a contraction only if (h/2)‖A‖‖∂F/∂y‖ is small enough. Near
perilune of the 9:2 NRHO (r₂ = 3249 km = 0.00845) the gravity gradient is
2μ/r₂³ ≈ 4 × 10⁴ in nondimensional units, against about 4 at apolune: this
sets the segment lengths.

**STM.** Iterating Φ⁽ⁱ⁺¹⁾ = I + (h/2) A [∂F/∂y(Y⁽ⁱ⁾) Φ⁽ⁱ⁾] alongside the
state converges to the solution of the linearised collocation equations, which
is the exact derivative of the converged discrete map (differentiate
Y = y₀ + (h/2) A F(Y)). Read et al. (2015) compute the MCPI STM in the same
way for perturbed two-body motion.

## 3. Sundman time and the fixed-time STM

With dt = g ds, g = r₂^α (α = 1 here), the CR3BP in s for y = [x; t] is
y' = g(r) [f(x); 1], with Jacobian

    ∂y'/∂y = [ g ∂f/∂x + f ∇gᵀ    0 ]
             [ ∇gᵀ                0 ],   ∇g = α r₂^{α−2} (r − r_Moon).

Propagating in s gives Ψ = ∂y(s)/∂y(0). The output epoch t_k is reached at the
s_k with t(s_k) = t_k, and s_k depends on the initial state. Differentiating
t(s_k(x₀), x₀) = t_k gives ∂s_k/∂x₀ = −Ψ_tx / g, so

    ∂x(t_k)/∂x₀ = Ψ_xx + y'_x ∂s_k/∂x₀ = Ψ_xx − f(x(t_k)) Ψ_tx.

`mcpi_sundman_propagate` uses this with the Ψ of the segment polynomial at the
τ where t(τ) = t_k (Newton's method on the polynomial). Tested against central
differences of the whole propagation (`test_nrho.jl`).

## 4. Poincaré time transformation for a symplectic method

The Sundman-transformed field above is not Hamiltonian, so a symplectic method
applied to it is not symplectic in any useful sense. Instead, extend phase
space with (t, p_t) and take K = g(q) (H(q, p) + p_t) (Hairer et al. 2006,
sec. VIII.2):

    q' = g H_p,   p' = −g H_q − (H + p_t) ∇g,   t' = g,   p_t' = 0.

On the level set p_t = −H(z₀) the second term vanishes and the flow is the
CR3BP flow with dt = g ds. Gauss-Legendre steps of fixed length in s are
symplectic maps of the 8-dimensional extended space with structure
J_e = diag(J₆, [0 1; −1 0]); the tests check that the scaled defect
‖ΨᵀJ_eΨ − J_e‖/‖Ψ‖² is below 1e-14 for α = 1, 1.5 and 2.

The Jacobian (written out in `PoincareField`, tested against ForwardDiff and
against the Hamiltonian property that J_e ∂F is symmetric) uses the Hessian
blocks H_pp = I, H_pq = −W, H_qp = W, H_qq = −∇²U, and
∇²g = α r₂^{α−2} I + α(α − 2) r₂^{α−4} d dᵀ, d = r − r_Moon.

**Fixed-time STM.** The initial extended state depends on x₀ through p_t,
so the columns with respect to the canonical initial state are
Ψ₆ = Ψ[:, 1:6] − Ψ[:, 8] ∇H(z₀)ᵀ. Fixing the time as in section 3,

    ∂z(t_k)/∂z₀ = Ψ₆[1:6, :] − (z'/g) Ψ₆[7, :],

mapped to x by T⁻¹ (·) T. This matrix is **not exactly symplectic**: the
projection uses the vector field at the end point, while the numerical map's
own derivative along s differs from it by the local error. The size of that
defect is measured in the results (it is at or below the STM's own error).

The last step of each interval is shortened so that t lands on t_k: the step
that would pass t_k is the first trial and the secant method adjusts its
length (every trial is a full step and is counted).

## 5. Error measures

- **STM error**: ‖Φ − Φ_ref‖₂ / ‖Φ_ref‖₂, with Φ_ref from Vern9 in Double64
  at 1e-26 (it agrees with 1e-24 to 3e-16 relative after 30 revolutions).
- **Scaled symplectic defect**: ‖ΦᵀΩΦ − Ω‖₂ / ‖Φ‖₂². For a Float64 matrix the
  floor is about eps; on an unstable orbit the absolute defect grows like
  ‖Φ‖² and says nothing by itself.
- **Covariance**: P_k = Φ_k P_{k−1} Φ_kᵀ + Q_k per revolution, with P₀ the
  navigation covariance of Davis et al. (2017, Table 1, low level, per axis:
  σ = 1/3 km and 1/3 cm/s) and Q_k the discrete process noise of their SRP
  equivalent, 3.0444e-16 m²/s³ per axis (Table 4), integrated by
  HaloKeeping.jl along the reference. The integrator's state error δx is
  measured in units of the reference covariance, √(δxᵀ P_ref⁻¹ δx)
  (Mahalanobis distance), evaluated in Double64 because P_ref becomes badly
  conditioned (largest to smallest σ ratio about 10⁹ after 30 revolutions).
  Without process noise the propagated covariance becomes nearly singular
  along the contracting direction, and any integrator error, however small,
  is many σ in that direction: the measure is meaningful only with Q.
