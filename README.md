# PicardChebyshevNRHO.jl

[![CI](https://github.com/OrbitAR7/PicardChebyshevNRHO.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OrbitAR7/PicardChebyshevNRHO.jl/actions/workflows/CI.yml)

Picard-Chebyshev iteration (MCPI), a symplectic Gauss-Legendre method and
Vern9, compared on the Earth-Moon 9:2 near-rectilinear halo orbit (NRHO): how
well each one propagates the state and the state transition matrix (STM) over
many revolutions, whether the STM keeps its symplectic structure, and whether
any of the integrator error matters next to navigation uncertainty.

**Result in one line.** On the 9:2 NRHO, MCPI is as cheap as Vern9 and
Gauss-Legendre only once it works in Sundman time; with segments uniform in
time it costs 7 times as much. With dt = r₂^1.5 ds it is the cheapest of the
three at 1e-9 per revolution (10% under Vern9), and Gauss-Legendre is cheapest
at 2e-12. At any setting
accurate to 1e-9 per revolution, every method's state error stays below 0.004σ
of the propagated navigation uncertainty for 10 revolutions, and below 2e-6σ
for 20 when the setting is accurate to 2e-12. Past that, Float64 round-off amplified
by the orbit's instability sets the error, whichever method is used. The
symplectic defect of the STM is smaller than its actual error in all 247 runs
and does not track it.

![Accuracy against cost](results/figures/work_precision.png)

*Ten revolutions on an arc that starts 1σ of navigation error from the NRHO.
(a) Relative error of the one-revolution STM against evaluations of the
variational equations per revolution; lines join the configurations no
cheaper configuration beats, faint points are the rest of the sweep. (b) The
scaled symplectic defect ‖ΦᵀΩΦ − Ω‖/‖Φ‖² of the same STMs. Each defect sits
about an order of magnitude or more below the error in (a).*

## Problems

1. How accurately does Picard-Chebyshev iteration propagate the 9:2 NRHO and
   its STM, through the perilune passes where the dynamics are stiff, against
   Vern9 and a symplectic integrator at matched cost?
2. How much do segmentation and time regularization change MCPI's accuracy and
   cost: segments uniform in time, segments spaced evenly in Sundman time, or
   the equations rewritten in Sundman time?
3. How large is the symplectic defect of each method's STM, and does it say
   anything about the STM's accuracy?
4. Does the integrator error matter for covariance propagation, measured
   against the navigation uncertainty published for this orbit?

## Methods

- **Case.** The southern 9:2 L2 NRHO from
  [HaloKeeping.jl](https://github.com/OrbitAR7/HaloKeeping.jl)
  (`reference_orbit()`: multiple shooting, Vern9 at 1e-13), period 6.56 days,
  perilune 3249 km, apolune 71 222 km, largest Floquet multiplier −2.19 per
  revolution. Nondimensional CR3BP in the rotating frame. Two arcs:
  - the **reference arc** starts on the orbit at apolune and stays within 45 km
    of it for 30 revolutions (197 days);
  - the **displaced arc** starts 1σ of navigation error away and drifts up to
    6100 km from the orbit in 10 revolutions, passing perilune at 3040 to
    3250 km. It is the main case for the cost comparison (see the warm start
    below).
- **MCPI**, written from Bai and Junkins (2011) and Junkins et al. (2013):
  first-order Picard iteration on N + 1 Chebyshev-Gauss-Lobatto nodes with a
  fixed integration matrix (built in BigFloat), the variational equations
  iterated alongside the state, so the STM is the exact derivative of the
  converged discrete map. Three segmentations:
  - K segments of equal length in time;
  - K segments whose ends are equally spaced in Sundman time s, dt = r₂ ds,
    along the reference orbit (short at perilune, long at apolune);
  - the equations themselves in Sundman time, with t as a seventh state and
    the fixed-time STM recovered as Ψₓₓ − f Ψₜₓ.

  The Sundman exponent is α = 1 (dt = r₂ ds) in the main studies; a separate
  sweep compares α = 1, 1.5 and 2 for every Sundman-time method.

  Options: a Picard tolerance of 1e-10 or 1e-14, and a cold start or a warm
  start from the previous revolution's converged nodes.
- **Gauss-Legendre collocation** with 6 or 8 stages (orders 12 and 16), fixed
  steps in Sundman time, applied to the Poincaré-transformed Hamiltonian
  K = r₂ (H + pₜ) in extended canonical coordinates (Hairer, Lubich and Wanner
  2006, sec. VIII.2). The rotating-frame CR3BP Hamiltonian is not separable,
  so Störmer-Verlet and Yoshida compositions do not apply; Gauss-Legendre is
  symplectic for any Hamiltonian (Sanz-Serna 1988). Stages are solved by
  fixed-point iteration; the last step of each revolution is shortened by the
  secant method so that it lands on the output time.
- **Vern9** from OrdinaryDiffEq, tolerances 1e-6 to 1e-14, on the 42
  variational equations.
- **Reference**: Vern9 in Double64 at 1e-26. Against a run at 1e-24 it differs
  by 9e-18 in the state and 3e-16 relative in the STM after 30 revolutions.
- **Cost**: evaluations of the variational equations (one evaluation of f and
  ∂f/∂x), counting every Picard or fixed-point iteration, rejected step, secant
  trial and discarded part of a segment. Also reported: sequential depth (the
  evaluations that must follow one another if every independent one runs in
  parallel) and single-core wall time.
- **Covariance**: the navigation covariance of Davis et al. (2017, Table 1,
  low level: 1 km and 1 cm/s 3σ per axis) propagated one revolution at a time
  with each method's STM, plus their SRP process-noise equivalent
  (3.0444e-16 m²/s³ per axis, Table 4). The integrator's state error is
  measured in σ of the reference covariance (Mahalanobis distance, computed in
  Double64).
- Structure matrix, Sundman and Poincaré transformations and the fixed-time
  STM mappings are derived in [docs/derivations.md](docs/derivations.md).

## Findings

Numbers are from [results/summary.md](results/summary.md), which the scripts
generate. Cost is evaluations per revolution on the displaced arc.

**At matched cost the three methods are close, but only with Sundman time.**

| One-revolution STM error target | Vern9 | Gauss-Legendre 8 | MCPI, Sundman time | MCPI, Sundman-spaced segments | MCPI, uniform segments |
|---|---|---|---|---|---|
| 1e-9 | 1879 | 2276 | 2105 | 4126 | 19 734 |
| 2e-12 | 9135 (3005 gives 2.7e-12) | 3031 | 3575 | 6457 | 26 276 |

- Vern9 is cheapest down to about 1e-11. Its round-off floor is near 1e-12:
  tightening from 1e-13 to 1e-14 triples the cost and gains a factor of 5.
- The Gauss-Legendre methods are cheapest below 1e-12; Gauss-Legendre 8
  reaches 9e-15.
- MCPI in Sundman time is within 12% (at 1e-9) and 18% (at 2e-12) of the
  cheapest method. It needs only 8 to 10 segments per revolution (degree 16
  to 24).
- **Segmentation matters more than anything else for MCPI.** Uniform segments
  cost 7.3 times as many evaluations as Sundman time at 2e-12 and need 100
  segments per revolution: the Picard iteration has to contract at perilune,
  where the gravity gradient is about 10⁴ times its apolune value. Spacing
  segments in Sundman time but integrating in physical time costs 1.8 times
  as much as integrating in Sundman time.
- **MCPI's sequential depth is 12 to 58 times smaller than Vern9's** (142 to
  157 evaluations per revolution in sequence against 1879 to 9135), and about
  half that of Gauss-Legendre. This is the parallel advantage the MCPI
  literature points to. It was not measured on parallel hardware here; single
  threaded, MCPI's wall time is 2 times Vern9's at 1e-9 and about equal at
  2e-12.

**The warm start gains little once the trajectory is not periodic.** Reusing
the previous revolution's solution as the initial guess saves 5% of MCPI's
evaluations on the displaced arc (3575 against 3774) and 50% on the reference
arc (1820 against 3668). The reference orbit repeats itself to about 1e-11, so
the guess there is almost the answer. A comparison run only on the periodic
orbit would have overstated MCPI by a factor of two.

**Over long arcs, round-off sets the error, not the method.**

![Thirty revolutions](results/figures/long_arc.png)

*Thirty revolutions on the reference arc, with each family's cheapest
configuration that reaches 2e-12 per revolution, plus Vern9 at 1e-13 and
1e-10. (a) Position error; the dotted grey line is one unit in the last place
of the state amplified by ‖Φ(tₖ, 0)‖. (b) Relative error of the cumulative
STM. (c) Its scaled symplectic defect. (d) Position and velocity error in σ of
the propagated navigation covariance with process noise.*

- All errors grow by about 2.19 per revolution, the unstable Floquet
  multiplier, from 1e-9 km after one revolution to 3 to 73 km after 30. The
  floor ε‖Φ(tₖ, 0)‖ reaches 2 km at revolution 30; the best configurations sit
  within a factor of 2 of it.
- Among accuracy-matched configurations, the method changes the error at
  revolution 30 by at most a factor of 25. Vern9 at 1e-14 is the worst (73 km)
  because it takes three times as many steps and accumulates more round-off;
  MCPI in Sundman time and with uniform segments are the best (3 km).
- **The symplectic integrator does not help here.** Gauss-Legendre 8 ends at
  9.7 km, between MCPI (3.2 km) and Vern9 at 1e-13 (20 km). Its STM keeps the
  structure better (scaled defect 1e-15 after the first revolution against
  2e-14 to 3e-14 for Vern9 and MCPI), but the state
  error that grows along the unstable direction is the same kind of error for
  every method.
- **Covariance.** Through revolution 20 every configuration that reaches 2e-12
  per revolution has a state error below 2e-6σ of the propagated navigation
  uncertainty, and Vern9 at 1e-10 below 3e-5σ. Over the 10 revolutions of the
  displaced arc, every one of the 150 runs accurate to 1e-9 stays below
  0.004σ. At revolution 30 the
  accuracy-matched configurations are at 0.002σ to 0.9σ, and Vern9 at 1e-10
  is at 26σ. Thirty revolutions of open-loop prediction with no tracking is
  far outside operations (the propagated position σ is then 1.4e10 km), so for
  covariance propagation over the tracking intervals actually used on this
  orbit, the integrator choice does not matter at these tolerances.

**The Sundman exponent matters: 1.5 is the best of the three tried.**
Cheapest evaluations per revolution on the displaced arc (sweep in
[results/summary.md](results/summary.md), section 3):

| Method | α = 1 at 1e-9 | α = 1.5 at 1e-9 | α = 2 at 1e-9 | α = 1 at 2e-12 | α = 1.5 at 2e-12 | α = 2 at 2e-12 |
|---|---|---|---|---|---|---|
| MCPI, Sundman time | 2105 | 1687 | 2948 | 3575 | 2514 | 5670 |
| MCPI, Sundman-spaced segments | 4126 | 2841 | 3455 | 6457 | 4157 | 5950 |
| Gauss-Legendre 8 | 2276 | 1833 | 3959 | 3031 | 2181 | 5605 |
| Gauss-Legendre 6 | 2272 | 1922 | 4203 | 3068 | 2479 | 5905 |

- α = 1.5 cuts the cost of every method by 15 to 36% against α = 1. Vern9
  (no time transformation) needs 1879 at 1e-9, so MCPI in Sundman time with
  α = 1.5 is 10% cheaper than Vern9 there, and Gauss-Legendre 8 with α = 1.5
  is the cheapest method at 2e-12.
- α = 2 makes the apolune segments too long for the Picard iteration: 48 of
  84 runs of MCPI in Sundman time diverge, all of them with 10 or fewer
  segments per revolution, and the ones that converge cost more than at
  α = 1. Gauss-Legendre needs about twice the steps.
- The exponent was compared on the same arc as reported, with no separate
  tuning set, and the margins at α = 1.5 (10% over Vern9, 15% between
  Gauss-Legendre 8 and MCPI at 2e-12) are of the size that a different start
  point could change. The figures and the long arc use α = 1.

**The symplectic defect is not an accuracy check.**

- Over all 247 runs on the displaced arc, the one-revolution STM error is 8 to
  1600 times the scaled defect (10th and 90th percentiles; median 29), and
  larger than it in every run.
- Over the long arc the scaled defect of the cumulative STM falls to 1e-16 by
  revolution 15 while the STM error grows to 1e-3. The error lines up with the
  unstable direction, and an error of that shape looks like a perturbed initial
  state, which is symplectic to first order.
- MCPI's Chebyshev-Lobatto collocation is not a symplectic method (only Gauss
  collocation is), and its defect sits at its truncation level, as expected.
  Gauss-Legendre in Sundman time is symplectic in the extended phase space
  (scaled defect below 1e-14 in the tests), but its STM at fixed physical time is not exactly: with 4
  stages the tests measure a defect above 1e-13 that is still more than 10
  times smaller than the STM error.

**What went against the question as posed.** Picard-Chebyshev iteration was
expected to be the method of choice for long-duration propagation, and a
symplectic integrator to make the long-arc STM more trustworthy. On this
orbit, in serial evaluation count, MCPI only matches the alternatives, and
only after time regularization; and no method, symplectic or not, escapes the
round-off floor that the instability sets after about 15 revolutions.

## Verification

- 190 tests, about 90 s ([test/](test)); CI on Julia LTS and current stable
  (GitHub Actions, on push). Line coverage of `src/`: 99.6% (494 of 496
  lines, measured locally with `Pkg.test(coverage = true)`).
- **Analytic:** the Chebyshev integration matrix is exact for polynomials of
  degree ≤ N; Picard on y' = λy and y' = cos t; MCPI on the two-body problem
  (circular and e = 0.6) against closed-form f and g functions, and its STM
  against ForwardDiff through the closed form.
- **Convergence:** geometric in the degree for MCPI; slope 2s within 0.3 for
  Gauss-Legendre with 2 and 3 stages.
- **Structure:** the Gauss-Legendre tableau satisfies bᵢaᵢⱼ + bⱼaⱼᵢ = bᵢbⱼ;
  its Kepler STM is symplectic to round-off at any step; angular momentum is
  conserved to 1e-13 over 10 orbits; its STM equals ForwardDiff through the
  numerical map to 1e-12; the extended-space STM on the NRHO has a scaled defect
  below 1e-14 for α = 1, 1.5 and 2.
- **Cross-checks:** every NRHO propagator against the Double64 reference over
  two revolutions; the Sundman-time STM against central differences of the
  whole propagation; all hand-written Jacobians (Sundman, Poincaré, Kepler)
  against ForwardDiff; the CR3BP structure matrix against
  LiouvilleMixtures.jl; H = −C/2 against OrbitalMechanics.jl's Jacobi
  constant.
- Iterations that do not converge raise an error. None of the 494 runs of the
  main sweeps failed, including the segments of 1/6 of a revolution. In the
  exponent sweep 66 of 570 runs failed, all with long segments or steps: α = 2
  with 10 or fewer segments (or 12 Gauss-Legendre steps) per revolution, and
  Sundman-spaced segments with 4 per revolution.

## Gaps

- **CR3BP only.** No ephemeris model, no SRP in the dynamics (only as process
  noise), one orbit and one start point (apolune).
- **Plain MCPI, not adaptive Picard-Chebyshev.** The variable-fidelity force
  model, error feedback and adaptive segmentation of Woollands and Junkins
  (2019) and Stanley and Woollands (2025) are not implemented, and their
  numbers are not reproduced. Their segmentation could close some of the gap
  to Gauss-Legendre at high accuracy.
- **Three Sundman exponents** (1, 1.5, 2), all with r₂ the distance from the
  Moon; no exponent between them, and no regularizing function that also
  involves the Earth distance. The long arc and the figures use α = 1.
- **Fixed parameters per run.** Segment counts and degrees are swept, not
  chosen adaptively; the accuracy-matched configurations of the long arc were
  picked from the displaced-arc sweep, and the long arc runs on the reference
  arc, where a warm start is a best case.
- **Serial only.** The parallel advantage of MCPI is inferred from sequential
  depth and not measured; Vern9's stages and Gauss-Legendre's fixed-point
  iteration also have their own parallel variants that were not considered.
- **Float64 only** for the compared methods. Compensated summation or extended
  precision would lower the round-off floor that dominates the long arc; not
  tried.
- **Linear covariance only**, with the Davis et al. errors read per axis (the
  reading HaloKeeping.jl uses); no filter and no measurements.

## Related work

- **Picard-Chebyshev methods.** Bai and Junkins (2011) and Junkins et al.
  (2013) give the vector-matrix MCPI used here. Read et al. (2015) compute the
  STM by MCPI for perturbed two-body motion. Macomber et al. (2016) and
  Woollands and Junkins (2019) add segmentation schemes, warm starts and
  adaptive tuning; Atallah et al. (2020) compare MCPI-type integrators with
  five others on perturbed Earth orbits.
- **Three-body problems.** Swenson et al. (2017) used MCPI for differential
  correction of about 45 000 halo orbits, one period at a time, and found it
  faster than RK7(8) and less prone to failing to converge. Woollands' group
  has continued this line for cislunar space: an adaptive-segmentation paper (Stanley and Woollands,
  AAS/AIAA Space Flight Mechanics, 2025), a submitted journal paper on
  generalized adaptive Picard-Chebyshev integration, and an AFOSR Young
  Investigator project (2024) on long-duration Picard-Chebyshev propagation in
  chaotic dynamical systems. Only their titles were available to me.
- **STM accuracy and structure.** Pellegrini and Russell (2016) compare ways of
  computing STMs with variable-step integrators; Tsuda and Scheeres (2009)
  build a symplectic STM for orbital dynamics.
- **What this repository adds,** as far as the search below found: a cost
  comparison of MCPI against a symplectic method and Vern9 on the NRHO over
  many revolutions, the effect of three segmentations, the STM's symplectic
  defect for each method, and a comparison of integrator error with published
  navigation uncertainty.
- **Scope of the search** (16 December 2026): web searches for MCPI and
  Picard-Chebyshev with halo, NRHO, CR3BP, STM, covariance and symplectic, and
  the publication and news pages of the Woollands group. I found no published
  study of the NRHO STM's symplectic defect under MCPI, or of MCPI integrator
  error against navigation uncertainty. Her group's 2025 and 2026 cislunar work
  may cover parts of this; I could not read it. The search was not exhaustive.

Full citations with verification notes are in
[docs/references.bib](docs/references.bib).

## Reproduce

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

On Julia 1.10, first run `julia --project=. .github/install_sources.jl Project.toml`.

Regenerate every result, both figures and `results/summary.md` (about 10
minutes on a laptop, half of it the Double64 reference solutions, which are
cached in `scripts/checkpoints/`; no external data):

```bash
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts scripts/reproduce_all.jl
```

## Dependencies

[HaloKeeping.jl](https://github.com/OrbitAR7/HaloKeeping.jl) for the reference
orbit and the published error levels, with its dependencies
[orbital-mechanics-jl](https://github.com/OrbitAR7/orbital-mechanics-jl),
[LiouvilleMixtures.jl](https://github.com/OrbitAR7/LiouvilleMixtures.jl) and
[EstimationToolkit.jl](https://github.com/OrbitAR7/EstimationToolkit.jl), all
pinned to commits in `Project.toml`. OrdinaryDiffEqVerner, DoubleFloats,
StaticArrays; CairoMakie for the figures.
