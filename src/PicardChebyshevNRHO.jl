"""
    PicardChebyshevNRHO

Picard-Chebyshev iteration (MCPI), a Gauss-Legendre collocation integrator and
Vern9, compared on the Earth-Moon 9:2 near-rectilinear halo orbit (NRHO) for
the accuracy of the state, the state transition matrix (STM) and its symplectic
structure.

Units and frames: the circular restricted three-body problem (CR3BP) is
nondimensional (length = Earth-Moon distance, time = 1/mean motion) in the
rotating frame, state `x = [r; v]`. The two-body test problem is in any
consistent units with `μ` given. Each file states what it uses.

Contents:
- `chebyshev.jl`: Chebyshev-Gauss-Lobatto nodes and the integration matrix.
- `picard.jl`: Picard iteration on one segment, with the variational equations.
- `problems.jl`: the vector fields (CR3BP in time and in Sundman time, the
  Poincaré-transformed CR3BP Hamiltonian, Kepler) and the symplectic forms.
- `mcpi.jl`: segmented MCPI propagation over many revolutions.
- `gauss_legendre.jl`: Gauss-Legendre collocation, fixed step.
- `vern9.jl`: Vern9 propagation in Float64 and Double64 with evaluation counts.
- `metrics.jl`: symplectic defect and covariance error measures.
- `nrho.jl`: the study case (9:2 NRHO from HaloKeeping.jl, published
  navigation and process-noise levels).
"""
module PicardChebyshevNRHO

using LinearAlgebra
using StaticArrays
using DoubleFloats: Double64
using OrdinaryDiffEqVerner: ODEProblem, solve, Vern9
import SciMLBase
import HaloKeeping
using OrbitalMechanics: cr3bp_eom, cr3bp_jacobian, jacobi_constant

include("chebyshev.jl")
include("picard.jl")
include("problems.jl")
include("mcpi.jl")
include("gauss_legendre.jl")
include("vern9.jl")
include("metrics.jl")
include("nrho.jl")

export Double64
export ChebyshevNodes, cgl_nodes, integration_matrix, chebyshev_eval, integral_eval
export PicardResult, picard_segment, segment_eval
export CR3BPField, SundmanField, PoincareField, KeplerField, moon_distance_nd
export symplectic_form_rv, symplectic_form_canonical, canonical_transform, cr3bp_hamiltonian
export sundman_boundaries, sundman_period
export Propagation, mcpi_propagate, mcpi_sundman_propagate
export GaussLegendre, gl_step, gl_propagate, gl_poincare_propagate, extended_symplectic_form
export vern9_propagate
export symplectic_defect, scaled_symplectic_defect, propagate_covariance, covariance_error, mahalanobis
export NRHOCase, nrho_case, process_noise

end
