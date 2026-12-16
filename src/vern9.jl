# =============================================================================
# Vern9 propagation of the CR3BP with its STM
# =============================================================================
#
# Units and frame: nondimensional CR3BP, rotating frame, x = [r; v]. Verner's
# 9(8) pair (Verner, Numer. Algorithms 53, 2010) from OrdinaryDiffEqVerner,
# on the 42 variational equations, in any floating-point type (Float64 for the
# comparisons, Double64 for the reference solution).

function _cr3bp_stm_rhs(u::SVector{42,T}, μ, t) where {T}
    x = SVector{6,T}(ntuple(i -> u[i], Val(6)))
    Φ = SMatrix{6,6,T,36}(ntuple(i -> u[6+i], Val(36)))
    return vcat(cr3bp_eom(x, μ), vec(cr3bp_jacobian(x, μ) * Φ))
end

"""
    vern9_propagate(x0, t_out, μ; tol = 1e-13, maxiters = 10^7) -> Propagation

Propagate `x0` (an `SVector{6}` of `Float64` or `Double64`) and its STM with
Vern9 at relative and absolute tolerance `tol`, in the arithmetic of `x0`.
Each interval `[tₖ₋₁, tₖ]` between the output epochs `t_out` is one solve,
from the state where the last one ended and with `Φ = I`. `evaluations` is the
sum of the solver's counts of right-hand-side calls (`sol.stats.nf`), each one
of the 42 variational equations. Throws an error if an integration fails.
"""
function vern9_propagate(x0::SVector{6,T}, t_out::AbstractVector, μ::Real; tol::Real = 1e-13,
                         maxiters::Integer = 10^7) where {T}
    _check_outputs(t_out)
    E = vec(SMatrix{6,6,T}(I))
    xs, steps = SVector{6,T}[], SMatrix{6,6,T,36}[]
    evals = nsteps = 0
    x = x0
    t0 = zero(T)
    for tk in t_out
        prob = ODEProblem{false}(_cr3bp_stm_rhs, vcat(x, E), (t0, T(tk)), μ)
        sol = solve(prob, Vern9(); reltol = T(tol), abstol = T(tol), save_everystep = false,
                    save_start = false, maxiters = maxiters)
        SciMLBase.successful_retcode(sol) || error("vern9_propagate: integration failed with retcode $(sol.retcode)")
        u = sol.u[end]
        x = SVector{6,T}(ntuple(i -> u[i], Val(6)))
        push!(xs, x)
        push!(steps, SMatrix{6,6,T,36}(ntuple(i -> u[6+i], Val(36))))
        evals += sol.stats.nf
        nsteps += sol.stats.naccept + sol.stats.nreject
        t0 = T(tk)
    end
    return Propagation(t_out, xs, steps, evals, 0, nsteps)
end
