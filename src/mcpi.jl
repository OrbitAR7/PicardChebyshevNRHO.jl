# =============================================================================
# Segmented MCPI propagation over many revolutions
# =============================================================================
#
# Units and frame: nondimensional CR3BP, rotating frame, x = [r; v]. Times are
# nondimensional from the initial epoch. Segmentation follows the practice of
# the MCPI literature (Bai & Junkins 2011; Macomber et al., CMES 111, 2016;
# Woollands & Junkins, JGCD 42, 2019): the arc is split into segments short
# enough for the Picard iteration to converge, and each segment is solved with
# a fixed polynomial degree.
#
# Every propagator in this package works interval by interval between output
# epochs: the state is carried through, and the STM restarts at the identity at
# each epoch, so the result holds the STM of every interval (one revolution in
# the studies) as an operator would use it, and the cumulative STM as their
# product.

"""
    Propagation

Result of a propagation through the output epochs `t₁ < t₂ < …` from `t₀ = 0`.

# Fields
- `times::Vector{Float64}`: output epochs `tₖ` (nondimensional).
- `states::Vector{SVector{6,T}}`: `x(tₖ)`, rotating frame.
- `step_stms::Vector{SMatrix{6,6,T,36}}`: `Φ(tₖ, tₖ₋₁)` at fixed time.
- `stms::Vector{SMatrix{6,6,T,36}}`: `Φ(tₖ, 0)`, the product of the interval STMs.
- `evaluations::Int`: vector-field evaluations, each one of `f` and `∂f/∂x`
  together (the cost of one evaluation of the variational equations),
  including every Picard or fixed-point iteration, rejected step and discarded
  partial segment.
- `iterations::Int`: total Picard or fixed-point iterations (0 for Vern9).
- `segments::Int`: number of segments or steps.
"""
struct Propagation{T}
    times::Vector{Float64}
    states::Vector{SVector{6,T}}
    step_stms::Vector{SMatrix{6,6,T,36}}
    stms::Vector{SMatrix{6,6,T,36}}
    evaluations::Int
    iterations::Int
    segments::Int
end

function Propagation(times, states::Vector{SVector{6,T}}, steps::Vector{SMatrix{6,6,T,36}},
                     evaluations, iterations, segments) where {T}
    cum = similar(steps)
    Φ = SMatrix{6,6,T}(I)
    for k in eachindex(steps)
        Φ = steps[k] * Φ
        cum[k] = Φ
    end
    return Propagation{T}(Float64.(times), states, steps, cum, evaluations, iterations, segments)
end

function _check_outputs(t_out)
    issorted(t_out) && first(t_out) > 0 && allunique(t_out) ||
        throw(ArgumentError("t_out must be strictly increasing and positive"))
end

"""
    mcpi_propagate(field, x0, t_out, schedule, nodes; warm = false, kwargs...) -> Propagation

MCPI in physical time. Each interval `[tₖ₋₁, tₖ]` between output epochs is
split into segments at the fractions `schedule` (an increasing vector from 0 to
1, e.g. `range(0, 1, length = K + 1)` for `K` equal segments, or
[`sundman_boundaries`](@ref) divided by the period), and each segment is solved
by [`picard_segment`](@ref) with degree `nodes.N` (`kwargs` are passed on).
`field(x, t)` returns `(f, ∂f/∂x)`, e.g. [`CR3BPField`](@ref).

`warm = true`: segment `j` of interval `k > 1` starts from the converged node
values of segment `j` of interval `k − 1`. For a nearly periodic orbit sampled
once per revolution this is a good initial guess at no extra cost (a warm
start); `warm = false` is a cold start on every segment.
"""
function mcpi_propagate(field, x0::SVector{6,T}, t_out::AbstractVector, schedule::AbstractVector,
                        nodes::ChebyshevNodes; warm::Bool = false, kwargs...) where {T}
    _check_outputs(t_out)
    issorted(schedule) && first(schedule) == 0 && last(schedule) == 1 ||
        throw(ArgumentError("schedule must increase from 0 to 1"))
    x = x0
    xs, steps = SVector{6,T}[], SMatrix{6,6,T,36}[]
    evals = iters = nseg = 0
    prev = PicardResult[]
    t0 = 0.0
    for tk in t_out
        Φ = SMatrix{6,6,T}(I)
        cur = PicardResult[]
        for j in 1:length(schedule)-1
            a = t0 + schedule[j] * (tk - t0)
            b = j == length(schedule) - 1 ? float(tk) : t0 + schedule[j+1] * (tk - t0)
            g = warm && !isempty(prev) ? prev[j] : nothing
            seg = picard_segment(field, x, a, b, nodes; guess = g, kwargs...)
            x = seg.y
            Φ = seg.Φ * Φ
            evals += seg.evaluations
            iters += seg.iterations
            nseg += 1
            push!(cur, seg)
        end
        push!(xs, x); push!(steps, Φ)
        prev = cur
        t0 = float(tk)
    end
    return Propagation(t_out, xs, steps, evals, iters, nseg)
end

"""
    sundman_boundaries(field::SundmanField, x0, period, K; tol = 1e-13) -> Vector{Float64}

`K + 1` epochs in `[0, period]` equally spaced in the Sundman time
`s = ∫ dt / g` along the trajectory from `x0` (computed once with Vern9 at
`tol`). Used as a schedule for every revolution (divided by `period`), they
give segments whose length in time is proportional to `r₂^α`: short at
perilune, long at apolune. The schedule is fitted to the reference orbit, as a
precomputed segmentation would be in operations; it costs one reference
propagation, which is not counted in the comparisons.
"""
function sundman_boundaries(field::SundmanField, x0::SVector{6}, period::Real, K::Integer; tol::Real = 1e-13)
    K >= 1 || throw(ArgumentError("K must be positive"))
    S = sundman_period(field, x0, period; tol)
    fs(y, p, s) = field(y, s)[1]
    stops = [k * S / K for k in 1:K]
    sol = solve(ODEProblem{false}(fs, vcat(x0, SVector(0.0)), (0.0, S)), Vern9(); reltol = tol, abstol = tol,
                tstops = stops, saveat = stops, save_start = false)
    SciMLBase.successful_retcode(sol) || error("sundman_boundaries: integration failed ($(sol.retcode))")
    ts = [u[7] for u in sol.u]
    length(ts) >= K || error("sundman_boundaries: expected $K outputs, got $(length(ts))")
    abs(ts[K] - period) <= 1e-9 * period || error("sundman_boundaries: end time $(ts[K]) differs from the period")
    # exact end point (the integrated one differs by about the tolerance)
    b = [0.0; ts[1:K-1]; float(period)]
    issorted(b) || error("sundman_boundaries: boundaries not increasing")
    return b
end

"""
    sundman_period(field::SundmanField, x0, period; tol = 1e-13) -> Float64

Sundman time `S = ∫₀^period dt / r₂^α` elapsed along the trajectory from `x0`
over `period` (Vern9 at `tol`).
"""
function sundman_period(field::SundmanField, x0::SVector{6}, period::Real; tol::Real = 1e-13)
    f7(u, p, t) = (x = SVector{6}(u[1], u[2], u[3], u[4], u[5], u[6]);
                   vcat(cr3bp_eom(x, field.μ), SVector(1 / moon_distance_nd(x, field.μ)^field.α)))
    sol = solve(ODEProblem{false}(f7, vcat(x0, SVector(0.0)), (0.0, float(period))), Vern9();
                reltol = tol, abstol = tol, save_everystep = false, save_start = false)
    SciMLBase.successful_retcode(sol) || error("sundman_period: integration failed ($(sol.retcode))")
    return sol.u[end][7]
end

"""
    mcpi_sundman_propagate(field::SundmanField, x0, t_out, Δs, nodes; warm = false, kwargs...)
        -> Propagation

MCPI on the Sundman-transformed CR3BP: within each interval `[tₖ₋₁, tₖ]`,
segments of fixed length `Δs` in `s` (so of length about `r₂^α Δs` in time),
the state `[x; t]` and its 7×7 STM iterated together. The interval ends inside
its last segment: the `τ` with `t(τ) = tₖ` is found by Newton's method on the
segment's polynomial, and the state and STM are evaluated there. The rest of
that segment is discarded; its evaluations are counted. The fixed-time STM is

    ∂x(tₖ)/∂x(tₖ₋₁) = Ψₓₓ − f(x(tₖ)) Ψₜₓ,

with `Ψ` the 7×7 STM in `s` (rows `x` and `t`, columns `x(tₖ₋₁)`), because the
`s` at which `t = tₖ` depends on the initial state.

`warm = true`: segment `j` of an interval starts from segment `j` of the
previous one, as in [`mcpi_propagate`](@ref).
"""
function mcpi_sundman_propagate(field::SundmanField, x0::SVector{6,T}, t_out::AbstractVector, Δs::Real,
                                nodes::ChebyshevNodes; warm::Bool = false, kwargs...) where {T}
    _check_outputs(t_out)
    Δs > 0 || throw(ArgumentError("Δs must be positive"))
    x = x0
    xs, steps = SVector{6,T}[], SMatrix{6,6,T,36}[]
    evals = iters = nseg = 0
    prev = PicardResult[]
    t0 = zero(T)
    for tk in t_out
        y = vcat(x, SVector(T(t0)))
        Ψ = SMatrix{7,7,T}(I)
        s = zero(T)
        cur = PicardResult[]
        j = 0
        while true
            j += 1
            g = warm && j <= length(prev) ? prev[j] : nothing
            seg = picard_segment(field, y, s, s + Δs, nodes; guess = g, kwargs...)
            evals += seg.evaluations
            iters += seg.iterations
            nseg += 1
            push!(cur, seg)
            if seg.y[7] >= tk
                σk = _solve_time(seg, tk)
                yk, Ψseg = segment_eval(seg, σk)
                Ψk = Ψseg * Ψ
                x = SVector{6,T}(ntuple(i -> yk[i], 6))
                fk = cr3bp_eom(x, field.μ)
                Φk = SMatrix{6,6,T}(ntuple(i -> Ψk[(i-1)%6+1, (i-1)÷6+1], 36)) -
                     fk * SMatrix{1,6,T}(ntuple(i -> Ψk[7, i], 6))
                push!(xs, x); push!(steps, Φk)
                break
            end
            y = seg.y
            Ψ = seg.Φ * Ψ
            s += Δs
        end
        prev = cur
        t0 = T(tk)
    end
    return Propagation(t_out, xs, steps, evals, iters, nseg)
end

# σ in the segment at which the time component equals t (time is monotone in σ)
function _solve_time(seg::PicardResult, t::Real)
    a, b = seg.σ0, seg.σ1
    ta, tb = seg.y0[7], seg.y[7]
    σ = a + (t - ta) / (tb - ta) * (b - a)
    for _ in 1:50
        τ = 2 * (σ - a) / (b - a) - 1
        yσ = seg.y0 + integral_eval(seg.ay, τ)
        dtdσ = chebyshev_eval(seg.ay, τ)[7] * 2 / (b - a)
        Δ = (yσ[7] - t) / dtdσ
        σ = clamp(σ - Δ, a, b)
        abs(Δ) <= 4 * eps(float(abs(b) + 1)) && return σ
    end
    error("_solve_time: Newton iteration for t = $t did not converge")
end
