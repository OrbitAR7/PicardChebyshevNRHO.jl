# Shared setup for the scripts: the case, the cached Double64 reference, the
# method configurations, the error measures and the provenance header.
#
# Units: nondimensional Earth-Moon CR3BP internally; errors are reported in km,
# mm/s and dimensionless ratios.

using PicardChebyshevNRHO
using StaticArrays, LinearAlgebra, Printf, Serialization, Dates, Pkg
const HK = PicardChebyshevNRHO.HaloKeeping
to_km(x) = HK.to_km(x)
to_mm_per_s(x) = HK.to_mm_per_s(x)

const ROOT = dirname(@__DIR__)
const RESULTS = joinpath(ROOT, "results")
const FIGURES = joinpath(RESULTS, "figures")
const CHECKPOINTS = joinpath(@__DIR__, "checkpoints")
mkpath(FIGURES); mkpath(CHECKPOINTS)

const CASE = nrho_case(navigation = :low)
const MU = CASE.μ
const PERIOD = CASE.period
const X_REF = CASE.x0
const TRUTH_TOL = 1e-26
const SUNDMAN = SundmanField(MU, 1.0)
const POINCARE = PoincareField(MU, 1.0)
# Sundman time of one revolution of the reference orbit. Step lengths and
# segment schedules are designed on the reference and used unchanged on
# every arc, as a precomputed schedule would be.
const S_REV = sundman_period(SUNDMAN, X_REF, PERIOD)

# The two arcs:
# - :reference starts on the 9:2 NRHO and stays within 45 km of it for 30
#   revolutions (the orbit is periodic to ~1e-11);
# - :displaced starts 1σ of the navigation error away (Davis et al. 2017
#   low level, per axis, in a fixed direction written out below) and drifts
#   up to ~6100 km from the reference in ten revolutions, passing perilune at
#   3040-3250 km. It is the realistic case for a warm start, which on the
#   reference arc reuses an almost exactly periodic solution.
const DISPLACEMENT = let σr = sqrt(CASE.P0[1, 1]), σv = sqrt(CASE.P0[4, 4])
    SVector(σr, -σr, σr, σv, σv, -σv)
end
initial_state(arc::Symbol) = arc === :reference ? X_REF :
                             arc === :displaced ? X_REF + DISPLACEMENT :
                             throw(ArgumentError("unknown arc $arc"))

# ----------------------------------------------------------------------------
# reference solution: Vern9 in Double64, cached
# ----------------------------------------------------------------------------

"""
    truth(arc, n) -> Propagation{Double64}

Vern9 in Double64 at 1e-26 over `n` revolutions of `arc`, per revolution.
Cached in scripts/checkpoints. Its accuracy is checked against a run at
1e-24 by `truth_check`.
"""
function truth(arc::Symbol, n::Integer)
    file = joinpath(CHECKPOINTS, "truth_$(arc)_$(n)rev.jls")
    isfile(file) && return deserialize(file)
    p = vern9_propagate(SVector{6,Double64}(initial_state(arc)), PERIOD .* (1:n), MU; tol = TRUTH_TOL)
    serialize(file, p)
    return p
end

function truth_check(arc::Symbol, n::Integer)
    a = truth(arc, n)
    b = vern9_propagate(SVector{6,Double64}(initial_state(arc)), PERIOD .* (1:n), MU; tol = 1e-24)
    dx = Float64(norm(a.states[end] - b.states[end]))
    dΦ = opnorm(Float64.(a.stms[end] - b.stms[end])) / opnorm(Float64.(a.stms[end]))
    return (state = dx, stm = dΦ)
end

# ----------------------------------------------------------------------------
# method configurations
# ----------------------------------------------------------------------------

"""
A method configuration: `family` (the curve it belongs to), `label`, the
parameters, and `run(x0, tout)` returning a `Propagation`.
"""
struct Config
    family::String
    label::String
    params::Dict{Symbol,Any}
    run::Function
end

vern9_config(tol) = Config("Vern9", @sprintf("Vern9 tol %.0e", tol), Dict(:tol => tol),
                           (x0, tout) -> vern9_propagate(x0, tout, MU; tol))

# Sundman exponent α in dt = r₂^α ds: 1 in the main studies, swept in
# sundman_exponent.jl. Sundman period and segment schedules per α, on the
# reference orbit.
const S_REVS = Dict{Float64,Float64}(1.0 => S_REV)
sundman_period_of(α) = get!(() -> sundman_period(SundmanField(MU, α), X_REF, PERIOD), S_REVS, Float64(α))
_αlabel(α) = α == 1 ? "" : @sprintf(" α=%.1f", α)

gl_config(s, K; α = 1.0) = Config("Gauss-Legendre $(s) (Sundman time)", "GL$s $K steps/rev" * _αlabel(α),
                                  Dict(:stages => s, :K => K, :alpha => α),
                                  (x0, tout) -> gl_poincare_propagate(PoincareField(MU, α), x0, tout,
                                                                      sundman_period_of(α) / K, GaussLegendre(s))[1])

const SCHEDULES = Dict{Tuple{Int,Float64},Vector{Float64}}()
sundman_schedule(K, α = 1.0) =
    get!(() -> sundman_boundaries(SundmanField(MU, α), X_REF, PERIOD, K) ./ PERIOD, SCHEDULES, (K, Float64(α)))

function mcpi_config(kind::Symbol, K, N; tol = 1e-14, warm = false, α = 1.0)
    nodes = ChebyshevNodes(N)
    w = warm ? " warm" : ""
    label = @sprintf("K=%d N=%d tol=%.0e%s", K, N, tol, w) * _αlabel(α)
    params = Dict{Symbol,Any}(:K => K, :N => N, :tol => tol, :warm => warm, :alpha => α)
    if kind === :uniform
        sched = collect(range(0, 1, length = K + 1))
        return Config("MCPI (uniform segments)", label, params,
                      (x0, tout) -> mcpi_propagate(CR3BPField(MU), x0, tout, sched, nodes; warm, tol))
    elseif kind === :spaced
        return Config("MCPI (Sundman-spaced segments)", label, params,
                      (x0, tout) -> mcpi_propagate(CR3BPField(MU), x0, tout, sundman_schedule(K, α), nodes; warm, tol))
    elseif kind === :transformed
        sf = SundmanField(MU, α)
        return Config("MCPI (Sundman time)", label, params,
                      (x0, tout) -> mcpi_sundman_propagate(sf, x0, tout, sundman_period_of(α) / K, nodes; warm, tol))
    end
    throw(ArgumentError("unknown MCPI kind $kind"))
end

"""
Sequential depth: evaluations that must happen one after another if every
evaluation that can run in parallel does. Vern9: every stage depends on the
previous one. MCPI: one round per Picard iteration (all nodes at once) plus
the first-node evaluation of each segment. Gauss-Legendre with fixed-point
iteration: one round per iteration (all stages at once).
"""
function depth(c::Config, p::Propagation)
    startswith(c.family, "Vern9") && return p.evaluations
    startswith(c.family, "MCPI") && return p.iterations + p.segments
    return p.iterations
end

# ----------------------------------------------------------------------------
# error measures against the reference
# ----------------------------------------------------------------------------

const _D = Double64
relnorm(A, B) = opnorm(Float64.(_D.(A) - B)) / opnorm(Float64.(B))

"""
    errors(p, tr, k, Pt) -> NamedTuple

Errors of propagation `p` at revolution `k` against the reference `tr`, with
`Pt` the reference covariance (navigation plus process noise) at that epoch.
"""
function errors(p::Propagation, tr::Propagation, k::Integer, Pt::AbstractMatrix)
    δ = SVector{6,_D}(p.states[k]) - tr.states[k]
    return (pos_km = to_km(Float64(norm(δ[1:3]))),
            vel_mm_s = to_mm_per_s(Float64(norm(δ[4:6]))),
            stm = relnorm(p.stms[k], tr.stms[k]),
            step_stm = relnorm(p.step_stms[k], tr.step_stms[k]),
            defect = scaled_symplectic_defect(p.stms[k]),
            step_defect = scaled_symplectic_defect(p.step_stms[k]),
            mahalanobis = mahalanobis(δ, Pt))
end

"Reference covariance per revolution along `arc`: navigation covariance P₀ plus SRP process noise."
function reference_covariance(arc::Symbol, tr::Propagation)
    starts = vcat([initial_state(arc)], [SVector{6,Float64}(Float64.(x)) for x in tr.states[1:end-1]])
    Q = process_noise(CASE, starts)
    return Q, propagate_covariance(tr.step_stms, CASE.P0, Q)
end

# ----------------------------------------------------------------------------
# sweeps
# ----------------------------------------------------------------------------

"""
    sweep(cs, arc, nrev, file, script)

Run every configuration in `cs` from the start of `arc` over `nrev`
revolutions and write one CSV row per configuration to `file`: cost, errors
at the first and last revolution against the Double64 reference, and the
status (a non-converging iteration is recorded as a failed run).
"""
function sweep(cs::Vector{Config}, arc::Symbol, NREV::Integer, file::AbstractString, script::AbstractString)
    t0 = time()
    x0 = initial_state(arc)
    tr = truth(arc, NREV)
    _, Pt = reference_covariance(arc, tr)
    tout = PERIOD .* (1:NREV)
    header = ["family", "label", "stages", "K", "N", "tol", "warm", "status", "evals_per_rev", "depth_per_rev",
              "wall_s_per_rev", "iters_per_segment",
              "pos_km_rev1", "stm_rev1", "defect_rev1", "pos_km_rev10", "vel_mm_s_rev10", "stm_rev10",
              "defect_rev10", "max_step_defect", "mahalanobis_rev10", "alpha"]
    rows = Vector{Any}[]
    for (i, c) in enumerate(cs)
        P = c.params
        base = Any[c.family, c.label, get(P, :stages, ""), get(P, :K, ""), get(P, :N, ""),
                   get(P, :tol, ""), get(P, :warm, "")]
        try
            p, wall = timed(c, x0, tout)
            e1 = errors(p, tr, 1, Pt[1])
            e10 = errors(p, tr, NREV, Pt[NREV])
            maxdef = maximum(scaled_symplectic_defect, p.step_stms)
            push!(rows, vcat(base, Any["ok", p.evaluations / NREV, depth(c, p) / NREV, wall / NREV,
                                       p.iterations / p.segments,
                                       e1.pos_km, e1.step_stm, e1.step_defect, e10.pos_km, e10.vel_mm_s,
                                       e10.stm, e10.defect, maxdef, e10.mahalanobis, get(P, :alpha, "")]))
            @printf("[%3d/%3d] %-32s %-34s %8.0f evals/rev  stm1 %.1e\n", i, length(cs), c.family, c.label,
                    p.evaluations / NREV, e1.step_stm)
        catch err
            msg = replace(first(split(sprint(showerror, err), '\n')), "," => ";")
            push!(rows, vcat(base, Any["failed: " * msg], fill("", 13), Any[get(P, :alpha, "")]))
            @printf("[%3d/%3d] %-32s %-34s FAILED %s\n", i, length(cs), c.family, c.label, msg[1:min(end, 60)])
        end
    end
    write_csv(file, header, rows; comment = provenance(script, time() - t0) * "# arc: $arc\n")
end


# ----------------------------------------------------------------------------
# timing, provenance, CSV
# ----------------------------------------------------------------------------

"Run `c` from `x0` on `tout` once to compile, then time the fastest of `reps` runs [s]."
function timed(c::Config, x0, tout; reps = 3)
    c.run(x0, tout[1:1])
    best = Inf
    p = nothing
    for _ in 1:reps
        t = @elapsed (p = c.run(x0, tout))
        best = min(best, t)
    end
    return p, best
end

function git_commit()
    try
        h = readchomp(`git -C $ROOT rev-parse --short HEAD`)
        dirty = !isempty(readchomp(`git -C $ROOT status --porcelain -- src scripts`))
        return dirty ? h * " (with uncommitted changes)" : h
    catch
        return "unknown"
    end
end

function provenance(script::AbstractString, runtime_s::Real)
    deps = Pkg.dependencies()
    want = ("PicardChebyshevNRHO", "HaloKeeping", "OrdinaryDiffEqVerner", "DoubleFloats", "StaticArrays", "CairoMakie")
    vers = sort([string(d.name, " ", d.version === nothing ? "" : d.version,
                        d.git_revision === nothing ? "" : " @" * d.git_revision[1:min(end, 7)])
                 for d in values(deps) if d.name in want])
    return string("# generated by scripts/$script on ", Dates.format(now(), "yyyy-mm-dd HH:MM"),
                  ", commit ", git_commit(), ", Julia ", VERSION, ", run time ",
                  @sprintf("%.0f s", runtime_s), "\n# ", join(vers, "; "), "\n")
end

function write_csv(path, header::Vector{String}, rows::Vector; comment = "")
    open(path, "w") do io
        print(io, comment)
        println(io, join(header, ","))
        for r in rows
            for x in r
                x isa AbstractString && occursin(',', x) && error("write_csv: comma in field \"$x\"")
            end
            println(io, join([x isa AbstractFloat ? @sprintf("%.6e", x) : string(x) for x in r], ","))
        end
    end
end

function read_csv(path)
    lines = filter(l -> !startswith(l, "#") && !isempty(l), readlines(path))
    header = split(lines[1], ",")
    rows = [split(l, ",") for l in lines[2:end]]
    return [Dict(zip(header, r)) for r in rows]
end
num(s) = parse(Float64, s)
