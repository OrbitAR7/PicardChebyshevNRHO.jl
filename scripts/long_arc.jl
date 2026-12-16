# Thirty revolutions of the 9:2 NRHO (about 197 days) without control: error
# growth of the state and STM, the symplectic defect, and the integrator's
# state error in units of the propagated navigation uncertainty.
# Writes results/long_arc.csv and results/long_arc_configs.csv.
#
# The arc is the reference arc (it must stay on the NRHO for 30 revolutions),
# on which a warm start reuses an almost periodic solution: its evaluation
# counts here are a best case; the displaced-arc sweep gives the realistic ones.
#
# Which configurations: for each family in results/work_precision_displaced.csv,
# the cheapest (evaluations per revolution) whose one-revolution STM relative
# error is at most STM_TARGET (accuracy matched at one revolution), plus Vern9
# at 1e-13 (HaloKeeping's propagation tolerance) and 1e-10 (a looser common
# setting). The selection uses the same case as the reported runs; it is a
# choice of operating point, not a tuning of the methods.
#
#   julia --project=scripts scripts/long_arc.jl   (after work_precision.jl)

include("common.jl")

const NREV = 30
const STM_TARGET = 2e-12

function rebuild(r)
    fam = r["family"]
    K = isempty(r["K"]) ? 0 : parse(Int, r["K"])
    fam == "Vern9" && return vern9_config(num(r["tol"]))
    startswith(fam, "Gauss-Legendre") && return gl_config(parse(Int, r["stages"]), K)
    kind = fam == "MCPI (uniform segments)" ? :uniform : fam == "MCPI (Sundman-spaced segments)" ? :spaced :
           fam == "MCPI (Sundman time)" ? :transformed : error("unknown family $fam")
    return mcpi_config(kind, K, parse(Int, r["N"]); tol = num(r["tol"]), warm = r["warm"] == "true")
end

function select_configs()
    rows = filter(r -> r["status"] == "ok", read_csv(joinpath(RESULTS, "work_precision_displaced.csv")))
    chosen = Config[]
    for fam in unique(r["family"] for r in rows)
        ok = filter(r -> r["family"] == fam && num(r["stm_rev1"]) <= STM_TARGET, rows)
        isempty(ok) && (@warn "no configuration of $fam reaches $STM_TARGET"; continue)
        best = ok[argmin([num(r["evals_per_rev"]) for r in ok])]
        push!(chosen, rebuild(best))
    end
    for tol in (1e-13, 1e-10)
        any(c -> c.family == "Vern9" && c.params[:tol] == tol, chosen) || push!(chosen, vern9_config(tol))
    end
    return chosen
end

function main()
    t0 = time()
    tr = truth(:reference, NREV)
    chk = truth_check(:reference, NREV)
    _, Pt = reference_covariance(:reference, tr)
    tout = PERIOD .* (1:NREV)
    cs = select_configs()
    rows = Vector{Any}[]
    crow = Vector{Any}[]
    for c in cs
        p, wall = timed(c, X_REF, tout; reps = 1)
        push!(crow, Any[c.family, c.label, p.evaluations / NREV, depth(c, p) / NREV, wall / NREV])
        for k in 1:NREV
            e = errors(p, tr, k, Pt[k])
            push!(rows, Any[c.family, c.label, k, e.pos_km, e.vel_mm_s, e.stm, e.step_stm, e.defect,
                            e.step_defect, e.mahalanobis])
        end
        @printf("%-32s %-28s %7.0f evals/rev  rev30: %.2e km, stm %.1e, mahalanobis %.1e\n", c.family, c.label,
                p.evaluations / NREV, rows[end][4], rows[end][6], rows[end][10])
    end
    # reference quantities per revolution: ‖Φ(tₖ, 0)‖ and the propagated position σ
    for k in 1:NREV
        σpos = to_km(sqrt(Float64(sum(Pt[k][i, i] for i in 1:3))))
        push!(rows, Any["reference", "Vern9 Double64 tol 1e-26", k, σpos, NaN,
                        opnorm(Float64.(tr.stms[k])), NaN, scaled_symplectic_defect(tr.stms[k]), NaN, NaN])
    end
    comment = provenance("long_arc.jl", time() - t0) *
              @sprintf("# reference check (tol 1e-24 vs 1e-26 at rev %d): state %.1e, STM relative %.1e\n# reference rows: pos_km = RSS position sigma [km], stm = norm of Phi(t_k, 0)\n",
                       NREV, chk.state, chk.stm)
    write_csv(joinpath(RESULTS, "long_arc.csv"),
              ["family", "label", "rev", "pos_km", "vel_mm_s", "stm", "step_stm", "defect", "step_defect", "mahalanobis"],
              rows; comment)
    write_csv(joinpath(RESULTS, "long_arc_configs.csv"),
              ["family", "label", "evals_per_rev", "depth_per_rev", "wall_s_per_rev"], crow;
              comment = provenance("long_arc.jl", time() - t0))
end

main()
