# Accuracy against cost over ten revolutions of the 9:2 NRHO (about 66 days),
# for Vern9, Gauss-Legendre in Sundman time, and MCPI with three
# segmentations, on the displaced arc (the main case) and on the reference
# arc. Writes results/work_precision_<arc>.csv.
#
#   julia --project=scripts scripts/work_precision.jl

include("common.jl")

const NREV = 10

function configs()
    cs = Config[]
    append!(cs, vern9_config.(10.0 .^ (-6:-1:-14)))
    for s in (6, 8), K in (12, 16, 20, 25, 30, 40, 50, 60, 80)
        push!(cs, gl_config(s, K))
    end
    for tol in (1e-10, 1e-14), N in (16, 24, 32)
        for K in (50, 75, 100, 150, 200, 300)
            push!(cs, mcpi_config(:uniform, K, N; tol))
        end
        for K in (6, 8, 10, 15, 20, 30, 40), warm in (false, true)
            push!(cs, mcpi_config(:spaced, K, N; tol, warm))
            push!(cs, mcpi_config(:transformed, K, N; tol, warm))
        end
    end
    for K in (6, 8, 10, 15), warm in (false, true)   # long segments need a high degree
        push!(cs, mcpi_config(:spaced, K, 48; warm))
        push!(cs, mcpi_config(:transformed, K, 48; warm))
    end
    return cs
end

function run_arc(arc::Symbol)
    t0 = time()
    x0 = initial_state(arc)
    tr = truth(arc, NREV)
    _, Pt = reference_covariance(arc, tr)
    tout = PERIOD .* (1:NREV)
    header = ["family", "label", "stages", "K", "N", "tol", "warm", "status", "evals_per_rev", "depth_per_rev",
              "wall_s_per_rev", "iters_per_segment",
              "pos_km_rev1", "stm_rev1", "defect_rev1", "pos_km_rev10", "vel_mm_s_rev10", "stm_rev10",
              "defect_rev10", "max_step_defect", "mahalanobis_rev10"]
    rows = Vector{Any}[]
    cs = configs()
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
                                       e10.stm, e10.defect, maxdef, e10.mahalanobis]))
            @printf("[%3d/%3d] %-32s %-28s %8.0f evals/rev  stm1 %.1e\n", i, length(cs), c.family, c.label,
                    p.evaluations / NREV, e1.step_stm)
        catch err
            msg = replace(first(split(sprint(showerror, err), '\n')), "," => ";")
            push!(rows, vcat(base, Any["failed: " * msg], fill("", 13)))
            @printf("[%3d/%3d] %-32s %-28s FAILED %s\n", i, length(cs), c.family, c.label, msg[1:min(end, 60)])
        end
    end
    write_csv(joinpath(RESULTS, "work_precision_$(arc).csv"), header, rows;
              comment = provenance("work_precision.jl", time() - t0) * "# arc: $arc\n")
end

run_arc(:displaced)
run_arc(:reference)
