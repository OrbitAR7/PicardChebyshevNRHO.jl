# results/summary.md from the CSV results. Never edit summary.md by hand.
#
#   julia --project=scripts scripts/summary.jl

include("common.jl")

const FAMILIES = ["Vern9", "Gauss-Legendre 8 (Sundman time)", "Gauss-Legendre 6 (Sundman time)",
                  "MCPI (uniform segments)", "MCPI (Sundman-spaced segments)", "MCPI (Sundman time)"]

e(x) = @sprintf("%.1e", x)
f0(x) = @sprintf("%.0f", x)

function header_lines(path)
    filter(l -> startswith(l, "#"), readlines(path))
end

function cheapest(rows, fam, target; warm = nothing)
    ok = filter(r -> r["status"] == "ok" && r["family"] == fam && num(r["stm_rev1"]) <= target &&
                     (warm === nothing || r["warm"] == string(warm)), rows)
    isempty(ok) && return nothing
    return ok[argmin([num(r["evals_per_rev"]) for r in ok])]
end

function work_precision_table(io, rows, targets)
    println(io, "| Family | STM error target (1 rev) | Cheapest configuration | Evaluations / rev | Sequential depth / rev | Wall time / rev [ms] | STM error, 1 rev | Scaled defect, 1 rev | Position error, rev 10 [km] | Mahalanobis, rev 10 |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|")
    for fam in FAMILIES, t in targets
        r = cheapest(rows, fam, t)
        if r === nothing
            println(io, "| $fam | $(e(t)) | not reached | | | | | | | |")
        else
            println(io, "| $fam | $(e(t)) | $(r["label"]) | $(f0(num(r["evals_per_rev"]))) | $(f0(num(r["depth_per_rev"]))) | ",
                    @sprintf("%.2f", 1e3 * num(r["wall_s_per_rev"])), " | $(e(num(r["stm_rev1"]))) | $(e(num(r["defect_rev1"]))) | ",
                    "$(e(num(r["pos_km_rev10"]))) | $(e(num(r["mahalanobis_rev10"]))) |")
        end
    end
end

function warm_table(io, disp, ref, target)
    println(io, "| Family | Start | Arc | Cheapest configuration | Evaluations / rev | Iterations / segment |")
    println(io, "|---|---|---|---|---|---|")
    for fam in FAMILIES[5:6], warm in (false, true), (name, rows) in (("displaced", disp), ("reference", ref))
        r = cheapest(rows, fam, target; warm)
        r === nothing && continue
        println(io, "| $fam | $(warm ? "warm" : "cold") | $name | $(r["label"]) | $(f0(num(r["evals_per_rev"]))) | ",
                @sprintf("%.1f", num(r["iters_per_segment"])), " |")
    end
end

function defect_vs_error(io, rows)
    ok = filter(r -> r["status"] == "ok", rows)
    ratio = [num(r["stm_rev1"]) / max(num(r["defect_rev1"]), 1e-18) for r in ok]
    above = count(>(1), ratio)
    s = sort(ratio)
    q(p) = s[clamp(round(Int, p * length(s)), 1, length(s))]
    println(io, "Over all $(length(ok)) runs on the displaced arc, the one-revolution STM error divided by the scaled ",
            "symplectic defect of the same STM has median $(e(q(0.5))) (10th percentile $(e(q(0.1))), ",
            "90th $(e(q(0.9)))); the error exceeds the defect in $above of $(length(ok)) runs.")
end

function exponent_table(io, rows, targets)
    fams = ["MCPI (Sundman time)", "MCPI (Sundman-spaced segments)", "Gauss-Legendre 8 (Sundman time)",
            "Gauss-Legendre 6 (Sundman time)"]
    println(io, "| Family | α | Runs failed | " * join(["Cheapest at $(e(t)) | Evaluations / rev" for t in targets], " | ") * " |")
    println(io, "|---|---|---|" * repeat("---|---|", length(targets)))
    for fam in fams, α in ("1.0", "1.5", "2.0")
        r = filter(x -> x["family"] == fam && num(x["alpha"]) == parse(Float64, α), rows)
        isempty(r) && continue
        nf = count(x -> x["status"] != "ok", r)
        cells = String[]
        for t in targets
            c = cheapest(r, fam, t)
            append!(cells, c === nothing ? ["not reached", ""] : [replace(c["label"], r" α=\d\.\d" => ""), f0(num(c["evals_per_rev"]))])
        end
        println(io, "| $fam | $α | $nf of $(length(r)) | " * join(cells, " | ") * " |")
    end
end

function long_arc_table(io, rows, cfg)
    println(io, "| Configuration | Evaluations / rev | Rev | Position error [km] | STM error | Scaled defect | Mahalanobis |")
    println(io, "|---|---|---|---|---|---|---|")
    for c in cfg
        fam, lab = c["family"], c["label"]
        name = fam == "Vern9" ? lab : "$fam, $lab"
        for k in (1, 10, 20, 30)
            r = only(filter(x -> x["family"] == fam && x["label"] == lab && x["rev"] == string(k), rows))
            println(io, "| $(k == 1 ? name : "") | $(k == 1 ? f0(num(c["evals_per_rev"])) : "") | $k | ",
                    "$(e(num(r["pos_km"]))) | $(e(num(r["stm"]))) | $(e(num(r["defect"]))) | $(e(num(r["mahalanobis"]))) |")
        end
    end
end

function main()
    pd = joinpath(RESULTS, "work_precision_displaced.csv")
    pr = joinpath(RESULTS, "work_precision_reference.csv")
    pl = joinpath(RESULTS, "long_arc.csv")
    pc = joinpath(RESULTS, "long_arc_configs.csv")
    ps = joinpath(RESULTS, "sundman_exponent.csv")
    disp, ref, la, cfg, sx = read_csv(pd), read_csv(pr), read_csv(pl), read_csv(pc), read_csv(ps)
    refrows = filter(r -> r["family"] == "reference", la)
    open(joinpath(RESULTS, "summary.md"), "w") do io
        println(io, "# Results\n")
        println(io, "Generated by `scripts/summary.jl` from the CSV files in this folder. Do not edit by hand.\n")
        println(io, "Provenance of the inputs:\n\n```")
        foreach(l -> println(io, l), vcat(header_lines(pd), header_lines(pr), header_lines(pl), header_lines(ps)))
        println(io, "```\n")
        println(io, "Case: the southern 9:2 L2 NRHO of HaloKeeping.jl (period 6.562 days, perilune 3249 km, ",
                "largest Floquet multiplier −2.19), started at apolune. Reference: Vern9 in Double64 at 1e-26. ",
                "Navigation covariance: Davis et al. (2017) low level, 1/3 km and 1/3 cm/s per axis (1σ); ",
                "process noise: their SRP equivalent, 3.0444e-16 m²/s³ per axis. One evaluation is one evaluation ",
                "of the 42 variational equations (state and STM). Sequential depth counts evaluations that must ",
                "follow one another if all independent ones run in parallel. Wall time is single-threaded, the ",
                "fastest of three runs on one core of an Apple-silicon laptop; compare it between methods only.\n")

        println(io, "## 1. Accuracy against cost, ten revolutions, displaced arc\n")
        println(io, "The displaced arc starts 1σ of navigation error from the reference and drifts up to about 6100 km ",
                "from it in ten revolutions. For each family, the cheapest configuration that reaches each one-revolution ",
                "STM error target. Figure: `figures/work_precision.png`.\n")
        work_precision_table(io, disp, (1e-9, 2e-12))
        nfail = count(r -> r["status"] != "ok", disp)
        println(io, "\nRuns that failed (Picard or fixed-point iteration did not converge): $nfail of $(length(disp)).\n")

        println(io, "## 2. Warm start and segmentation\n")
        println(io, "Cheapest MCPI configuration with one-revolution STM error ≤ 2e-12, cold and warm, on both arcs. ",
                "A warm start reuses the previous revolution's converged nodes as the initial guess. On the reference ",
                "arc the orbit repeats itself to about 1e-11, so that guess is nearly the answer: a best case.\n")
        warm_table(io, disp, ref, 2e-12)
        u = cheapest(disp, "MCPI (uniform segments)", 2e-12)
        s = cheapest(disp, "MCPI (Sundman time)", 2e-12)
        if u !== nothing && s !== nothing
            println(io, @sprintf("\nUniform segments cost %.1f times as many evaluations as segments in Sundman time for the same STM error.",
                                 num(u["evals_per_rev"]) / num(s["evals_per_rev"])))
        end
        println(io)

        println(io, "## 3. Sundman exponent\n")
        println(io, "dt = r₂^α ds with α = 1, 1.5 and 2 on the displaced arc, ten revolutions. Step and segment counts ",
                "are per revolution; schedules and step lengths are designed on the reference orbit for each α. ",
                "Cheapest configuration reaching each one-revolution STM error target. Data: `sundman_exponent.csv`.\n")
        exponent_table(io, sx, (1e-9, 2e-12))
        println(io)

        println(io, "## 4. Symplectic defect against STM error\n")
        defect_vs_error(io, disp)
        println(io)

        println(io, "## 5. Thirty revolutions on the reference arc\n")
        println(io, "Configurations: for each family, the cheapest one with one-revolution STM error ≤ 2e-12 in section 1, ",
                "plus Vern9 at 1e-13 and 1e-10. Evaluation counts are on the reference arc (a best case for warm starts). ",
                "Mahalanobis: the integrator's state error in units of the reference covariance (navigation plus process noise). ",
                "Figure: `figures/long_arc.png`.\n")
        long_arc_table(io, la, cfg)
        r30 = only(filter(r -> r["rev"] == "30", refrows))
        println(io, @sprintf("\nReference quantities at revolution 30: ‖Φ(t₃₀, 0)‖ = %.1e, RSS position σ = %.1e km. ",
                             num(r30["stm"]), num(r30["pos_km"])),
                @sprintf("One ulp of the state amplified by ‖Φ‖ is %.1e km.", to_km(eps() * num(r30["stm"]))))
    end
end

main()
