# Figures from the CSV results: accuracy against cost, and error growth over
# thirty revolutions. Writes results/figures/*.{pdf,png}.
#
#   julia --project=scripts scripts/figures.jl

include("common.jl")
using CairoMakie

# categorical slots in fixed order (validated default palette, light surface),
# with a marker and line style per family so the figures read in greyscale
const STYLE = Dict(
    "Vern9" => (color = "#257de0", marker = :circle, linestyle = :solid),
    "Gauss-Legendre 8 (Sundman time)" => (color = "#f47230", marker = :utriangle, linestyle = :dash),
    "Gauss-Legendre 6 (Sundman time)" => (color = "#00b894", marker = :dtriangle, linestyle = :dot),
    "MCPI (uniform segments)" => (color = "#f2a600", marker = :rect, linestyle = :dashdot),
    "MCPI (Sundman-spaced segments)" => (color = "#ee7fac", marker = :diamond, linestyle = :dash),
    "MCPI (Sundman time)" => (color = "#008a17", marker = :xcross, linestyle = :solid),
)
const ORDER = ["Vern9", "Gauss-Legendre 8 (Sundman time)", "Gauss-Legendre 6 (Sundman time)",
               "MCPI (uniform segments)", "MCPI (Sundman-spaced segments)", "MCPI (Sundman time)"]
const INK = "#191919"
const INK2 = "#666666"

set_theme!(Theme(fontsize = 12, Axis = (xgridcolor = (:black, 0.08), ygridcolor = (:black, 0.08),
                                         xminorgridvisible = false, yminorgridvisible = false,
                                         topspinevisible = false, rightspinevisible = false,
                                         xlabelcolor = INK, ylabelcolor = INK, xticklabelcolor = INK2,
                                         yticklabelcolor = INK2)))

# tick marks at whole decades (every `step` decades) labelled 10ⁿ
function decades(lo, hi; step = 1)
    ks = floor(Int, log10(lo)):step:ceil(Int, log10(hi))
    sup = Dict('0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴', '5' => '⁵', '6' => '⁶', '7' => '⁷',
               '8' => '⁸', '9' => '⁹', '-' => '⁻')
    return (10.0 .^ ks, ["10" * map(c -> sup[c], string(k)) for k in ks])
end

# lower-left envelope: the configurations no cheaper configuration beats
function pareto(x, y)
    o = sortperm(x)
    keep = Int[]
    best = Inf
    for i in o
        if y[i] < best
            push!(keep, i)
            best = y[i]
        end
    end
    return x[keep], y[keep]
end

function work_precision_figure()
    rows = filter(r -> r["status"] == "ok", read_csv(joinpath(RESULTS, "work_precision_displaced.csv")))
    fig = Figure(size = (900, 380))
    axa = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "evaluations per revolution",
               ylabel = "STM relative error, one revolution", title = "(a) accuracy against cost",
               titlealign = :left, titlesize = 13)
    axb = Axis(fig[1, 2]; xscale = log10, yscale = log10, xlabel = "evaluations per revolution",
               ylabel = "scaled symplectic defect, one revolution",
               title = "(b) symplectic defect of the same STMs", titlealign = :left, titlesize = 13)
    linkaxes!(axa, axb)
    for ax in (axa, axb)
        ax.xticks = ([1e3, 3e3, 1e4, 3e4, 1e5], ["1 000", "3 000", "10 000", "30 000", "100 000"])
        ax.yticks = decades(1e-17, 1e-4; step = 2)
    end
    for fam in ORDER
        r = filter(r -> r["family"] == fam, rows)
        isempty(r) && continue
        x = num.(getindex.(r, "evals_per_rev"))
        st = STYLE[fam]
        for (ax, col) in ((axa, "stm_rev1"), (axb, "defect_rev1"))
            y = max.(num.(getindex.(r, col)), 1e-17)
            scatter!(ax, x, y; color = (st.color, 0.25), marker = st.marker, markersize = 6)
            px, py = pareto(x, y)
            scatterlines!(ax, px, py; color = st.color, marker = st.marker, markersize = 9, linewidth = 2,
                          linestyle = st.linestyle, label = fam, strokecolor = :white, strokewidth = 1)
        end
    end
    eps_line = eps(Float64)
    for ax in (axa, axb)
        hlines!(ax, [eps_line]; color = INK2, linestyle = :dot, linewidth = 1)
    end
    text!(axa, 1.2e5, eps_line; text = "machine ε", align = (:right, :bottom), color = INK2, fontsize = 10)
    Legend(fig[2, 1:2], axa; orientation = :horizontal, nbanks = 2, framevisible = false, labelsize = 11)
    ylims!(axa, 1e-17, 1e-4)
    xlims!(axa, 5e2, 2e5)
    save(joinpath(FIGURES, "work_precision.pdf"), fig)
    save(joinpath(FIGURES, "work_precision.png"), fig; px_per_unit = 2)
end

function long_arc_figure()
    rows = read_csv(joinpath(RESULTS, "long_arc.csv"))
    ref = filter(r -> r["family"] == "reference", rows)
    revs = num.(getindex.(ref, "rev"))
    Φnorm = num.(getindex.(ref, "stm"))
    σpos = num.(getindex.(ref, "pos_km"))
    fig = Figure(size = (900, 640))
    kw = (yscale = log10, xlabel = "revolution (6.56 days each)", titlealign = :left, titlesize = 13)
    ax = [Axis(fig[1, 1]; ylabel = "position error [km]", title = "(a) state error", kw...),
          Axis(fig[1, 2]; ylabel = "relative error of Φ(tₖ, 0)", title = "(b) STM error", kw...),
          Axis(fig[2, 1]; ylabel = "scaled defect of Φ(tₖ, 0)", title = "(c) symplectic defect", kw...),
          Axis(fig[2, 2]; ylabel = "error / propagated σ (Mahalanobis)",
               title = "(d) state error against navigation uncertainty", kw...)]
    labels = unique((r["family"], r["label"]) for r in rows if r["family"] != "reference")
    for (fam, lab) in labels
        r = filter(x -> x["family"] == fam && x["label"] == lab, rows)
        k = num.(getindex.(r, "rev"))
        st = STYLE[fam]
        loose = fam == "Vern9" && occursin("1e-10", lab)
        tight = fam == "Vern9" && occursin("1e-14", lab)
        c = loose ? (st.color, 0.45) : st.color
        ls = loose ? :dot : tight ? :dashdot : st.linestyle
        name = fam == "Vern9" ? lab : "$fam, $lab"
        for (a, col) in zip(ax, ("pos_km", "stm", "defect", "mahalanobis"))
            lines!(a, k, max.(num.(getindex.(r, col)), 1e-18); color = c, linewidth = 2,
                   linestyle = ls, label = name)
            scatter!(a, k[1:5:end], max.(num.(getindex.(r, col)), 1e-18)[1:5:end]; color = c, marker = st.marker,
                     markersize = 8, strokecolor = :white, strokewidth = 1)
        end
    end
    # round-off floor: one ulp of the state, amplified like the STM
    floor_km = to_km.(eps(1.0) .* Φnorm)
    lines!(ax[1], revs, floor_km; color = INK2, linestyle = :dot, linewidth = 1.5)
    text!(ax[1], revs[12], floor_km[12] / 3; text = "round-off floor ε‖Φ(tₖ, 0)‖", align = (:left, :top),
          color = INK2, fontsize = 10)
    ax[1].yticks = decades(1e-9, 1e3; step = 2)
    ax[2].yticks = decades(1e-13, 1e-1; step = 2)
    ax[3].yticks = decades(1e-17, 1e-10; step = 1)
    ax[4].yticks = decades(1e-9, 1e2; step = 2)
    hlines!(ax[4], [1.0]; color = INK2, linestyle = :dot, linewidth = 1.5)
    text!(ax[4], 1, 1.0; text = "1σ", align = (:left, :bottom), color = INK2, fontsize = 10)
    Legend(fig[3, 1:2], ax[1]; orientation = :horizontal, nbanks = 3, framevisible = false, labelsize = 10)
    save(joinpath(FIGURES, "long_arc.pdf"), fig)
    save(joinpath(FIGURES, "long_arc.png"), fig; px_per_unit = 2)
end

work_precision_figure()
long_arc_figure()
