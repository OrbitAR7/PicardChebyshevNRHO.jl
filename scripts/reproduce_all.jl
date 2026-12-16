# Regenerate every result, figure and results/summary.md from a clean checkout:
#
#   julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
#   julia --project=scripts scripts/reproduce_all.jl
#
# About 10 minutes on a laptop, most of it the Double64 reference solutions
# (cached in scripts/checkpoints after the first run). No external data.

for s in ("work_precision.jl", "sundman_exponent.jl", "long_arc.jl", "figures.jl", "summary.jl")
    @info "running $s"
    run(`$(Base.julia_cmd()) --project=$(@__DIR__) $(joinpath(@__DIR__, s))`)
end
