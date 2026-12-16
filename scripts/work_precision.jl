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

for arc in (:displaced, :reference)
    sweep(configs(), arc, NREV, joinpath(RESULTS, "work_precision_$(arc).csv"), "work_precision.jl")
end
