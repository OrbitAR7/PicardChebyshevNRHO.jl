# The Sundman exponent: dt = r₂^α ds with α = 1, 1.5 and 2, for MCPI in
# Sundman time, MCPI with Sundman-spaced segments and Gauss-Legendre in
# Sundman time, over ten revolutions of the displaced arc. Larger α shortens
# the perilune segments and lengthens the apolune ones (the ratio of segment
# lengths in time is (r_apo / r_peri)^α: 22, 103 and 480). Writes
# results/sundman_exponent.csv.
#
# For α = 2 in the two-body problem s is proportional to the true anomaly;
# α = 3/2 is the intermediate anomaly. Here r₂ is the distance from the Moon.
#
#   julia --project=scripts scripts/sundman_exponent.jl

include("common.jl")

const NREV = 10
const ALPHAS = (1.0, 1.5, 2.0)

function configs()
    cs = Config[]
    for α in ALPHAS
        for s in (6, 8), K in (8, 10, 12, 16, 20, 25, 30, 40, 50, 60, 80)
            push!(cs, gl_config(s, K; α))
        end
        for kind in (:transformed, :spaced), K in (4, 6, 8, 10, 15, 20, 30), N in (16, 24, 32),
            tol in (1e-10, 1e-14), warm in (false, true)
            push!(cs, mcpi_config(kind, K, N; tol, warm, α))
        end
    end
    return cs
end

sweep(configs(), :displaced, NREV, joinpath(RESULTS, "sundman_exponent.csv"), "sundman_exponent.jl")
