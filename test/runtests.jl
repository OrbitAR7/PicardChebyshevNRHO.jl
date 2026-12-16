using PicardChebyshevNRHO
using Test
using LinearAlgebra
using StaticArrays
import ForwardDiff

include("kepler_closed_form.jl")

@testset "PicardChebyshevNRHO" verbose = true begin
    include("test_aqua.jl")
    include("test_chebyshev.jl")
    include("test_picard.jl")
    include("test_problems.jl")
    include("test_gauss_legendre.jl")
    include("test_metrics.jl")
    include("test_nrho.jl")
end
