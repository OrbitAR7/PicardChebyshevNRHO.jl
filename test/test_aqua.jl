using Aqua

@testset "package hygiene (Aqua)" begin
    # EstimationToolkit and LiouvilleMixtures are not loaded by the package:
    # they are listed so that Julia resolves HaloKeeping's unregistered
    # dependencies from the pinned [sources].
    Aqua.test_all(PicardChebyshevNRHO; stale_deps = (ignore = [:EstimationToolkit, :LiouvilleMixtures],))
end
