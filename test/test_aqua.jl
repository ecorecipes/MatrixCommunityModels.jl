using Aqua
using MatrixCommunityModels
using Test

@testset "Aqua quality checks" begin
    # OpenCommunity is owned by sibling package CategoricalPopulationDynamics and re-exported here;
    # project, jacobian, and linearise extend upstream stack verbs for OpenCommunity as part of this package's public API.
    Aqua.test_all(
        MatrixCommunityModels;
        piracies = (treat_as_own = [OpenCommunity],),
    )
end
