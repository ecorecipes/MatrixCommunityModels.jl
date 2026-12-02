using JET
using MatrixCommunityModels
using Test

@testset "JET static analysis" begin
    JET.test_package(MatrixCommunityModels; target_modules = (MatrixCommunityModels,), toplevel_logger = nothing)
end
