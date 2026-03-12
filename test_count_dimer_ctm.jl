using Test

include("count_dimer.jl")
include("count_dimer_ctm.jl")

@testset "CTM known values" begin
    @test count_dimer_tiling_ctm(1, 1) == BigInt(0)
    @test count_dimer_tiling_ctm(1, 2) == BigInt(1)
    @test count_dimer_tiling_ctm(2, 2) == BigInt(2)
    @test count_dimer_tiling_ctm(2, 3) == BigInt(3)
    @test count_dimer_tiling_ctm(3, 3) == BigInt(0)
    @test count_dimer_tiling_ctm(4, 4) == BigInt(36)
end

@testset "CTM matches transfer reference" begin
    for h in 1:5, w in 1:5
        @test count_dimer_tiling_ctm(h, w) == count_dimer_tiling(h, w)
    end
end
