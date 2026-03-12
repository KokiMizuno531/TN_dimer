using Test

include("count_dimer.jl")

@testset "dimer_tensor local rule" begin
    @test dimer_tensor(1, 0, 0, 0) == 1
    @test dimer_tensor(0, 1, 0, 0) == 1
    @test dimer_tensor(0, 0, 1, 0) == 1
    @test dimer_tensor(0, 0, 0, 1) == 1

    @test dimer_tensor(0, 0, 0, 0) == 0
    @test dimer_tensor(1, 1, 0, 0) == 0
    @test dimer_tensor(1, 1, 1, 0) == 0
end

@testset "known small-board counts" begin
    # Values are exact counts of perfect matchings on rectangular grids.
    @test count_dimer_tiling(1, 1) == BigInt(0)
    @test count_dimer_tiling(1, 2) == BigInt(1)
    @test count_dimer_tiling(2, 1) == BigInt(1)
    @test count_dimer_tiling(2, 2) == BigInt(2)
    @test count_dimer_tiling(2, 3) == BigInt(3)
    @test count_dimer_tiling(3, 2) == BigInt(3)
    @test count_dimer_tiling(3, 3) == BigInt(0)
    @test count_dimer_tiling(4, 4) == BigInt(36)
end

@testset "basic invariants" begin
    # Symmetry under swapping H and W
    for h in 1:5, w in 1:5
        @test count_dimer_tiling(h, w) == count_dimer_tiling(w, h)
    end

    # Odd number of sites cannot be perfectly matched
    for h in 1:5, w in 1:5
        if isodd(h * w)
            @test count_dimer_tiling(h, w) == BigInt(0)
        end
    end
end

@testset "invalid input" begin
    @test_throws ArgumentError count_dimer_tiling(0, 2)
    @test_throws ArgumentError count_dimer_tiling(2, 0)
end
