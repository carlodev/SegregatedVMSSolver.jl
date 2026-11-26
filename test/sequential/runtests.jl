using SegregatedVMSSolver
using Parameters,PartitionedArrays
using Test


@testset "Sequential" begin include( joinpath("SequentialTests.jl")) end

