using SegregatedVMSSolver
using Parameters,PartitionedArrays
using Test
using MPI

@testset "MPI" begin include( joinpath("MPITests.jl")) end
