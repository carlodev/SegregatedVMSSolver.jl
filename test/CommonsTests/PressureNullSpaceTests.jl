module PressureNullSpaceTests

using Test
using Gridap, GridapDistributed, PartitionedArrays
using SegregatedVMSSolver.Interfaces: pressure_up_to_a_constant

# The constants are the null space of the pressure matrix exactly when the
# pressure space has no Dirichlet DOF on any part (see set_constant_null_space!).
function test_pressure_null_space(distribute, D)
    rank_partition = (D == 2) ? (2, 2) : (2, 2, 1)
    parts = distribute(LinearIndices((prod(rank_partition),)))
    domain = ntuple(i -> isodd(i) ? 0.0 : 1.0, 2 * D)
    cells = ntuple(_ -> 4, D)
    reffe = ReferenceFE(lagrangian, Float64, 1)

    periodic = CartesianDiscreteModel(parts, rank_partition, domain, cells; isperiodic=ntuple(_ -> true, D))
    closed = CartesianDiscreteModel(parts, rank_partition, domain, cells)

    @test pressure_up_to_a_constant(TestFESpace(periodic, reffe; conformity=:H1))
    @test pressure_up_to_a_constant(TestFESpace(closed, reffe; conformity=:H1))
    @test !pressure_up_to_a_constant(TestFESpace(closed, reffe; conformity=:H1, dirichlet_tags="boundary"))
end

function main(distribute)
    @testset "pressure defined up to a constant" begin
        for D in (2, 3)
            test_pressure_null_space(distribute, D)
        end
    end
end

end
