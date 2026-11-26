module MatrixCreationTests

using Test
using SegregatedVMSSolver.ParametersDef
using LinearAlgebra, Parameters
using PartitionedArrays, SparseArrays
using Gridap, GridapDistributed
using Gridap: FESpaces

using SegregatedVMSSolver.MatrixCreation

using SegregatedVMSSolver.MatrixCreation: allocate_all_matrices_vectors


function main(u_adv, p0, params, simcase)

    @testset "Matrix Creation Tests" begin
        (; U, P) = params

        (; t0, dt) = time_params(simcase)
        (; save_sim_dir) = export_params(simcase)


        Ut0 = U(t0)
        Pt0 = P(t0)

        Ut0_1 = U(t0 + dt)
        Pt0_1 = P(t0 + dt)

        params.Utn, params.Ptn, params.Utn1, params.Ptn1 = Ut0, Pt0, Ut0_1, Pt0_1


        matrices = initialize_matrices(u_adv, params, simcase)
        matrices = allocate_all_matrices_vectors(u_adv, params, simcase)
        update_all_matrices_vectors!(matrices, u_adv, params, simcase)
        vec = initialize_vectors(matrices, u_adv, p0)

        @test matrices isa SegregatedMatrices
        @test vec isa SegregatedVectors
    end

end


end