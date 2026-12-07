module PETScCopyTests

using Test
using LinearAlgebra
using SparseArrays
using Gridap, GridapDistributed, PartitionedArrays
import SegregatedVMSSolver
using SegregatedVMSSolver.SolverOptions: copy_to_petsc!

const GP = SegregatedVMSSolver.SolverOptions.GridapPETSc

# A distributed FE matrix: Q1 Laplacian plus mass, 2D, on 4 parts.
function fe_matrix(distribute)
    parts = distribute(LinearIndices((4,)))
    model = CartesianDiscreteModel(parts, (2, 2), (0, 1, 0, 1), (6, 6))
    V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1))
    U = TrialFESpace(V)
    dΩ = Measure(Triangulation(model), 2)
    return assemble_matrix((u, v) -> ∫(∇(u) ⋅ ∇(v) + u * v)dΩ, U, V)
end

# x[i] = i: a product with x sees an entry put in the wrong column.
global_ids(index_partition) = PVector(map(r -> Float64.(local_to_global(r)), index_partition), index_partition)

# Largest difference between B x (PETSc) and A x (Julia) on the own rows.
function max_product_difference(B, A)
    x = global_ids(partition(axes(A, 2)))
    y_julia = A * x
    y_petsc = pzeros(partition(axes(A, 1)))
    Y = convert(GP.PETScVector, y_petsc)
    mul!(Y, B, convert(GP.PETScVector, x))
    copy!(y_petsc, Y)
    d = map((a, b) -> maximum(abs, a .- b; init=0.0), own_values(y_petsc), own_values(y_julia))
    return PartitionedArrays.getany(reduction(max, d; destination=:all))
end

# A copy of A without the off-diagonal entries of the first own row of each part.
function drop_first_row_couplings(A)
    A0 = copy(A)
    map(partition(A0), partition(axes(A0, 1)), partition(axes(A0, 2))) do a, rows, cols
        lid = first(own_to_local(rows))
        row_gid = local_to_global(rows)[lid]
        col_gids = local_to_global(cols)
        for j in 1:size(a, 2), k in nzrange(a, j)
            (a.rowval[k] == lid && col_gids[j] != row_gid) && (a.nzval[k] = 0.0)
        end
        dropzeros!(a)
    end
    return A0
end

function main(distribute)
    @testset "checked copy into PETSc" begin
        GP.with(args=String[]) do
            A = fe_matrix(distribute)
            B = convert(GP.PETScMatrix, A)

            # New values, same pattern (the ghost rows stay zero).
            map(partition(A)) do a
                a.nzval .*= 1 .+ (1:length(a.nzval)) ./ length(a.nzval)
            end
            @test max_product_difference(B, A) > 1e-3
            copy_to_petsc!(B, A)
            @test max_product_difference(B, A) < 1e-12

            # The PETSc matrix lacks entries of A: every part throws. PETSc
            # also prints its own error message for the refused rows.
            B0 = convert(GP.PETScMatrix, drop_first_row_couplings(A))
            @test_throws ErrorException copy_to_petsc!(B0, A)
        end
    end
end

end
