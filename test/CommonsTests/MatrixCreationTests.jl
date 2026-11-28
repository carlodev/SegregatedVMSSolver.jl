module MatrixCreationTests

using Test
using SegregatedVMSSolver.ParametersDef
using LinearAlgebra, Parameters
using PartitionedArrays, SparseArrays
using Gridap, GridapDistributed
using Gridap: FESpaces

using SegregatedVMSSolver.MatrixCreation

using SegregatedVMSSolver.MatrixCreation: allocate_all_matrices_vectors, hrz_lumped_mass, inverse_row_sums!


# HRZ-lumped mass of the vector Lagrangian space of `order` on the serial
# `model`, and the row sums of its consistent mass matrix.
function lumped_masses(model, order)
    D = num_cell_dims(model)
    V = TestFESpace(model, ReferenceFE(lagrangian, VectorValue{D,Float64}, order))
    dΩ = Measure(Triangulation(model), 2 * order)
    v = get_fe_basis(V)
    rowsums = assemble_vector(∫(v ⋅ VectorValue(ntuple(_ -> 1.0, D)))dΩ, V)
    return hrz_lumped_mass(V, dΩ, D), rowsums
end

# A model of one cell: the reference polytope `p`, of dimension `D`.
reference_cell(p, D) = Gridap.Geometry.UnstructuredDiscreteModel(Gridap.Geometry.UnstructuredGrid(ReferenceFE{D}, p))

function hrz_tests()
    @testset "HRZ lumped mass" begin
        # Reference P2 triangle, |K| = 1/2, 2 components: |K|/19 at the
        # vertices and 16|K|/57 at the edge nodes. The row sums vanish at
        # the vertices.
        hrz, rowsums = lumped_masses(reference_cell(TRI, 2), 2)
        @test sort(hrz) ≈ [fill(1 / 38, 6); fill(8 / 57, 6)]
        @test minimum(abs, rowsums) < 1e-15

        # Reference P2 tetrahedron, |K| = 1/6, 3 components: |K|/36 at the
        # vertices and 4|K|/27 at the edge nodes. The row sums are -|K|/20
        # at the vertices.
        hrz, rowsums = lumped_masses(reference_cell(TET, 3), 2)
        @test sort(hrz) ≈ [fill(1 / 216, 12); fill(2 / 81, 18)]
        @test minimum(rowsums) ≈ -1 / 120

        # The two lumpings are the same on affine P1, Q1 and Q2 cells.
        quads = CartesianDiscreteModel((0, 2, 0, 1), (4, 3))
        for (model, order) in ((quads, 1), (quads, 2), (simplexify(quads), 1))
            hrz, rowsums = lumped_masses(model, order)
            @test hrz ≈ rowsums
        end

        # Positive, and adds up to D |Ω|, for any element and order.
        for (model, order) in ((quads, 3), (simplexify(quads), 2), (simplexify(quads), 3))
            hrz, _ = lumped_masses(model, order)
            @test all(>(0), hrz)
            @test sum(hrz) ≈ 2 * 2
        end
    end
end


function main(u_adv, p0, params, simcase)

    hrz_tests()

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

        # inv_ML is the inverse of the HRZ-lumped mass. The periodic velocity
        # space has no Dirichlet DOFs, so the lumped mass adds up to D |Ω|,
        # with Ω = (-0.5, 0.5)².
        mass = hrz_lumped_mass(params.V, params.dΩ, 2)
        @test sum(mass) ≈ 2.0
        @test reduce(&, map((inv_m, m) -> inv_m ≈ 1 ./ m, own_values(matrices.inv_ML), own_values(mass)); init=true)

        # lumping = :rowsum: the inverse row sums of ML, and a warning if a
        # row sum is not positive.
        ML = matrices.ML
        inv_rowsums = inverse_row_sums!(pzeros(partition(axes(ML, 1))), ML)
        rowsums = ML * pones(partition(axes(ML, 2)))
        @test reduce(&, map((inv_r, r) -> inv_r ≈ 1 ./ r, own_values(inv_rowsums), own_values(rowsums)); init=true)
        negative_ML = copy(ML)
        map(A -> rmul!(nonzeros(A), -1), partition(negative_ML))
        @test_logs (:warn, r"row sums of ML are not positive") inverse_row_sums!(pzeros(partition(axes(ML, 1))), negative_ML)
    end

end


end
