module SurfaceExportTests

using Test
using Gridap
using GridapDistributed
using PartitionedArrays
using HDF5
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef: FEProblem
using SegregatedVMSSolver.ExportUtility: SurfaceExporter, write_step!

# Surface export of the whole boundary of a unit square/cube, for analytic
# fields that the FE spaces represent exactly:
#   u = (y, 0[, 0]): a shear flow, friction (∇uᵀ·n)·t = -1 on the faces y = 0 and y = 1;
#   p = x + 2y [+ 3z].
function test_surface_export(distribute, D, order)
    rank_partition = D == 2 ? (2, 2) : (2, 2, 1)
    parts = distribute(LinearIndices((prod(rank_partition),)))
    n = 4
    domain = D == 2 ? (0, 1, 0, 1) : (0, 1, 0, 1, 0, 1)
    model = CartesianDiscreteModel(parts, rank_partition, domain, ntuple(_ -> n, D))
    Ω = Triangulation(model)
    problem = FEProblem(parts, model, nothing, nothing, nothing, nothing, Ω, Measure(Ω, 2), 2)

    u(x) = D == 2 ? VectorValue(x[2], 0.0) : VectorValue(x[2], 0.0, 0.0)
    p(x) = D == 2 ? x[1] + 2x[2] : x[1] + 2x[2] + 3x[3]
    V = FESpace(model, ReferenceFE(lagrangian, VectorValue{D,Float64}, order))
    Q = FESpace(model, ReferenceFE(lagrangian, Float64, order))
    uh, ph = interpolate(u, V), interpolate(p, Q)

    mktempdir() do dir
        e = SurfaceExporter(problem, "boundary", ["uh", "ph", "friction"]; order, dir)
        write_step!(e, 0.1, uh, ph)
        write_step!(e, 0.2, uh, ph)

        h5open(joinpath(dir, "boundary.h5")) do f
            # Nodes of a Lagrangian space of order `order` on the boundary.
            m = order * n + 1
            nnodes = m^D - (m - 2)^D
            x = read(f["nodes"])
            @test size(x) == (D, nnodes)
            @test length(unique(eachcol(x))) == nnodes
            @test read(f["time"]) == [0.1, 0.2]
            @test sort(unique(read(f["owner"]))) == 1:prod(rank_partition)

            pv, uv, fr = read(f["ph"]), read(f["uh"]), read(f["friction"])
            @test size(pv) == (nnodes, 2)
            @test size(uv) == (D, nnodes, 2)
            @test maximum(abs.(pv[:, 2] .- [p(Point(c...)) for c in eachcol(x)])) < 1e-12
            @test maximum(abs.(uv[:, :, 2] .- reduce(hcat, [collect(u(Point(c...)).data) for c in eachcol(x)]))) < 1e-12

            normals, tangents = read(f["normals"]), read(f["tangents"])
            @test all(c -> abs(sum(abs2, c) - 1) < 1e-12, eachcol(normals))
            @test maximum(abs.(sum(normals .* tangents; dims=1))) < 1e-12

            # Friction on the open faces y = 0 and y = 1 (not on an edge,
            # where the value depends on the face that evaluates the node).
            inside(c) = all(i -> i == 2 || 0 < c[i] < 1, 1:D)
            on_y_faces = [inside(c) && (c[2] == 0 || c[2] == 1) for c in eachcol(x)]
            @test count(on_y_faces) == 2 * (m - 2)^(D - 1)
            @test all(fr[on_y_faces, 2] .≈ -1)
        end
    end
end

function main(distribute)
    for D in (2, 3), order in (1, 2)
        @testset "surface export D=$D order=$order" begin
            test_surface_export(distribute, D, order)
        end
    end
end

end
