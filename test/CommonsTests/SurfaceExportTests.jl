module SurfaceExportTests

using Test
using Gridap
using GridapDistributed
using PartitionedArrays
using HDF5
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef: FEProblem
using SegregatedVMSSolver.ExportUtility: SurfaceExporter, write_step!, pack_steps, step_files, StepSeries, PackedSeries
using SegregatedVMSSolver.ReadAirfoilResults: SurfaceData, force_history, read_field

# Surface export of the whole boundary of a unit square/cube, for analytic
# fields that the FE spaces represent exactly:
#   u = (y, 0[, 0]): a shear flow, friction (∇uᵀ·n)·t = -1 on the faces y = 0 and y = 1;
#   p = x + 2y [+ 3z].
# The forces on the "body" outside the box (n points into the box):
#   whole boundary: ∫ -p n = ∫_Ω ∇p = (1, 2[, 3]), viscous force 0;
#   face y = 0 ("bottom", on two of the four parts): pressure (0, -1/2) in 2D,
#   (0, -2, 0) in 3D, viscous ν (∇u + ∇uᵀ)·n = ν (1, 0[, 0]).
function test_surface_export(distribute, D, order)
    rank_partition = D == 2 ? (2, 2) : (2, 2, 1)
    parts = distribute(LinearIndices((prod(rank_partition),)))
    n = 4
    domain = D == 2 ? (0, 1, 0, 1) : (0, 1, 0, 1, 0, 1)
    model = CartesianDiscreteModel(parts, rank_partition, domain, ntuple(_ -> n, D))
    add_tag_from_tags!(get_face_labeling(model), "bottom", [D == 2 ? 5 : 23]) # the face y = 0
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

        # One file per step, and the geometry, in the folder of the tag; no
        # temporary file left.
        folder = joinpath(dir, "boundary")
        @test sort(readdir(folder)) == ["boundary_0.1.h5", "boundary_0.2.h5", "geometry.h5"]
        h5open(joinpath(folder, "boundary_0.2.h5")) do f
            @test HDF5.attrs(f)["time"] == 0.2
            @test sort(keys(f)) == ["friction", "ph", "uh"]
        end

        # Packed into one file, the layout of the single-file export.
        file = pack_steps(folder)
        @test file == joinpath(dir, "boundary.h5")
        h5open(file) do f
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

        # The folder and the packed file read the same.
        sf, sp = SurfaceData(folder), SurfaceData(file)
        @test sf.source.series isa StepSeries && sp.source.series isa PackedSeries
        @test sf.nodes == sp.nodes && sf.times == sp.times == [0.1, 0.2] && sf.fields == sp.fields
        @test all(read_field(sf, name, k) == read_field(sp, name, k) for name in sf.fields, k in 1:2)
        @test SurfaceData(dir; tag="boundary").source.series isa StepSeries # the folder before the file

        # A new run removes the steps of the earlier one.
        ν = 0.1
        e = SurfaceExporter(problem, "boundary", ["ph", "force"]; order, dir, ν)
        @test isempty(step_files(folder))
        pressure, viscous = write_step!(e, 0.1, uh, ph)
        @test pressure ≈ collect(1.0:D)
        @test maximum(abs, viscous) < 1e-12

        # The faces y = 0 are on two of the four parts only.
        e = SurfaceExporter(problem, "bottom", ["ph", "force"]; order, dir, ν)
        for t in (0.1, 0.2, 0.3)
            pressure, viscous = write_step!(e, t, uh, ph)
        end
        @test pressure ≈ (D == 2 ? [0.0, -0.5] : [0.0, -2.0, 0.0]) atol = 1e-12
        @test viscous ≈ [ν; zeros(D - 1)] atol = 1e-12

        bottom = joinpath(dir, "bottom")
        s = SurfaceData(bottom)
        @test s.fields == ["ph", "force"]
        @test s.span == 1.0
        h = force_history(s)
        @test h.time == [0.1, 0.2, 0.3]
        @test size(h.pressure) == size(h.viscous) == (3, 3)
        @test h.pressure[1:D, 3] ≈ pressure && h.viscous[1:D, 3] ≈ viscous
        @test read_field(s, "force", 2) == hcat(h.pressure[:, 2], h.viscous[:, 2])
        @test force_history(SurfaceData(pack_steps(bottom))) == h
        h5open(joinpath(bottom, "geometry.h5")) do f
            @test read(HDF5.attributes(f)["nu"]) == ν
        end

        # Restart from t = 0.2: the steps after it are removed.
        SurfaceExporter(problem, "bottom", ["ph", "force"]; order, dir, ν, restart_time=0.2)
        s = SurfaceData(bottom)
        @test s.times == [0.1, 0.2]
        @test size(force_history(s).pressure) == (3, 2)
        write_step!(e, 0.3, uh, ph)
        @test SurfaceData(bottom).times == [0.1, 0.2, 0.3]
        # Another set of fields cannot continue the folder.
        @test_throws ErrorException SurfaceExporter(problem, "bottom", ["ph"]; order, dir, restart_time=0.2)
        @test SurfaceData(bottom).times == [0.1, 0.2, 0.3]

        @test_throws ArgumentError SurfaceExporter(problem, "bottom", ["force"]; order, dir)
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
