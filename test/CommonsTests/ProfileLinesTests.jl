module ProfileLinesTests

using Test
using Gridap
using Gridap.Geometry: Grid, get_face_labeling, get_face_entity, add_tag!
using GridapDistributed
using PartitionedArrays
using HDF5
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef: FEProblem
using SegregatedVMSSolver.ExportUtility: ProfileExporter, write_profile_step!, chord_coordinates, chord_vectors,
    geometry_map, reference_coordinates, outside_distance, pack_steps
using SegregatedVMSSolver.ReadAirfoilResults: SurfaceData

# A box in the chord frame, x/c ∈ (-0.5, 2), y/c ∈ (-1, 1) (and z ∈ (0, 0.5)),
# pitched by α and shifted to the leading edge (0.1, -0.2), chord 2. A "body"
# made of two plates on interior faces, y/c = ±0.25 for 0 ≤ x/c ≤ 1 (tag
# "plate"): the top lines start at 0.25, the bottom ones at -0.25 on the body,
# and both at 0 in the wake and upstream. The fields are linear, which the FE
# spaces of any order represent exactly.
const α, CHORD, LE = 5.0, 2.0, [0.1, -0.2]

function plate_model(parts, rank_partition, D)
    domain = D == 2 ? (-0.5, 2.0, -1.0, 1.0) : (-0.5, 2.0, -1.0, 1.0, 0.0, 0.5)
    cells = D == 2 ? (10, 8) : (10, 8, 2)
    (tx, ty), (nx, ny) = chord_vectors(α)
    to_mesh(q) = D == 2 ?
        Point(LE[1] + CHORD * (q[1] * tx + q[2] * nx), LE[2] + CHORD * (q[1] * ty + q[2] * ny)) :
        Point(LE[1] + CHORD * (q[1] * tx + q[2] * nx), LE[2] + CHORD * (q[1] * ty + q[2] * ny), q[3])
    model = CartesianDiscreteModel(parts, rank_partition, domain, cells; map=to_mesh)
    spec = ProfileLines(xc=[0.3], α=α, chord=CHORD, leading_edge=LE)
    map(local_views(model)) do m
        labels = get_face_labeling(m)
        entity = maximum(maximum, labels.d_to_dface_to_entity) + 1
        face_entity = get_face_entity(labels, D - 1)
        for (f, X) in enumerate(get_cell_coordinates(Grid(ReferenceFE{D - 1}, m)))
            q = [chord_coordinates(spec, x) for x in X]
            on_plate = any(h -> all(c -> abs(c[2] - h) < 1e-9, q), (0.25, -0.25)) &&
                       all(c -> -1e-9 <= c[1] <= 1 + 1e-9, q)
            on_plate && (face_entity[f] = entity)
        end
        add_tag!(labels, "plate", [entity])
    end
    return model
end

function sample_lines(distribute, rank_partition, D, order, dir, spec)
    parts = distribute(LinearIndices((prod(rank_partition),)))
    model = plate_model(parts, rank_partition, D)
    Ω = Triangulation(model)
    problem = FEProblem(parts, model, nothing, nothing, nothing, nothing, Ω, Measure(Ω, 2), 2)
    u(x) = D == 2 ? VectorValue(1 + x[1] - 2x[2], 2 + 0.5x[1] + x[2]) :
           VectorValue(1 + x[1] - 2x[2] + x[3], 2 + 0.5x[1] + x[2] - x[3], 3x[3] - x[1])
    p(x) = D == 2 ? 3 + x[1] - x[2] : 3 + x[1] - x[2] + 2x[3]
    V = FESpace(model, ReferenceFE(lagrangian, VectorValue{D,Float64}, order))
    Q = FESpace(model, ReferenceFE(lagrangian, Float64, order))
    e = ProfileExporter(problem, spec; dir)
    write_profile_step!(e, 0.1, interpolate(u, V), interpolate(p, Q))
    write_profile_step!(e, 0.2, interpolate(x -> 2u(x), V), interpolate(x -> 2p(x), Q))
    return problem, e, u, p
end

function test_profile_lines(distribute, D, order)
    spec = ProfileLines(name="lines", xc=[0.3, 0.55, 1.5, -0.25], α=α, chord=CHORD, leading_edge=LE,
        y_top=0.75, y_bottom=-0.75, npoints=7, stretching=1.3, tag="plate", fields=["uh", "ph"])
    nz = D == 2 ? 1 : 3 # z = nothing: the planes of the wall nodes, z = 0, 0.25, 0.5
    L = 4 * 2 * nz
    N = L * 7
    mktempdir() do dir
        problem, e, u, p = sample_lines(distribute, D == 2 ? (2, 2) : (2, 2, 1), D, order, dir, spec)
        folder = joinpath(dir, "lines")
        @test sort(readdir(folder)) == ["geometry.h5", "lines_0.1.h5", "lines_0.2.h5"]
        file = pack_steps(folder) # the layout of the single-file export, checked below
        @test e.nlines == L && e.npoints == N && e.nmissing == 0

        h5open(file) do f
            X = read(f["nodes"])
            @test size(X) == (D, N)
            @test all(==(1), read(f["found"]))
            @test read(f["time"]) == [0.1, 0.2]
            uh, ph = read(f["uh"]), read(f["ph"])
            @test size(uh) == (D, N, 2) && size(ph) == (N, 2)
            exact_u = reduce(hcat, [collect(u(Point(c...)).data) for c in eachcol(X)])
            exact_p = [p(Point(c...)) for c in eachcol(X)]
            @test maximum(abs.(uh[:, :, 1] .- exact_u)) < 1e-11
            @test maximum(abs.(uh[:, :, 2] .- 2exact_u)) < 1e-11
            @test maximum(abs.(ph[:, 1] .- exact_p)) < 1e-11

            # Lines: by station, then side, then z.
            on_body = repeat([true, true, false, false], inner=2nz)
            side = repeat(Int8[1, -1], inner=nz, outer=4)
            @test read(f["line_side"]) == side
            @test read(f["line_wall"]) == Int8.(on_body)
            y0 = read(f["line_y0"])
            @test all(abs.(y0 .- ifelse.(on_body, 0.25 .* side, 0.0)) .< 1e-12)
            @test read(f["line_xc"]) == repeat([0.3, 0.55, 1.5, -0.25], inner=2nz)
            D == 3 && @test read(f["line_z"]) == repeat([0.0, 0.25, 0.5], outer=8)

            # Each line: from y0 to y_top or y_bottom, normal to the chord,
            # spacing growing by `stretching`.
            y, distance, line = read(f["y"]), read(f["distance"]), read(f["line"])
            @test line == repeat(1:L, inner=7)
            for l in 1:L
                pts = (l-1)*7+1:l*7
                q = [chord_coordinates(spec, X[:, k]) for k in pts]
                @test all(c -> abs(c[1] - read(f["line_xc"])[l]) < 1e-12, q)
                @test [c[2] for c in q] ≈ y[pts] atol = 1e-12
                @test y[pts[1]] ≈ y0[l] atol = 1e-14
                @test y[pts[end]] ≈ (side[l] == 1 ? 0.75 : -0.75)
                gaps = diff(distance[pts])
                @test all(gaps[2:end] ./ gaps[1:end-1] .≈ 1.3)
            end
        end

        # The same lines and values on one part.
        mktempdir() do dir1
            sample_lines(distribute, D == 2 ? (1, 1) : (1, 1, 1), D, order, dir1, spec)
            h5open(pack_steps(joinpath(dir1, "lines"))) do f1
                h5open(file) do f
                    @test read(f1["nodes"]) == read(f["nodes"])
                    @test read(f1["uh"]) ≈ read(f["uh"]) atol = 1e-12
                    @test read(f1["ph"]) ≈ read(f["ph"]) atol = 1e-12
                end
            end
        end

        # Reading: statistics of the two samples u and 2u (mean 1.5u,
        # covariance 0.5 uᵢuⱼ), in the chord frame.
        d = ProfileData(file)
        @test length(d.xc) == L && d.npoints == 7 && d.times == [0.1, 0.2] && all(d.found)
        st = profile_statistics(d)
        @test st.nsamples == 2
        u1 = read_profile_field(d, "uh", 1)
        (tx, ty), (nx, ny) = chord_vectors(α)
        h5open(file) do f
            um = read(f["uh"])[:, :, 1]
            @test u1[1, :] ≈ tx .* um[1, :] .+ ty .* um[2, :]
            @test u1[2, :] ≈ nx .* um[1, :] .+ ny .* um[2, :]
        end
        @test st.mean ≈ 1.5 .* u1
        @test st.stress[1, :] ≈ 0.5 .* u1[1, :] .^ 2
        @test st.stress[D == 2 ? 3 : 4, :] ≈ 0.5 .* u1[1, :] .* u1[2, :]
        @test st.p_mean ≈ 1.5 .* read_profile_field(d, "ph", 1)
        @test profile_statistics(d; from=0.15).nsamples == 1
        # The folder reads as the packed file.
        df = ProfileData(folder)
        @test df.times == d.times && df.nodes == d.nodes && df.xc == d.xc
        @test profile_statistics(df).mean == st.mean && profile_statistics(df).stress == st.stress

        # One line, or the average over z (the fields are linear in z: the
        # average over z = 0, 0.25, 0.5 is the line at z = 0.25).
        top = line_profile(d, st.mean, 0.56; side=:bottom, z=0.25)
        @test top.xc == 0.55 && length(top.y) == 7 && top.y[1] ≈ -0.25
        avg = line_profile(d, st.mean, 0.55; side=:bottom)
        @test avg.values ≈ top.values
        @test avg.z == (D == 2 ? [0.0] : [0.0, 0.25, 0.5])
        @test line_profile(d, st.p_mean, 1.5).values isa Vector

        # The file reads as a SurfaceData too.
        s = SurfaceData(file)
        @test s.fields == ["uh", "ph"] && size(s.nodes, 2) == N
        @test SurfaceData(folder).times == s.times

        # Restart from t = 0.1: the later samples are dropped.
        ProfileExporter(problem, spec; dir, restart_time=0.1)
        @test ProfileData(folder).times == [0.1]
        h5open(pack_steps(folder)) do f
            @test read(f["time"]) == [0.1]
            @test size(f["uh"]) == (D, N, 1) && size(f["ph"]) == (N, 1)
        end

        # Points outside the mesh (x/c = 3): NaN, reported.
        out = ProfileLines(name="out", xc=[0.55, 3.0], α=α, chord=CHORD, leading_edge=LE,
            y_top=0.75, y_bottom=nothing, npoints=5, tag="plate", z=D == 3 ? [0.1] : nothing)
        e = ProfileExporter(problem, out; dir)
        @test e.nlines == 2 && e.nmissing == 5
        write_profile_step!(e, 0.1, interpolate(u, FESpace(problem.model, ReferenceFE(lagrangian, VectorValue{D,Float64}, order))), nothing)
        h5open(pack_steps(joinpath(dir, "out"))) do f
            @test read(f["found"]) == [ones(Int8, 5); zeros(Int8, 5)]
            uh = read(f["uh"])
            @test all(isfinite, uh[:, 1:5, 1]) && all(isnan, uh[:, 6:10, 1])
        end

        # y_top below the upper plate: the top line would start on the lower one.
        low = ProfileLines(name="low", xc=[0.3], α=α, chord=CHORD, leading_edge=LE, y_top=0.1, tag="plate")
        @test_throws ErrorException ProfileExporter(problem, low; dir)
    end
end

# Newton's method in a thin, distorted cell far from the origin: the round-off
# of ξ (eps |x| / h ~ 1e-10) is above any absolute tolerance on the steps.
function test_thin_cell()
    h = 1e-6
    Xc = [Point(10.0, 10.0), Point(10.01, 10.0), Point(10.0, 10.0 + h), Point(10.01, 10.0 + 1.3h)]
    for ξ_exact in (Point(0.3, 0.7), Point(0.0, 0.0), Point(1.0, 0.5))
        x, _ = geometry_map(:ncube, Xc, ξ_exact)
        ξ, converged = reference_coordinates(:ncube, Xc, x)
        @test converged
        @test maximum(abs, Tuple(ξ - ξ_exact)) < 1e-8
    end
    x, _ = geometry_map(:ncube, Xc, Point(0.5, 1.5)) # outside
    ξ, converged = reference_coordinates(:ncube, Xc, x)
    @test !converged || outside_distance(:ncube, ξ) > 0.4
end

function main(distribute)
    test_thin_cell()
    @test_throws AssertionError ProfileLines(xc=[0.5], α=0.0, y_top=-0.1)
    @test_throws AssertionError ProfileLines(xc=[0.5], α=0.0, y_top=nothing, y_bottom=nothing)
    @test ProfileLines(xc=0.5:0.1:0.7, α=0.0).y_bottom == -0.1
    for D in (2, 3), order in (1, 2)
        @testset "profile lines D=$D order=$order" begin
            test_profile_lines(distribute, D, order)
        end
    end
end

end
