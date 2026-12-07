module RestartTests

using Test
using SegregatedVMSSolver
using Gridap
using GridapDistributed
using PartitionedArrays
using DataFrames
using CSV
using GridapGmsh: GmshDiscreteModel
using Gridap.Geometry: get_node_coordinates

using SegregatedVMSSolver.CreateProblem
using SegregatedVMSSolver.ParametersDef

const CP = SegregatedVMSSolver.CreateProblem

const DU89_MESH = joinpath(@__DIR__, "..", "..", "..", "models", "DU89_2D_A1_M.msh")
const DU89_RESTART = joinpath(@__DIR__, "..", "..", "..", "restarts", "BL_DU89_2D_A1_M_p.csv")


# Restart of the 2D airfoil from its restart file (models/ and restarts/ are
# not versioned: skipped when they are missing).
function test_restart_airfoil(rank_partition, distribute, D)
    airfoil_mesh_file = joinpath(@__DIR__, "..", "..", "..", "models", "DU89_2D_A1_M.msh")
    airfoil_restart_file = joinpath(@__DIR__, "..", "..", "..", "restarts", "BL_DU89_2D_A1_M_p.csv")
    if !(isfile(airfoil_mesh_file) && isfile(airfoil_restart_file))
        @info "RestartTests: airfoil mesh or restart file missing, test skipped"
        return true
    end

    parts = distribute(LinearIndices((prod(rank_partition),)))

    timep = TimeParameters(0.0, 0.1, 1.0)
    physicalp = PhysicalParameters(Re=1000)
    exportp = ExportParameters(printmodel=false)
    intialp = InitialParameters(airfoil_restart_file)
    meshp = MeshParameters(rank_partition, D, airfoil_mesh_file)
    simparams = SimulationParameters(timep, physicalp, SolverParameters(), exportp, intialp)
    simcase = Airfoil(meshp, simparams, StabilizedProblem())

    model = create_model(parts, simcase)
    V, U, P, Q = creation_fe_spaces(simcase, model, create_boundary_conditions(simcase))

    data = CP.RestartData(simcase.simulationp.intialp.restartfile, D)
    @test data.tree isa CP.NearestNeighbors.KDTree
    @test data.method === :nearest
    @test data.s == 2
    @test data.p !== nothing

    uh = CP.restart_uh_field(data, D)
    ph = CP.restart_ph_field(data)

    # The restart fields can be interpolated on the FE spaces.
    @test interpolate(uh, U(0.0)) isa GridapDistributed.DistributedCellField
    @test interpolate(ph, P(0.0)) isa GridapDistributed.DistributedCellField
    return true
end

# A 3D restart file: velocity and pressure looked up with the three
# coordinates of the point.
function test_restart_3d()
    df = DataFrame(Points_0=[0.0, 0.0], Points_1=[0.0, 0.0], Points_2=[0.0, 1.0],
        uh_0=[1.0, 2.0], uh_1=[3.0, 4.0], uh_2=[5.0, 6.0], ph=[7.0, 8.0])
    r = CP.RestartData(df, 3)
    @test r.s == 3

    x = VectorValue(0.0, 0.0, 0.9) # nearest to the second point
    @test CP.restart_uh_field(r, 3)(x) == VectorValue(2.0, 4.0, 6.0)
    @test CP.restart_ph_field(r)(x) == 8.0

    # A 2D restart file used for a 3D case: looked up in the plane z = 0.
    df2 = DataFrame(Points_0=[0.0, 1.0], Points_1=[0.0, 0.0], Points_2=[0.0, 0.0],
        uh_0=[1.0, 2.0], uh_1=[3.0, 4.0], uh_2=[0.0, 0.0], ph=[7.0, 8.0])
    r2 = CP.RestartData(df2, 3)
    @test r2.s == 2
    x2 = VectorValue(0.9, 0.0, 0.5)
    @test CP.restart_uh_field(r2, 3)(x2) == VectorValue(2.0, 4.0, 0.0)
    @test CP.restart_ph_field(r2)(x2) == 8.0

    # The same file for a 2D case: two components.
    @test CP.restart_uh_field(r2, 2)(VectorValue(0.9, 0.0)) == VectorValue(2.0, 4.0)
end

# The names of the columns.
function test_restart_columns()
    x = VectorValue(0.9, 0.1, 0.0) # nearest to the second point
    xy = (; x=[0.0, 1.0], y=[0.0, 0.0])

    # x, y, z and u, v, w, p.
    r = CP.RestartData(DataFrame(; xy..., z=[0.0, 0.0], u=[1.0, 2.0], v=[3.0, 4.0], w=[5.0, 6.0], p=[7.0, 8.0]), 3)
    @test CP.restart_uh_field(r, 3)(x) == VectorValue(2.0, 4.0, 6.0)
    @test CP.restart_ph_field(r)(x) == 8.0

    # ParaView names, Points:0 and U:0, upper case; no z, no w, no pressure.
    df = DataFrame("Points:0" => xy.x, "Points:1" => xy.y, "U:0" => [1.0, 2.0], "U:1" => [3.0, 4.0])
    r = CP.RestartData(df, 3)
    @test CP.restart_uh_field(r, 3)(x) == VectorValue(2.0, 4.0, 0.0)
    @test CP.restart_ph_field(r)(x) == 0.0

    # Point_0 (singular).
    df = DataFrame(Point_0=xy.x, Point_1=xy.y, Point_2=[0, 0], uh_0=[1.0, 2.0], uh_1=[3.0, 4.0])
    @test CP.restart_uh_field(CP.RestartData(df, 2), 2)(VectorValue(0.9, 0.1)) == VectorValue(2.0, 4.0)

    # Both uh and uh_avg: uh with ph by default, uh_avg with ph_avg if asked.
    df = DataFrame(; xy..., uh_0=[1.0, 2.0], uh_1=[3.0, 4.0], ph=[7.0, 8.0],
        uh_avg_0=[10.0, 20.0], uh_avg_1=[30.0, 40.0], ph_avg=[70.0, 80.0])
    r = CP.RestartData(df, 2)
    @test CP.restart_uh_field(r, 2)(x) == VectorValue(2.0, 4.0)
    @test CP.restart_ph_field(r)(x) == 8.0
    r = CP.RestartData(df, 2; velocity="uh_avg")
    @test CP.restart_uh_field(r, 2)(x) == VectorValue(20.0, 40.0)
    @test CP.restart_ph_field(r)(x) == 80.0
    r = CP.RestartData(df, 2; velocity="uh_avg", pressure="ph")
    @test CP.restart_ph_field(r)(x) == 8.0

    # Only the average: found without asking, ParaView separator.
    df = DataFrame("ph_avg" => [7.0, 8.0], "x" => xy.x, "y" => xy.y, "uh_avg:0" => [1.0, 2.0], "uh_avg:1" => [3.0, 4.0])
    r = CP.RestartData(df, 2)
    @test CP.restart_uh_field(r, 2)(x) == VectorValue(2.0, 4.0)
    @test CP.restart_ph_field(r)(x) == 8.0

    # Component names.
    df = DataFrame(; xy..., Ux=[1.0, 2.0], Uy=[3.0, 4.0], Uz=[5.0, 6.0])
    r = CP.RestartData(df, 3; velocity=["Ux", "Uy", "Uz"])
    @test CP.restart_uh_field(r, 3)(x) == VectorValue(2.0, 4.0, 6.0)

    # Rows missing or not finite are dropped.
    df = DataFrame(x=[0.0, 1.0, 0.95], y=[0.0, 0.0, 0.1], u=[1.0, 2.0, NaN], v=[3.0, 4.0, 0.0], p=[7.0, missing, 9.0])
    r = @test_logs (:warn, r"2 of 3 rows dropped") CP.RestartData(df, 2)
    @test size(r.U, 2) == 1
    @test CP.restart_uh_field(r, 2)(x) == VectorValue(1.0, 3.0)

    # Errors that name the columns.
    @test_throws ErrorException CP.RestartData(DataFrame(; xy..., a=[1.0, 2.0]), 2)
    @test_throws ErrorException CP.RestartData(DataFrame(; xy..., u=[1.0, 2.0], v=[3.0, 4.0]), 2; velocity="uh_avg")
    @test_throws ErrorException CP.RestartData(DataFrame(; xy..., u=[1.0, 2.0], v=[3.0, 4.0]), 2; pressure="ph")
    @test_throws ErrorException CP.RestartData(DataFrame(a=[0.0], b=[0.0], u=[1.0], v=[3.0]), 2)

    # The keywords of InitialParameters.
    ip = InitialParameters("file.csv"; restart_velocity="uh_avg", restart_pressure="ph_avg")
    @test ip.restart && ip.restartfile == "file.csv"
    @test ip.restart_velocity == "uh_avg" && ip.restart_pressure == "ph_avg"
    @test InitialParameters("file.csv"; restart_velocity=["u", "v"]).restart_velocity == ["u", "v"]
    @test InitialParameters().restart_velocity == ""
    @test InitialParameters().restart_method === :nearest
    @test InitialParameters("file.csv"; restart_method=:linear).restart_method === :linear
    @test_throws AssertionError InitialParameters("file.csv"; restart_method=:cubic)
    @test_throws ArgumentError CP.RestartData(DataFrame(; xy..., u=[1.0, 2.0], v=[3.0, 4.0]), 2; method=:cubic)

    # The time-average file of restarts/: uh_avg and ph_avg, found by default.
    avg_file = joinpath(@__DIR__, "..", "..", "..", "restarts", "SD7003_2D_timeaverage.csv")
    if isfile(avg_file)
        r = CP.RestartData(avg_file, 3)
        @test r.s == 2
        @test occursin("uh_avg_0", r.used) && occursin("ph_avg", r.used)
    end
end


# Two VectorValues equal within atol (isapprox has no method for them).
vclose(a, b; atol=1e-12) = maximum(abs, (a - b).data) <= atol

# :linear on synthetic files.
function test_restart_linear()
    # A linear field on a 2D grid: exact at a node between the points.
    xs, ys = 0:0.1:1, 0:0.1:1
    pts = [(x, y) for x in xs for y in ys]
    f(x, y) = 1 + 2x - 3y
    g(x, y) = 0.5 - x + y
    h(x, y) = f(x, y) + g(x, y)
    df = DataFrame(x=first.(pts), y=last.(pts), u=[f(q...) for q in pts], v=[g(q...) for q in pts], p=[h(q...) for q in pts])
    r = CP.RestartData(df, 2; method=:linear)
    u, p = CP.restart_uh_field(r, 2), CP.restart_ph_field(r)
    for q in ((0.33, 0.47), (0.51, 0.12), (0.77, 0.81))
        @test vclose(u(VectorValue(q...)), VectorValue(f(q...), g(q...)))
        @test isapprox(p(VectorValue(q...)), h(q...); atol=1e-12)
    end
    @test r.counts == [6, 0, 0]
    # :nearest is not exact there.
    @test !vclose(CP.restart_uh_field(CP.RestartData(df, 2), 2)(VectorValue(0.33, 0.47)), VectorValue(f(0.33, 0.47), g(0.33, 0.47)); atol=1e-3)
    # A point of the file: its values.
    @test u(VectorValue(xs[4], ys[5])) == VectorValue(f(xs[4], ys[5]), g(xs[4], ys[5]))
    # A point repeated: counted once.
    r2 = CP.RestartData(vcat(df, df[1:3, :]), 2; method=:linear)
    @test size(r2.U, 2) == nrow(df) && occursin("3 repeated", r2.used)

    # A uniform field: the plane is the value ± roundoff, not counted as clamped.
    df = DataFrame(x=first.(pts), y=last.(pts), u=fill(1.0, length(pts)), v=fill(0.3, length(pts)))
    r = CP.RestartData(df, 2; method=:linear)
    @test vclose(CP.restart_uh_field(r, 2)(VectorValue(0.33, 0.47)), VectorValue(1.0, 0.3))
    @test r.counts == [1, 0, 0]

    # Just outside the grid, a convex field u = 10x²: the plane gives 10.57 at
    # x = 1.03, above all its points (8.1 and 10): clamped to 10.
    df = DataFrame(x=first.(pts), y=last.(pts), u=[10x^2 for (x, _) in pts], v=zeros(length(pts)))
    r = CP.RestartData(df, 2; method=:linear)
    @test CP.restart_uh_field(r, 2)(VectorValue(1.03, 0.5))[1] == 10.0
    @test r.counts == [1, 0, 1]

    # Points on two lines x = 0 and x = 1 (lines of a boundary-layer mesh),
    # a curved profile along them: at a node between the lines its 8 points
    # are on one line, the plane would extrapolate: the nearest point.
    yl = collect(0:0.01:1)
    xl = 1e-4 .* sin.(37 .* yl)            # lines not quite straight
    df = DataFrame(x=[xl; 1 .+ xl], y=[yl; yl], u=[yl .^ 2; 1 .+ yl .^ 2], v=zeros(2length(yl)))
    r = CP.RestartData(df, 2; method=:linear)
    near = CP.RestartData(df, 2)
    for q in (VectorValue(0.3, 0.506), VectorValue(0.2, 0.123), VectorValue(0.7, 0.9))
        @test CP.restart_uh_field(r, 2)(q) == CP.restart_uh_field(near, 2)(q)
    end
    @test r.counts == [0, 3, 0]
    @test occursin("100.0% on the nearest point", CP.restart_summary(r))

    # 3D: a linear field on a 3D grid, exact inside.
    g3 = 0:0.25:1
    p3 = [(x, y, z) for x in g3 for y in g3 for z in g3]
    lin(x, y, z) = 1 + x - 2y + 3z
    df = DataFrame(x=getindex.(p3, 1), y=getindex.(p3, 2), z=getindex.(p3, 3),
        u=[lin(q...) for q in p3], v=[2 * lin(q...) for q in p3], w=[-lin(q...) for q in p3])
    r = CP.RestartData(df, 3; method=:linear)
    @test r.s == 3
    q = (0.4, 0.55, 0.6)
    @test vclose(CP.restart_uh_field(r, 3)(VectorValue(q...)), VectorValue(lin(q...), 2 * lin(q...), -lin(q...)))
    @test r.counts == [1, 0, 0]
end

# On the DU89 airfoil: the KD-tree finds the nearest point of an exhaustive
# search at every node of the mesh; :linear stays within the data (it
# overshot by up to 2.4 near the wall without the shape check and the clamp).
function test_restart_du89_nodes()
    if !(isfile(DU89_MESH) && isfile(DU89_RESTART))
        @info "RestartTests: airfoil mesh or restart file missing, test skipped"
        return
    end
    X = get_node_coordinates(GmshDiscreteModel(DU89_MESH))
    df = DataFrame(CSV.File(DU89_RESTART))
    px, py = df.Points_0, df.Points_1
    data = CP.RestartData(DU89_RESTART, 2)
    @test size(data.U, 2) == length(px)    # no row dropped: indices as in the file
    nearest = map(X) do x
        i = CP.restart_index(data, x)
        d2 = (px[i] - x[1])^2 + (py[i] - x[2])^2
        best = minimum((px[j] - x[1])^2 + (py[j] - x[2])^2 for j in eachindex(px))
        d2 <= best * (1 + 1e-12)
    end
    @test all(nearest)

    lin = CP.RestartData(DU89_RESTART, 2; method=:linear)
    u = CP.restart_uh_field(lin, 2)
    lo, hi = extrema(df.uh_0)
    @test all(x -> lo <= u(x)[1] <= hi, X)
    @test sum(lin.counts[1:2]) == length(X)
end


function main(distribute)
    @test test_restart_airfoil((2, 2), distribute, 2)
    test_restart_3d()
    test_restart_columns()
    test_restart_linear()
    test_restart_du89_nodes()
end


end
