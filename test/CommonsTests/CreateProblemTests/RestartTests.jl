module RestartTests

using Test
using SegregatedVMSSolver
using Gridap
using GridapDistributed
using PartitionedArrays
using DataFrames

using SegregatedVMSSolver.CreateProblem
using SegregatedVMSSolver.ParametersDef

const CP = SegregatedVMSSolver.CreateProblem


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

    # The time-average file of restarts/: uh_avg and ph_avg, found by default.
    avg_file = joinpath(@__DIR__, "..", "..", "..", "restarts", "SD7003_2D_timeaverage.csv")
    if isfile(avg_file)
        r = CP.RestartData(avg_file, 3)
        @test r.s == 2
        @test occursin("uh_avg_0", r.used) && occursin("ph_avg", r.used)
    end
end


function main(distribute)
    @test test_restart_airfoil((2, 2), distribute, 2)
    test_restart_3d()
    test_restart_columns()
end


end
