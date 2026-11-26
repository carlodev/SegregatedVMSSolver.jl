module RestartTests

using Test
using SegregatedVMSSolver
using Gridap
using GridapDistributed
using PartitionedArrays
using CSV
using DataFrames
using NearestNeighbors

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

    restart_df = DataFrame(CSV.File(simcase.simulationp.intialp.restartfile))
    tree, s = CP.create_search_tree(restart_df)
    @test tree isa BruteTree
    @test s == 2

    uh = CP.restart_uh_field(D, s, tree, restart_df)
    ph = CP.restart_ph_field(tree, s, restart_df)
    @test uh isa Function
    @test ph isa Function

    # The restart fields can be interpolated on the FE spaces.
    @test interpolate(uh, U(0.0)) isa GridapDistributed.DistributedCellField
    @test interpolate(ph, P(0.0)) isa GridapDistributed.DistributedCellField
    return true
end

# A 3D restart file: velocity and pressure must be looked up with the three
# coordinates of the point.
function test_restart_3d()
    df = DataFrame(Points_0=[0.0, 0.0], Points_1=[0.0, 0.0], Points_2=[0.0, 1.0],
        uh_0=[1.0, 2.0], uh_1=[3.0, 4.0], uh_2=[5.0, 6.0], ph=[7.0, 8.0])
    tree, s = CP.create_search_tree(df)
    @test s == 3

    x = VectorValue(0.0, 0.0, 0.9) # nearest to the second point
    @test CP.restart_uh_field(3, s, tree, df)(x) == VectorValue(2.0, 4.0, 6.0)
    @test CP.restart_ph_field(tree, s, df)(x) == 8.0

    # A 2D restart file used for a 3D case: looked up in the plane z = 0.
    df2 = DataFrame(Points_0=[0.0, 1.0], Points_1=[0.0, 0.0], Points_2=[0.0, 0.0],
        uh_0=[1.0, 2.0], uh_1=[3.0, 4.0], uh_2=[0.0, 0.0], ph=[7.0, 8.0])
    tree2, s2 = CP.create_search_tree(df2)
    @test s2 == 2
    x2 = VectorValue(0.9, 0.0, 0.5)
    @test CP.restart_uh_field(3, s2, tree2, df2)(x2) == VectorValue(2.0, 4.0, 0.0)
    @test CP.restart_ph_field(tree2, s2, df2)(x2) == 8.0
end


function main(distribute)
    @test test_restart_airfoil((2, 2), distribute, 2)
    test_restart_3d()
end


end
