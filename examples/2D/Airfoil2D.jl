using PartitionedArrays
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolverOptions


t0 =0.0
dt = 0.01
tF = 5.0

Re = 1000
D = 2
rank_partition = (2,2)
airfoil_mesh_file = joinpath(@__DIR__,"..", "..", "models", "DU89_2D_A1_M.msh")
airfoil_restart_file = joinpath(@__DIR__,"..", "..","restarts", "BL_DU89_2D_A1_M.csv")

backend = with_debug


sprob = StabilizedProblem(VMS(1))
timep = TimeParameters(t0=t0,dt=dt,tF=tF)


solver_options = " -vel_ksp_type gmres -vel_pc_type gamg -vel_ksp_rtol 1.e-4 -vel_ksp_converged_reason \
    -pres_ksp_type cg -pres_pc_type lu  -pres_ksp_rtol 1.e-2 -pres_ksp_converged_reason \
    -ksp_atol 0.0"

physicalp = PhysicalParameters(Re=Re)
solverp = SolverParameters(matrix_freq_update=10,M=10,Number_Skip_Expansion=1e5,petsc_options=solver_options)
# Profile lines, normal to the chord, sampled every 5 steps (read by
# examples/PostProcessing/AirfoilProfiles.jl):
# - Results/body: at x/c = 0.5, 0.55, ..., 0.8, from the upper wall up to
#   y/c = 0.2 and from the lower wall down to y/c = -0.2, the points clustered
#   at the wall (spacing growing by 6% from one point to the next);
# - Results/wake: behind the trailing edge, from the chord line, uniform.
α = 1.0 # angle of attack of the airfoil in the mesh, degrees
profiles = [ProfileLines(name="body", xc=0.5:0.05:0.8, α=α, y_top=0.2, y_bottom=-0.2,
                npoints=80, stretching=1.06, fields=["uh", "ph"], every=5),
            ProfileLines(name="wake", xc=[1.05, 1.25, 1.5, 2.0], α=α, y_top=0.3,
                npoints=61, stretching=1.0, every=5)]

# Surface export of the airfoil wall, with the pressure and viscous force on
# it: the folder Results/airfoil (one file per step), read by
# examples/PostProcessing/AirfoilPostProcessing.jl
exportp = ExportParameters(printinitial=true,printmodel=true,name_tags=["airfoil"], fieldexport=[["uh","ph","friction","force"]],
    profiles=profiles)


meshp= MeshParameters(rank_partition,D,airfoil_mesh_file)
intialp = InitialParameters(airfoil_restart_file)

simparams = SimulationParameters(timep,physicalp,solverp,exportp,intialp)


mcase = Airfoil(meshp,simparams,sprob)


# Write the .vtu fields at every time step while Log/PrintSim.txt exists
# (delete the file to stop): useful to watch the first steps.
mkpath("Log")
touch(joinpath("Log", "PrintSim.txt"))


SegregatedVMSSolver.solve(mcase, backend)









