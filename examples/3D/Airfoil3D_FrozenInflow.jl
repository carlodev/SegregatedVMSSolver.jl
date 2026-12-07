# 3D airfoil on a small domain, with the inflow of a 2D run on a wider domain
# (as Hosseini et al. 2016 with a RANS), synthetic eddies on the inlet:
# FrozenInflow.jl, next to this file.
#
# One file, snapshot.csv: the whole 2D run at one time after its averaging
# window, every point with
#   - the velocity uh and the pressure ph at that time: the initial condition;
#   - the average uh_avg: the velocity on the inlet and on the limits, frozen.
# The 2D run: TimeParameters(time_window=(t_a, t_b)) and
# ExportParameters(vtu_export=["uh", "ph", "uh_avg"]), its .vtu at t >= t_b
# saved by ParaView: File > Save Data, CSV, point data, Precision 10.
# Columns Points:0, Points:1 (or x, y), uh:0, uh:1, uh_avg:0, uh_avg:1, ph;
# z is not used. With other names, e.g. x, y, z, u, v, u_avg, v_avg, p:
#   InflowField(snapshot; velocity=["u_avg", "v_avg"]) and
#   FrozenInflowCase(...; velocity=["u", "v"], pressure="p").
#
# The 2D mesh has the airfoil at the same place and angle of attack as this
# mesh, whose tags are inlet (straight or curved), limits, outlet, airfoil
# (and the periodic zm, zp).

using PartitionedArrays
using SyntheticEddyMethod
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolverOptions

include(joinpath(@__DIR__, "FrozenInflow.jl"))
using .FrozenInflow

mesh_file = joinpath(@__DIR__, "..", "..", "models", "sd7003s_3D_small.msh")
snapshot = joinpath(@__DIR__, "snapshot.csv")

C = 1.0   # the inlet is the plane x = -C, 1c in front of the airfoil
Hz = 0.2  # span, z from 0 to Hz


function petsc_options_cstm()
      return "-vel_ksp_type gmres -vel_ksp_gmres_restart 500  -vel_ksp_rtol 1.e-8 -vel_pc_type gamg -vel_ksp_converged_reason \
            -pres_ksp_type cg -pres_pc_type gamg -pres_ksp_rtol 1.e-4 -pres_ksp_converged_reason -ksp_atol 0.0"
end


t0 = 0.0
dt = 0.002
tF = 15.0

Re = 60_000
D = 3
backend = with_mpi
rank_partition = (80, 1, 1)


sprob = StabilizedProblem(VMS(1))
# No ramp (t_endramp = t0, the default): the run starts from a developed flow.
timep = TimeParameters(t0=t0, dt=dt, tF=tF)

physicalp = PhysicalParameters(Re=Re) # u_in = [1, 0, 0]: the eddies are convected at |u_in|

# Synthetic eddies on the inlet x = -C, added to the frozen average there:
# turbulence intensity TI, eddies of size σ in a band around the airfoil, y
# from -0.5 to 0.5, over the whole span. Keep the band away from the limits.
TI = 0.01
σ = 0.05
Vboxinfo = VirtualBox((-0.5, 0.5), (0.0, Hz); σ=σ)
turbulencep = TurbulenceParameters(TI, Vboxinfo, physicalp, PlaneInlet(x_inlet=-C))

solverp = SolverParameters(M=25, Number_Skip_Expansion=1e5, petsc_options=petsc_options_cstm(), matrix_freq_update=5)
exportp = ExportParameters(printinitial=false, printmodel=false, name_tags=["airfoil"], fieldexport=[["ph","friction","force"]])


meshp = MeshParameters(rank_partition, D, mesh_file)

simparams = SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)


# Boundary values: uh_avg at the nodes of the inlet and the limits (linear on
# the nearest points). Initial condition: uh and ph of the nearest point of
# the file, as a restart (ph shifted to mean 0 on the outlet); method=:linear
# in FrozenInflowCase to interpolate. Every process reads the file.
inflow = InflowField(snapshot; velocity="uh_avg")
simcase = FrozenInflowCase(meshp, simparams, sprob; inflow, snapshot, velocity="uh", pressure="ph")


SegregatedVMSSolver.solve(simcase, backend)


# mpiexecjl -n 80 julia --project=. examples/3D/Airfoil3D_FrozenInflow.jl
