# 3D airfoil with a turbulent inflow: synthetic eddies (SEM) on a straight inlet.
#
# The domain is a box: the inlet is the plane x = -C, the far field the
# rectangle [-C, L] × [-C, C], extruded over the span Hz and periodic in z.
# The eddies enter at the nodes of the tag "inlet" on the plane x = -C
# (PlaneInlet), which is the plane of the eddies of the SEM.
#
# Mesh (not in the repository): a hybrid mesh with a straight inlet, from AGmsh,
# with the tags inlet, outlet, limits, airfoil (and zm, zp), periodic in z:
#
#     info = DomainInfo(dimension = 3, AoA = 4.0, C = 6.0, Hz = 0.2, elements = AGmsh.TETRA(),
#                       hybrid = true, inlet_shape = :straight)
#     create_geofile("sd7003s.csv", divs, info, bl, sizes)   # -> sd7003s_3D_hybrid.geo
#
# (see AGmsh/examples/06_hybrid_mesh.jl for divs, bl and sizes). With
# elements = AGmsh.HEX() a surface that does not recombine to all quads gives
# prisms, which GridapGmsh does not read.
#
# - The angle of attack rotates the airfoil in the mesh. The free stream stays
#   along x, normal to the inlet: the SEM convects the eddies along x.
# - The mesh has to resolve the eddies, of size σ, from the inlet to the airfoil
#   inside the band of the virtual box, or they are damped on the way.

using PartitionedArrays
using SyntheticEddyMethod
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolverOptions

mesh_file = joinpath(@__DIR__, "..", "..", "models", "sd7003s_3D_hybrid.msh")

# Domain of the mesh: DomainInfo(C, Hz) of AGmsh.
C = 6.0   # the inlet is the plane x = -C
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
# The free stream and the eddies grow together from 0 to t_endramp.
timep = TimeParameters(t0=t0, dt=dt, tF=tF, t_endramp=2.0)

physicalp = PhysicalParameters(Re=Re) # u_in = [1, 0, 0]

# Synthetic eddies: turbulence intensity TI (isotropic, u' = TI |u_in|), eddies
# of size σ in a band around the airfoil, y from -1 to 1, over the whole span.
# Outside the band the inflow is the uniform free stream; keep the band away
# from the limits, which have the free stream as Dirichlet condition.
# Eddies: about 16 (2 + 2σ)(Hz + 2σ)/σ², 4032 here. Each inlet node in the band
# sums all of them at every step.
TI = 0.01
σ = 0.05
Vboxinfo = VirtualBox((-1.0, 1.0), (0.0, Hz); σ=σ)
turbulencep = TurbulenceParameters(TI, Vboxinfo, physicalp, PlaneInlet(x_inlet=-C))

# The inflow reaches the right-hand sides at the matrix updates only (ROADMAP,
# Phase 3, item 10): the eddies change the solution every matrix_freq_update
# steps. matrix_freq_update=1 gives them at every step, at the cost of an
# assembly per step.
solverp = SolverParameters(M=25, Number_Skip_Expansion=1e5, petsc_options=petsc_options_cstm(), matrix_freq_update=5)
# Surface export of the airfoil wall, with the pressure and viscous force on
# it: the folder Results/airfoil, one file per step (see
# examples/PostProcessing/AirfoilPostProcessing.jl).
# On many processes, do not write the model and the initial conditions.
exportp = ExportParameters(printinitial=false, printmodel=false, name_tags=["airfoil"], fieldexport=[["ph","friction","force"]])


meshp = MeshParameters(rank_partition, D, mesh_file)

simparams = SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)


AirfoilCase = Airfoil(meshp, simparams, sprob)


SegregatedVMSSolver.solve(AirfoilCase, backend)


# mpiexecjl -n 80 julia --project=. examples/3D/Airfoil3D_PlaneInlet.jl
