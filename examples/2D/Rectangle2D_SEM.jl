# 2D rectangle with a turbulent inflow: synthetic eddies (SEM) at the inlet.
#
# The domain is the rectangle [0, Lx] × [-H/2, H/2]. The flow enters on the
# left side, the line x = 0 (tag "inlet"), and leaves on the right side
# (tag "outlet", p = 0). The top and bottom sides (tag "limits") have the free
# stream u_in = [1, 0] as Dirichlet condition. The eddies enter at the inlet
# nodes, PlaneInlet(x_inlet = 0), and the free stream carries them downstream.
#
# The mesh is a structured quad mesh, written by gmsh at every run from Lx, H
# and h below.
#
# The SEM eddies are three-dimensional: in 2D the inflow is the u and v of
# their velocity on the line z = 0 of the virtual box.

using PartitionedArrays
using MPI
using GridapGmsh: gmsh
using SyntheticEddyMethod
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolverOptions


# The case: inlet with the eddies, free stream on the limits, p = 0 at the outlet.
create_new_case(:Box)

function SegregatedVMSSolver.CreateProblem.create_boundary_conditions(simcase::Box, u_free, u_SEM, u_wall)
    u_diri_tags = ["inlet", "limits"]
    u_diri_values = [u_SEM, u_free]
    p_diri_tags = ["outlet"]
    p_diri_values = [0.0]
    return u_diri_tags, u_diri_values, p_diri_tags, p_diri_values
end


"""
    rectangle_mesh(filename; Lx, H, h)

Structured quad mesh of the rectangle [0, Lx] × [-H/2, H/2] with cells of
size `h`, and the tags inlet (x = 0), outlet (x = Lx), limits (y = ±H/2) and
fluid. The inlet corners are in limits, the outlet corners in outlet.
"""
function rectangle_mesh(filename; Lx, H, h)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("rectangle")
    geo = gmsh.model.geo

    p1 = geo.addPoint(0.0, -H / 2, 0.0)
    p2 = geo.addPoint(Lx, -H / 2, 0.0)
    p3 = geo.addPoint(Lx, H / 2, 0.0)
    p4 = geo.addPoint(0.0, H / 2, 0.0)
    bottom = geo.addLine(p1, p2)
    right = geo.addLine(p2, p3)
    top = geo.addLine(p3, p4)
    left = geo.addLine(p4, p1)
    surface = geo.addPlaneSurface([geo.addCurveLoop([bottom, right, top, left])])

    nx = round(Int, Lx / h) + 1 # nodes along x
    ny = round(Int, H / h) + 1  # nodes along y
    foreach(c -> geo.mesh.setTransfiniteCurve(c, nx), (bottom, top))
    foreach(c -> geo.mesh.setTransfiniteCurve(c, ny), (left, right))
    geo.mesh.setTransfiniteSurface(surface)
    geo.mesh.setRecombine(2, surface)
    geo.synchronize()

    gmsh.model.addPhysicalGroup(2, [surface], -1, "fluid")
    gmsh.model.addPhysicalGroup(1, [left], -1, "inlet")
    gmsh.model.addPhysicalGroup(1, [right], -1, "outlet")
    gmsh.model.addPhysicalGroup(1, [bottom, top], -1, "limits")
    gmsh.model.addPhysicalGroup(0, [p1, p4], -1, "limits")
    gmsh.model.addPhysicalGroup(0, [p2, p3], -1, "outlet")

    gmsh.model.mesh.generate(2)
    gmsh.write(filename)
    gmsh.finalize()
    return filename
end


# Domain and mesh
Lx = 8.0  # length, x from 0 to Lx; the inlet is x = 0
H = 4.0   # height, y from -H/2 to H/2
h = 0.05  # cell size: about 2σ/h = 8 cells across an eddy

mesh_file = joinpath(@__DIR__, "..", "..", "models", "Rectangle_2D.msh")

# With MPI, the first process writes the mesh and the others wait for it.
MPI.Init()
MPI.Comm_rank(MPI.COMM_WORLD) == 0 && rectangle_mesh(mesh_file; Lx, H, h)
MPI.Barrier(MPI.COMM_WORLD)


t0 = 0.0
dt = 0.02   # CFL = |u_in| dt / h = 0.4
tF = 16.0   # two flow-through times, Lx/|u_in| = 8

Re = 10_000 # on the length c = 1: ν = 1e-4, the eddies cross the box with little viscous decay
D = 2

# MPI, 4 processes: about 0.5 s per step on a laptop, 7 minutes for the 800
# steps after the compilation. The debug backend, all parts in one process, is
# more than 15 times slower on this mesh.
backend = with_mpi
rank_partition = (2, 2) # 4 parts: mpiexecjl -n 4


solver_options = " -vel_ksp_type gmres -vel_pc_type gamg -vel_ksp_rtol 1.e-6 -vel_ksp_converged_reason \
    -pres_ksp_type cg -pres_pc_type gamg  -pres_ksp_rtol 1.e-4 -pres_ksp_converged_reason \
    -ksp_atol 0.0"

sprob = StabilizedProblem(VMS(1))
# The free stream and the eddies grow together from t0 to t_endramp, from the
# fluid at rest.
timep = TimeParameters(t0=t0, dt=dt, tF=tF, t_endramp=1.0, ramp_type=:sin)

physicalp = PhysicalParameters(Re=Re) # u_in = [1, 0, 0]

# Synthetic eddies: turbulence intensity TI (isotropic, u' = TI |u_in|), eddies
# of size σ in the band -1 < y < 1 of the inlet. Their velocity reaches 2σ
# beyond the band, to |y| = 1.4: the rest of the inlet, and the limits, have
# the uniform free stream.
# In 2D the solver takes the eddies on the line z = 0: the z limits (0, σ/2)
# give one row of eddy positions, z = 0, so the eddy centres fill
# -σ < z < σ, all of them reaching the line z = 0.
TI = 0.05
σ = 0.2
Vboxinfo = VirtualBox((-1.0, 1.0), (0.0, σ / 2); σ=σ)
turbulencep = TurbulenceParameters(TI, Vboxinfo, physicalp, PlaneInlet(x_inlet=0.0))

# The inflow reaches the right-hand sides at the matrix updates only (ROADMAP,
# Phase 3, item 10): matrix_freq_update=1 gives the eddies at every step. An
# eddy crosses the inlet in 2σ/|u_in| = 0.4, 20 steps.
solverp = SolverParameters(M=5, Number_Skip_Expansion=10^5, matrix_freq_update=1, petsc_options=solver_options)
# The .vtu fields every 10 steps (0.2 time units) in Results_vtu.
exportp = ExportParameters(printinitial=true, printmodel=true, vtu_interval=1)


meshp = MeshParameters(rank_partition, D, mesh_file)

simparams = SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)

mcase = Box(meshp, simparams, sprob)


SegregatedVMSSolver.solve(mcase, backend)


# mpiexecjl -n 4 julia --project=. examples/2D/Rectangle2D_SEM.jl


#using SegregatedVMSSolver.CreateVtu
#create_vtu_file("Results_vtu")