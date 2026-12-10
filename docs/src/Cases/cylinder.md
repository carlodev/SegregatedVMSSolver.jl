# Cylinder

![Flow around a cylinder](../assets/Cyx.png)

The Cylinder case shows how meshes created in [`gmsh`](https://gmsh.info/) are managed, and the vortex shedding behind a cylinder.
The user has to create a proper mesh in [`gmsh`](https://gmsh.info/) setting the following physical boundaries:
- `inlet` for the inlet
- `outlet` for the outlet
- `cylinder` for the cylinder walls
- `limits` for the top and bottom boundaries

The package comes with such a mesh, `models/Cylinder_2D.msh`; `pkgdir(SegregatedVMSSolver)` is the folder where the package is installed.

```julia
using SegregatedVMSSolver
using PartitionedArrays: with_mpi

t0 = 0.0
dt = 0.1
tF = 0.5

Re = 100
D = 2
rank_partition = (2, 2)   # with a Gmsh mesh, only the number of parts counts: 4
mesh_file = pkgdir(SegregatedVMSSolver, "models", "Cylinder_2D.msh")

sprob = StabilizedProblem(SUPG(1))
timep = TimeParameters(t0=t0, dt=dt, tF=tF)
physicalp = PhysicalParameters(Re=Re)
solverp = SolverParameters()
exportp = ExportParameters(printinitial=false, printmodel=false)

meshp = MeshParameters(rank_partition, D, mesh_file)
simparams = SimulationParameters(timep, physicalp, solverp, exportp)

mcase = Cylinder(meshp, simparams, sprob)
SegregatedVMSSolver.solve(mcase, with_mpi)
```

Run the script on 4 processes: `mpiexecjl --project=. -n 4 julia cylinder.jl` (see [MPI Run](../mpi.md)).
