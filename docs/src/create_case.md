# Create Your Own Case
The code itself allows the user to create custom cases for their needs: a new case type, with its own boundary conditions, on a Gmsh mesh whose physical groups tag the boundaries.

## Box case
`create_new_case` declares the case `Box`:

```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef   # create_new_case, and the new case
using PartitionedArrays: with_mpi

create_new_case(:Box)
```

Then a method of `create_boundary_conditions` associates a velocity or a pressure to the tags of the mesh. It receives three velocities, functions of `(x, t)` and of `t`:
- `u_free`, the free stream `u_in` of `PhysicalParameters`, with the inflow ramp;
- `u_SEM`, the free stream plus the synthetic eddies when the case has a turbulent inflow (see [Turbulent Inflow](Tools/inflow.md)), otherwise the same as `u_free`;
- `u_wall`, zero.

It returns the tags with a velocity, their values, the tags with a pressure, and their values:

```julia
function SegregatedVMSSolver.CreateProblem.create_boundary_conditions(simcase::Box, u_free, u_SEM, u_wall)
    u_diri_tags = ["inlet", "limits"]
    u_diri_values = [u_SEM, u_free]
    p_diri_tags = ["outlet"]
    p_diri_values = [0.0]
    return u_diri_tags, u_diri_values, p_diri_tags, p_diri_values
end
```

The case is then built and solved as the ready-made ones, here on a Gmsh mesh `box.msh` with the tags `inlet`, `outlet` and `limits`:

```julia
sprob = StabilizedProblem(VMS(1))
timep = TimeParameters(t0=0.0, dt=0.05, tF=10.0, t_endramp=1.0)
physicalp = PhysicalParameters(Re=1000)
solverp = SolverParameters()
exportp = ExportParameters(printinitial=false, printmodel=false)
meshp = MeshParameters((2, 2), 2, "box.msh")   # 4 parts, 2D

simparams = SimulationParameters(timep, physicalp, solverp, exportp)
mcase = Box(meshp, simparams, sprob)
SegregatedVMSSolver.solve(mcase, with_mpi)
```

Run the script on 4 processes: `mpiexecjl --project=. -n 4 julia box.jl` (see [MPI Run](mpi.md)).

The script [`examples/2D/Rectangle2D_SEM.jl`](https://github.com/carlodev/SegregatedVMSSolver.jl/blob/master/examples/2D/Rectangle2D_SEM.jl) is a complete example, with the mesh made by Gmsh and synthetic eddies at the inlet.

## Other velocities

To impose other velocities, define `boundary_velocities` for the case as well. It returns the three velocities that `create_boundary_conditions` receives, in the same order. For example, a parabolic profile on the inlet of a channel of height `H`, centred on y = 0:

```julia
using Gridap: VectorValue   # Gridap must be in the environment of the script

function SegregatedVMSSolver.CreateProblem.boundary_velocities(simcase::Box)
    H = 1.0
    u_inlet(x, t) = VectorValue(1.5 * (1 - (2 * x[2] / H)^2), 0.0)   # mean velocity 1
    u_inlet(t::Real) = x -> u_inlet(x, t)

    u_wall(x, t) = VectorValue(0.0, 0.0)
    u_wall(t::Real) = x -> u_wall(x, t)

    return u_inlet, u_inlet, u_wall   # u_free, u_SEM, u_wall
end
```

These velocities have no ramp: they apply from `t0`.
