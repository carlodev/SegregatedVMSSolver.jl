# Airfoil

![Laminar separation bubble on the SD7003 airfoil](../assets/LSB-sd7003.png)

It is one of the most complex and interesting cases. The user has to create a proper mesh in [`gmsh`](https://gmsh.info/) setting the following physical boundaries:
- `inlet` for the inlet
- `outlet` for the outlet
- `airfoil` for the airfoil walls
- `limits` for the top and bottom boundaries

!!! info ".geo files"
    The folder `models/` has some `.msh` files created with [`gmsh`](https://gmsh.info/), for 2D and 3D simulations.
    The folder `models/geofile` has `.geo` files that can be opened in [`gmsh`](https://gmsh.info/),
    where the angle of attack, the size of the domain and the mesh divisions can be changed.

The velocity at the inlet is increased from `0.0` arriving to the target value `u_in` at `t_endramp`. This increases the numerical stability. If `t_endramp` = `t0` the velocity at the inlet will be immediately `u_in`. For numerical stability it is better to keep `u_in = [1.0,0.0,0.0]`, then fix the Reynolds and so the viscosity will be automatically computed as: `ν = 1/Reynolds`

The pressure is set `0.0` at the `outlet` section. The velocity on the `limits` is set equal to the one at `inlet`.

3D LES are heavy, and they can diverge. It is suggested to use one of the two initialization techniques: the velocity ramp (`t_endramp`, see [TimeParameters](@ref)) or the [Boundary Layer Initialization](@ref). To visualize the results, see [Visualization](../Tools/visualization.md). 


## NACA0012
A common validation test case is to analyze the NACA0012 airfoil and compare the pressure distribution with experimental results. This is a simple 2D simulation at the high Reynolds number ``3 \times 10^6``. To run it, use `petsc_options_airfoil()`, which needs a PETSc built with `hypre` (see [Airfoil cases](@ref)). It has been tested on 16 cores and takes approximately 35 hours.


### Simulation File
```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.SolverOptions: petsc_options_airfoil
using PartitionedArrays: with_debug, with_mpi
```

The time, the flow and the mesh:
```julia
t0 = 0.0
dt = 0.00025
tF = 15.0

Re = 3_000_000
D = 2
rank_partition = (16, 1)   # with a Gmsh mesh, only the number of parts counts: 16
mesh_file = joinpath(@__DIR__, "NACA 0012_2D_A10.msh")
```

The parameters of the simulation:
```julia
sprob = StabilizedProblem(VMS(1))
timep = TimeParameters(t0=t0, dt=dt, tF=tF, t_endramp=2.0)
physicalp = PhysicalParameters(Re=Re)
solverp = SolverParameters(M=25, Number_Skip_Expansion=10^6, matrix_freq_update=1,
                           petsc_options=petsc_options_airfoil())
exportp = ExportParameters(printinitial=true, printmodel=true,
                           name_tags=["airfoil"], fieldexport=[["ph", "friction", "force"]])

meshp = MeshParameters(rank_partition, D, mesh_file)
simparams = SimulationParameters(timep, physicalp, solverp, exportp)

mcase = Airfoil(meshp, simparams, sprob)
```

To debug, solve in the REPL: `with_debug` runs the 16 parts one after the other, in one process, without MPI. It is much slower than MPI.
```julia
SegregatedVMSSolver.solve(mcase, with_debug)
```

For the actual runs, solve with MPI:
```julia
SegregatedVMSSolver.solve(mcase, with_mpi)
```

Then launch the script from a terminal, on as many processes as parts (see [MPI Run](../mpi.md)):
```bash
mpiexecjl --project=. -n 16 julia run_simulation.jl
```



### Results
The results can be post-processed using the following script. The first `10000` time-steps are skipped to avoid the initial transient.

```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.ReadAirfoilResults
using Plots

α = 10.0
Re = 3_000_000
u0, c, rho = 1.0, 1.0, 1.0
μ = u0 * c * rho / Re

s = SurfaceData(joinpath(@__DIR__, "NACA0012_A10", "Results"); tag="airfoil")
surf = airfoil_surface(s; α, chord=c)
steps = 10_001:length(s.times)   # skip the first 10000 time steps
r = airfoil_coefficients(s, surf; μ, u0, rho, steps)

plot(r.xc_top, r.cp_top, label="2D - VMS", color=:red, linewidth=1.5)
plot!(r.xc_bottom, r.cp_bottom, label=false, color=:red, linewidth=1.5)
yflip!()
plot!(xlabel="x/c", ylabel="Cp", legend=:top)
```

See [Post-Processing](../Tools/post_proc.md) for the other quantities (friction, lift and drag, separation, spectra) and for how the two sides of the airfoil are told apart.

The pressure distribution is compared with the experiments reported in [Ladson](@cite).

![Pressure coefficient on the NACA 0012 at 10° angle of attack, compared with the experiments](../assets/NACA0012_A10_Cp.png)