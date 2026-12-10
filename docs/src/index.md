# SegregatedVMSSolver.jl

*Incompressible Navier–Stokes in Julia, with the stabilized finite element method: Streamline-Upwind Petrov–Galerkin (SUPG) and the Variational MultiScale method (VMS).*

![Flow around the DU89 airfoil: velocity magnitude](assets/DU89.gif)

## Introduction

SegregatedVMSSolver.jl solves the incompressible Navier–Stokes equations with the finite element method, stabilized with SUPG or VMS. VMS was introduced by Hughes, Mazzei and Jansen [Hughes2000](@cite). The equations are linearized and segregated: velocity and pressure are solved one after the other, in separate linear systems, following Janssens [Janssens2014](@cite). The method is described in [Brunelli2026](@cite).

VMS is a Large Eddy Simulation (LES) method. The stabilization terms model the effect of the scales the mesh does not resolve, so no separate subgrid model is needed.

The package runs in parallel with MPI. It is designed for the flow around airfoils, in particular for capturing laminar separation bubbles. It also includes tools to initialize a flow, restart a simulation and post-process the results.

Watch the JuliaCon 2024 talk, *Variational Multiscale Method in Julia for airfoils simulations*:

```@raw html
<div style="position: relative; width: 100%; max-width: 720px; aspect-ratio: 16 / 9; margin-bottom: 1.5em;">
  <iframe style="position: absolute; top: 0; left: 0; width: 100%; height: 100%; border: 0;"
          src="https://www.youtube-nocookie.com/embed/O2cxHsnkk7E"
          title="Variational Multiscale Method in Julia for airfoils simulations | Brunelli | JuliaCon 2024"
          allow="accelerometer; clipboard-write; encrypted-media; gyroscope; picture-in-picture; web-share"
          referrerpolicy="strict-origin-when-cross-origin" allowfullscreen></iframe>
</div>
```

## Installation

The package is registered:

```julia
using Pkg
Pkg.add("SegregatedVMSSolver")
```

or, in the REPL, press `]` and type:

```
pkg> add SegregatedVMSSolver
```

To install the development version from GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/carlodev/SegregatedVMSSolver.jl")
```

The changes between versions are listed in the [changelog](https://github.com/carlodev/SegregatedVMSSolver.jl/blob/master/NEWS.md).

### Suggested setup

Create an environment in the folder of your simulations: start Julia there with `julia --project=.`, press `]`, and add the solver, the packages that the scripts use with it, and GridapPETSc pinned to version 0.5.3:

```
pkg> add SegregatedVMSSolver MPI PartitionedArrays Gridap GridapPETSc@0.5.3
pkg> pin GridapPETSc
```

- `PartitionedArrays` provides the backends passed to `solve`: `with_mpi`, and `with_debug` to run all the parts in one process.
- `MPI` provides `mpiexecjl`, which launches the runs on several processes. Install it once with `using MPI; MPI.install_mpiexecjl()`.
- `Gridap` is needed for the boundary conditions of custom cases ([Create Your Own Case](create_case.md)).
- `GridapPETSc` stays at 0.5.3. Versions 0.5.4 to 0.5.8 pass 64-bit column indices to PETSc libraries built with 32-bit indices, such as `PETSc_jll` and most cluster installations, so PETSc receives wrong matrices (GAMG stops with "Inserting a new nonzero"). The pin keeps `Pkg.update()` from upgrading it.

Then run the scripts from this folder: `julia --project=. script.jl`, or on 4 processes `mpiexecjl --project=. -n 4 julia script.jl`.

The solver is tested on a Slurm cluster with these modules:

```bash
module load julia/1.12.6
module load OpenMPI
module load PETSc/3.19.6
```

The job scripts that precompile the packages and run a simulation are in [Run in a Cluster](@ref).

### Recommended software

- [ParaView](https://www.paraview.org/), free, to visualize the results (`.vtu`, `.pvtu` and `.pvd` files).
- [Gmsh](https://gmsh.info/), free, to create meshes and tag their boundaries. For airfoils, [AirfoilGmsh.jl](https://github.com/carlodev/AirfoilGmsh.jl) builds the Gmsh meshes for you.

## Quick start

A lid-driven cavity at Re = 1000 on a 32 × 32 mesh. Save the script as `quickstart.jl` in the folder of the environment above (any environment with SegregatedVMSSolver and PartitionedArrays works) and run `julia --project=. quickstart.jl`:

```julia
using SegregatedVMSSolver
using PartitionedArrays: with_mpi

# Lid-driven cavity at Re = 1000 on the unit square, 32 × 32 elements
sprob     = StabilizedProblem(VMS(1))
timep     = TimeParameters(t0=0.0, dt=0.1, tF=5.0, t_endramp=1.0)
physicalp = PhysicalParameters(Re=1000)
solverp   = SolverParameters()
exportp   = ExportParameters(printinitial=false, printmodel=false, vtu_interval=10)
meshp     = MeshParameters((1, 1), 2; N=32, L=0.5)   # 1 × 1 parts, 2D, N × N cells on [-L, L]²

simparams = SimulationParameters(timep, physicalp, solverp, exportp)
mcase = LidDriven(meshp, simparams, sprob)
SegregatedVMSSolver.solve(mcase, with_mpi)
```

The 50 time steps take a few seconds: most of the first run is compilation. The velocity and the pressure are written every 10 steps to `Results_vtu/`; open the `.pvtu` files in ParaView. To run on 4 processes, set the partition to `(2, 2)` and launch the script with `mpiexecjl --project=. -n 4 julia quickstart.jl` (see [MPI Run](mpi.md)).

## Features

### Numerical method
- SUPG and VMS stabilization, with the same element order for velocity and pressure (first or second order).
- Segregated, linearized time stepping: θ-method, inner iterations at each time step, Taylor extrapolation of the advection velocity.
- Stabilization parameters computed from the element metric tensor (`TensorFormulation`) or from the element size (`ScalarFormulation`), with optional limiters on the time step used inside them ([Simulation Parameters](sim_params.md)).
- Optional fine-scale Reynolds stress, the second VMS term: `VMS(order; reynolds_stress=true)`.

### Cases and meshes
- 2D and 3D.
- Ready-made cases: Taylor–Green vortex (periodic or natural boundary conditions, checked against the analytical solution), lid-driven cavity, cylinder, airfoil and wind tunnel ([Examples](Cases/examples.md)).
- Custom cases: declare one with `create_new_case` and give it your own boundary conditions ([Create your Own Case](create_case.md)).
- Built-in Cartesian meshes, or Gmsh `.msh` meshes with physical tags.

### Inflow and initial conditions
- The inflow velocity ramps up from zero, linearly or along a sine curve, to avoid a sudden start.
- Turbulent inflow from synthetic eddies ([SyntheticEddyMethod.jl](https://github.com/carlodev/SyntheticEddyMethod.jl)), on a curved inlet (`ArcInlet`, as in C-meshes around an airfoil) or a straight one (`PlaneInlet`), and the inflow of a 2D run for a 3D one ([Turbulent Inflow](Tools/inflow.md)).
- Boundary layer initialization for airfoils, from the wall distance computed with the p-Poisson equation ([Boundary Layer Initialization](Tools/blinit.md)).
- Restart from an earlier solution, also on a different mesh. For example, a 3D run can start from a 2D solution ([InitialParameters](@ref)).

### Parallel runs
- MPI parallelization through `PartitionedArrays.jl` and `GridapDistributed.jl`. The same script also runs serially in the REPL for debugging ([MPI run](mpi.md)).
- PETSc linear solvers through `GridapPETSc.jl`: by default GMRES with GAMG for the velocity and CG with GAMG for the pressure. Any PETSc option can be passed. When the pressure has no Dirichlet condition, as in a fully periodic domain, the solver gives PETSc its constant null space.
- Tested on up to 128 processes on a cluster.
- Exact checkpoints: a simulation split across several jobs, for example to fit a cluster's wall-time limit, gives the same result, bit for bit, as an uninterrupted run ([Checkpoint and Restart](Tools/checkpoint.md)).

### Output and post-processing
- Velocity and pressure fields in `.pvtu` format at a chosen interval. You can also request them at every step while the simulation runs. `create_pvd_file` collects them into a ParaView time series ([Visualization](Tools/visualization.md)).
- Time averages of velocity and pressure over a chosen time window.
- Surface export to HDF5, one file per boundary tag: pressure, wall friction, and the force on the wall.
- Airfoil post-processing (`ReadAirfoilResults`): pressure and friction coefficients, lift and drag (split into pressure and viscous parts), separation point, velocity probes, turbulent kinetic energy and power spectral density (with `using FFTW`) ([Post-Processing](Tools/post_proc.md)).
- Optional diagnostics: kinetic energy, enstrophy and, for the Taylor–Green vortex, the velocity and pressure errors.
- Profiling: time per section of the solver, iterations and memory per time step and per phase. On a cluster, each process can write its records to a file as it goes, readable while the job runs and kept if it is killed ([Profiling](Tools/profiling.md)).

## Built on

The package is written in Julia and builds on the [Gridap](https://github.com/gridap/Gridap.jl) ecosystem: `GridapDistributed.jl` for the distributed meshes, `GridapPETSc.jl` for the solvers and `GridapGmsh.jl` for the Gmsh meshes. The parallel layer uses [MPI.jl](https://github.com/JuliaParallel/MPI.jl) and [PartitionedArrays.jl](https://github.com/fverdugo/PartitionedArrays.jl).

## Citing

If you use the package in your research, please cite [Brunelli2025](@cite). The BibTeX entries and the publications that use the package are on the [Publications](publications.md) page.
