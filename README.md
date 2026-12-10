<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
    <img alt="SegregatedVMSSolver.jl" src="docs/src/assets/logo.svg" width="640">
  </picture>
</p>

**Documentation**

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://carlodev.github.io/SegregatedVMSSolver.jl/stable/)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/)
[![Build Status](https://github.com/carlodev/SegregatedVMSSolver.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/carlodev/SegregatedVMSSolver.jl/actions/workflows/CI.yml?query=branch%3Amaster)
[![codecov](https://codecov.io/gh/carlodev/SegregatedVMSSolver.jl/graph/badge.svg?token=GSJB5o6A0m)](https://codecov.io/gh/carlodev/SegregatedVMSSolver.jl)
[![DOI](https://joss.theoj.org/papers/10.21105/joss.07564/status.svg)](https://joss.theoj.org/papers/10.21105/joss.07564)

*Incompressible Navier–Stokes in Julia, with the stabilized finite element method: Streamline-Upwind Petrov–Galerkin (SUPG) and the Variational MultiScale method (VMS).*

![Flow around the DU89 airfoil: velocity magnitude](docs/src/assets/DU89.gif)

## Introduction

SegregatedVMSSolver.jl solves the incompressible Navier–Stokes equations with the finite element method, stabilized with SUPG or VMS. VMS was introduced by Hughes, Mazzei and Jansen [1]. The equations are linearized and segregated: velocity and pressure are solved one after the other, in separate linear systems, following Janssens [2]. The method is described in [3].

VMS is a Large Eddy Simulation (LES) method. The stabilization terms model the effect of the scales the mesh does not resolve, so no separate subgrid model is needed.

The package runs in parallel with MPI. It is designed for the flow around airfoils, in particular for capturing laminar separation bubbles. It also includes tools to initialize a flow, restart a simulation and post-process the results.

Watch the JuliaCon 2024 talk, *Variational Multiscale Method in Julia for airfoils simulations*:

<a href="https://www.youtube.com/watch?v=O2cxHsnkk7E"><img src="https://img.youtube.com/vi/O2cxHsnkk7E/maxresdefault.jpg" alt="JuliaCon 2024 talk: Variational Multiscale Method in Julia for airfoils simulations" width="480"></a>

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

The changes between versions are listed in [NEWS.md](NEWS.md).

### Suggested setup

Create an environment in the folder of your simulations: start Julia there with `julia --project=.`, press `]`, and add the solver, the packages that the scripts use with it, and GridapPETSc pinned to version 0.5.3:

```
pkg> add SegregatedVMSSolver MPI PartitionedArrays Gridap GridapPETSc@0.5.3
pkg> pin GridapPETSc
```

- `PartitionedArrays` provides the backends passed to `solve`: `with_mpi`, and `with_debug` to run all the parts in one process.
- `MPI` provides `mpiexecjl`, which launches the runs on several processes. Install it once with `using MPI; MPI.install_mpiexecjl()`.
- `Gridap` is needed for the boundary conditions of custom cases.
- `GridapPETSc` stays at 0.5.3. Versions 0.5.4 to 0.5.8 pass 64-bit column indices to PETSc libraries built with 32-bit indices, such as `PETSc_jll` and most cluster installations, so PETSc receives wrong matrices (GAMG stops with "Inserting a new nonzero"). The pin keeps `Pkg.update()` from upgrading it.

Then run the scripts from this folder: `julia --project=. script.jl`, or on 4 processes `mpiexecjl --project=. -n 4 julia script.jl`.

The solver is tested on a Slurm cluster with these modules:

```bash
module load julia/1.12.6
module load OpenMPI
module load PETSc/3.19.6
```

The job scripts that precompile the packages and run a simulation are in [Run in a Cluster](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/mpi/#Run-in-a-Cluster).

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

The 50 time steps take a few seconds: most of the first run is compilation. The velocity and the pressure are written every 10 steps to `Results_vtu/`; open the `.pvtu` files in ParaView. To run on 4 processes, set the partition to `(2, 2)` and launch the script with `mpiexecjl --project=. -n 4 julia quickstart.jl` (see [MPI Run](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/mpi/)).

## Features

### Numerical method
- SUPG and VMS stabilization, with the same element order for velocity and pressure (first or second order).
- Segregated, linearized time stepping: θ-method, inner iterations at each time step, Taylor extrapolation of the advection velocity.
- Stabilization parameters computed from the element metric tensor (`TensorFormulation`) or from the element size (`ScalarFormulation`), with optional limiters on the time step used inside them.
- Optional fine-scale Reynolds stress, the second VMS term: `VMS(order; reynolds_stress=true)`.

### Cases and meshes
- 2D and 3D.
- Ready-made cases: Taylor–Green vortex (periodic or natural boundary conditions, checked against the analytical solution), lid-driven cavity, cylinder, airfoil and wind tunnel.
- Custom cases: declare one with `create_new_case` and give it your own boundary conditions ([guide](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/create_case/)).
- Built-in Cartesian meshes, or Gmsh `.msh` meshes with physical tags.

### Inflow and initial conditions
- The inflow velocity ramps up from zero, linearly or along a sine curve, to avoid a sudden start.
- Turbulent inflow from synthetic eddies ([SyntheticEddyMethod.jl](https://github.com/carlodev/SyntheticEddyMethod.jl)), on a curved inlet (`ArcInlet`, as in C-meshes around an airfoil) or a straight one (`PlaneInlet`), and the inflow of a 2D run for a 3D one ([guide](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Tools/inflow/)).
- Boundary layer initialization for airfoils, from the wall distance computed with the p-Poisson equation.
- Restart from an earlier solution, also on a different mesh. For example, a 3D run can start from a 2D solution.

### Parallel runs
- MPI parallelization through `PartitionedArrays.jl` and `GridapDistributed.jl`. The same script also runs serially in the REPL for debugging.
- PETSc linear solvers through `GridapPETSc.jl`: by default GMRES with GAMG for the velocity and CG with GAMG for the pressure. Any PETSc option can be passed. When the pressure has no Dirichlet condition, as in a fully periodic domain, the solver gives PETSc its constant null space.
- Tested on up to 128 processes on a cluster.
- Exact checkpoints: a simulation split across several jobs, for example to fit a cluster's wall-time limit, gives the same result, bit for bit, as an uninterrupted run.

### Output and post-processing
- Velocity and pressure fields in `.pvtu` format at a chosen interval. You can also request them at every step while the simulation runs. `create_pvd_file` collects them into a ParaView time series.
- Time averages of velocity and pressure over a chosen time window.
- Surface export to HDF5, one file per boundary tag: pressure, wall friction, and the force on the wall.
- Airfoil post-processing (`ReadAirfoilResults`): pressure and friction coefficients, lift and drag (split into pressure and viscous parts), separation point, velocity probes, turbulent kinetic energy and power spectral density (with `using FFTW`).
- Optional diagnostics: kinetic energy, enstrophy and, for the Taylor–Green vortex, the velocity and pressure errors.
- Profiling: time per section of the solver, iterations and memory per time step and per phase. On a cluster, each process can write its records to a file as it goes, readable while the job runs and kept if it is killed ([guide](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Tools/profiling/)).

## Examples

Ready-to-run scripts are in [`examples/`](examples/), for 2D and 3D cases and for post-processing. Each case is explained in the documentation:

| ![](docs/figs/TGV.gif)  [Taylor–Green Vortex](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Cases/taylorgreen2D/) |  ![](docs/figs/Ldx.png)  [Lid-Driven Cavity](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Cases/liddriven/) |
|:-------------:|:-------------:|

| ![](docs/figs/Cyl3D.gif)  [Cylinder Vortex Shedding](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Cases/cylinder/)  | ![](docs/src/assets/DU89.gif) [Airfoil](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Cases/airfoil/)   |
|:-------------:|:-------------:|

## Parallel scaling

The parallel runs use MPI, and PETSc solves the distributed linear systems. The benchmark is the 2D Taylor–Green vortex with second-order elements and a CFL number of 0.32. The times are per time step.

### Strong scaling

Strong scaling measures how the run time drops as the number of processes grows for a problem of fixed size. The mesh has `400 × 400` elements: `160,000` elements and `1,920,000` degrees of freedom in total.

![MPI-strong](docs/figs/STRONG_TGV.png)

### Weak scaling

Weak scaling measures how the run time changes when the problem grows with the number of processes, at a fixed size per process. Each process has `50 × 50` elements, about `30,000` degrees of freedom.

![MPI-weak](docs/figs/WEAK_TGV.png)

## Built on

The package is written in Julia and builds on the [Gridap](https://github.com/gridap/Gridap.jl) ecosystem: `GridapDistributed.jl` for the distributed meshes, `GridapPETSc.jl` for the solvers and `GridapGmsh.jl` for the Gmsh meshes. The parallel layer uses [MPI.jl](https://github.com/JuliaParallel/MPI.jl) and [PartitionedArrays.jl](https://github.com/fverdugo/PartitionedArrays.jl).

## Publications

### Citing

If you use SegregatedVMSSolver.jl in your research, please cite the software paper and, for the method, the article in the International Journal for Numerical Methods in Fluids:

```bibtex
@article{Brunelli2025,
  author  = {Brunelli, Carlo},
  title   = {{SegregatedVMSSolver.jl}: Linearized and Segregated Stabilized Solver for Large Eddy Simulation in {Julia}},
  journal = {Journal of Open Source Software},
  volume  = {10},
  number  = {110},
  pages   = {7564},
  year    = {2025},
  doi     = {10.21105/joss.07564},
}

@article{Brunelli2026,
  author  = {Brunelli, Carlo and Avirovic, Matija and Janssens, Bart and Hillewaert, Koen and Marinus, Beno{\^i}t G. and Runacres, Mark},
  title   = {A Linearized and Segregated Variational Multiscale Method for Incompressible Flows},
  journal = {International Journal for Numerical Methods in Fluids},
  volume  = {98},
  number  = {6},
  pages   = {731--750},
  year    = {2026},
  doi     = {10.1002/fld.70062},
}
```

### Publications using the package
- C. Brunelli, M. Avirovic, B. Janssens, B. G. Marinus, K. Hillewaert, M. Runacres. *Prediction of Laminar Separation Bubble on Airfoils at Low Reynolds Number*. Flow, Turbulence and Combustion 116(2), 27 (2026). [doi:10.1007/s10494-025-00727-7](https://doi.org/10.1007/s10494-025-00727-7)
- C. Brunelli, M. Avirovic, B. Janssens, K. Hillewaert, B. G. Marinus, M. Runacres. *A Linearized and Segregated Variational Multiscale Method for Incompressible Flows*. International Journal for Numerical Methods in Fluids 98(6), 731–750 (2026). [doi:10.1002/fld.70062](https://doi.org/10.1002/fld.70062)
- C. Brunelli. *SegregatedVMSSolver.jl: Linearized and Segregated Stabilized Solver for Large Eddy Simulation in Julia*. Journal of Open Source Software 10(110), 7564 (2025). [doi:10.21105/joss.07564](https://doi.org/10.21105/joss.07564)
- C. Brunelli. *Variational Multiscale Method in Julia for airfoils simulations*. JuliaCon 2024, [video](https://www.youtube.com/watch?v=O2cxHsnkk7E).


## Contributing

Contributions are welcome. You can:
- open an issue;
- open a pull request;
- contact the maintainer.

## References

1. T. J. R. Hughes, L. Mazzei, K. E. Jansen. *Large Eddy Simulation and the variational multiscale method*. Computing and Visualization in Science 3, 47–59 (2000).
2. B. Janssens. *Numerical modeling and experimental investigation of fine particle coagulation and dispersion in dilute flows*. PhD thesis, Université Libre de Bruxelles (2014).
3. C. Brunelli, M. Avirovic, B. Janssens, K. Hillewaert, B. G. Marinus, M. Runacres. *A Linearized and Segregated Variational Multiscale Method for Incompressible Flows*. International Journal for Numerical Methods in Fluids 98(6), 731–750 (2026).
