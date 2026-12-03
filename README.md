# SegregatedVMSSolver

**Documentation**

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://carlodev.github.io/SegregatedVMSSolver.jl/stable/)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/)
[![Build Status](https://github.com/carlodev/SegregatedVMSSolver.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/carlodev/SegregatedVMSSolver.jl/actions/workflows/CI.yml?query=branch%3Amaster)
[![codecov](https://codecov.io/gh/carlodev/SegregatedVMSSolver.jl/graph/badge.svg?token=GSJB5o6A0m)](https://codecov.io/gh/carlodev/SegregatedVMSSolver.jl)

*Incompressible Navier–Stokes in Julia, with the stabilized finite element method: Streamline-Upwind Petrov–Galerkin (SUPG) and the Variational MultiScale method (VMS).*

![Julia flow](docs/figs/DU89.gif)

## Introduction

SegregatedVMSSolver.jl solves the incompressible Navier–Stokes equations with the finite element method, stabilized with SUPG or VMS. VMS was introduced by Hughes, Mazzei and Jansen [1]. The equations are linearized and segregated: velocity and pressure are solved one after the other, in separate linear systems, following Janssens [2].

VMS is a Large Eddy Simulation (LES) method. The stabilization terms model the effect of the scales the mesh does not resolve, so no separate subgrid model is needed.

The package runs in parallel with MPI. It is designed for the flow around airfoils, in particular for capturing laminar separation bubbles. It also includes tools to initialize a flow, restart a simulation and post-process the results.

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

### Recommended software

- [ParaView](https://www.paraview.org/), free, to visualize the results (`.vtu`, `.pvtu` and `.pvd` files).
- [Gmsh](https://gmsh.info/), free, to create meshes and tag their boundaries. For airfoils, `AirfoilGmsh.jl` builds the Gmsh meshes for you.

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
- Turbulent inflow from synthetic eddies ([SyntheticEddyMethod.jl](https://github.com/carlodev/SyntheticEddyMethod.jl)), on a curved inlet (`ArcInlet`, as in C-meshes around an airfoil) or a straight one (`PlaneInlet`).
- Boundary layer initialization for airfoils, from the wall distance computed with the p-Poisson equation.
- Restart from an earlier solution, also on a different mesh. For example, a 3D run can start from a 2D solution.

### Parallel runs
- MPI parallelization through `PartitionedArrays.jl` and `GridapDistributed.jl`. The same script also runs serially in the REPL for debugging.
- PETSc linear solvers through `GridapPETSc.jl`: by default GMRES with GAMG for the velocity and CG with GAMG for the pressure. Any PETSc option can be passed. When the pressure has no Dirichlet condition, as in a fully periodic domain, the solver gives PETSc its constant null space.
- Tested on up to 80 cores.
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

| ![](docs/figs/Cyl3D.gif)  [Cylinder Vortex Shedding](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Cases/cylinder/)  | ![](docs/figs/DU89.gif) [Airfoil](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Cases/airfoil/)   |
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

## Contributing

Contributions are welcome. You can:
- open an issue;
- open a pull request;
- contact the maintainer.

## References

1. T. J. R. Hughes, L. Mazzei, K. E. Jansen. *Large Eddy Simulation and the variational multiscale method*. Computing and Visualization in Science 3, 47–59 (2000).
2. B. Janssens. *Numerical modeling and experimental investigation of fine particle coagulation and dispersion in dilute flows*. PhD thesis, Université Libre de Bruxelles (2014).
