# Changelog

The changes of SegregatedVMSSolver.jl that matter to its users. The releases up to 3.0.1 are described on the [GitHub releases page](https://github.com/carlodev/SegregatedVMSSolver.jl/releases).

## Unreleased

Changes since 3.0.1. Some of them break existing scripts (see *Breaking changes*), so the next release is 4.0.0.

### Breaking changes

- **Synthetic-eddy inlet.** `Inlet` is renamed `ArcInlet`, with the radius as a field: `ArcInlet(R=6.0)`. The internal SEM boundary is removed: the `Internal` domain, the `"sem"` tag and the `Bool` argument of `TurbulenceParameters`. `TurbulenceParameters(TI, Vboxinfo, physicalp, false)` becomes `TurbulenceParameters(TI, Vboxinfo, physicalp)`.
- **Velocity mass lumping.** The velocity correction uses the HRZ-lumped mass, positive for every element type and order. The former row sums of the mass matrix are not positive at some nodes (P2 triangles and tetrahedra, rows next to Dirichlet nodes). Results change at the level of the inner-iteration tolerance. `SolverParameters(lumping=:rowsum)` reproduces older runs.
- **Inflow ramp.** The ramp starts at `t0` instead of t = 0. Nothing changes when `t0 = 0` or when there is no ramp (`t_endramp = t0`, the default).
- **Surface export.** The export of the boundary fields is written in HDF5 by default: a folder per tag, with `geometry.h5` and one file per time step, readable while the simulation runs. `ExportParameters(surface_format=:csv)` keeps the former CSV files. `pack_steps` gathers the step files into one file.
- **Airfoil post-processing.** `ReadAirfoilResults` is rewritten around `SurfaceData`, which reads the HDF5 export and the former CSV folders: `airfoil_surface`, `airfoil_coefficients`, `coefficient_history`, `pressure_coefficient`, `friction_coefficient`, `lift_drag`, `separation_point`, `probe`, `plane_tke`. Scripts using the former functions must be updated ([Post Processing](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Tools/post_proc/)).
- **Lift and drag.** CL and CD now come from the force integrated on the wall by the solver, with its pressure and viscous parts. The former nodal formula left out the friction lift, the normal viscous stress and the trailing-edge segment, so the values differ.
- **Power spectral density.** `compute_PSD` is in a package extension: load it with `using FFTW`.
- **Custom cases and extensions.** The dictionary `params` is replaced by the typed `FEProblem`, returned by `setup_case`. The macro `@sunpack` is removed: use the accessors `time_params`, `physical_params`, `turbulence_params`, `solver_params`, `export_params`, `initial_params`, `mesh_params`, `space_dim` and `fe_order`, e.g. `(; t0, dt, tF) = time_params(simcase)`. The matrix and vector tuples are replaced by the structs `SegregatedMatrices` and `SegregatedVectors`.
- **Dependencies.** Revise, Pkg, Test, DataInterpolations, UnPack, FileIO, ScatteredInterpolation and Trapz are no longer dependencies. SyntheticEddyMethod 0.5 is required.

### New features

- **Checkpoints.** `ExportParameters(checkpoint_interval, checkpoint_dir)` writes the state of the run, and `InitialParameters(checkpoint=...)` continues it: the result is the same, bit for bit, as a run without interruption ([Checkpoint and Restart](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Tools/checkpoint/)).
- **Turbulent inflow** ([Turbulent Inflow](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Tools/inflow/)):
  - synthetic eddies on a straight inlet, `PlaneInlet(x_inlet, tol)`;
  - the divergence-free SEM, `TurbulenceParameters(...; DFSEM=true)`;
  - eddies periodic in z, for meshes periodic over the span: `VirtualBox(...; periodic=true)`;
  - a log line at every step with the cost of the inflow;
  - the inflow of a 2D run for a 3D simulation on a smaller domain: `examples/3D/FrozenInflow.jl`, a script outside the package.
- **Smooth inflow ramp.** `TimeParameters(ramp_type=:sin)`, with zero slope at both ends of the ramp.
- **Second VMS term.** `VMS(order; reynolds_stress=true)` adds the Reynolds stress of the fine scales, explicitly.
- **Time-step limiters** in the stabilization parameters: `TensorFormulation(dt_limiter=...)`, with `AdvectiveLimiter`, `DiffusiveLimiter`, `CombinedLimiter` or `CustomLimiter`.
- **Wall force.** The field `"force"` of the surface export integrates the pressure and viscous force on the wall at every step; the log shows CL and CD.
- **Profile lines.** `ExportParameters(profiles=[ProfileLines(...)])` samples the velocity and the pressure on lines normal to the chord during the run. `ProfileData`, `profile_statistics` and `line_profile` read them.
- **Restart files.** The columns are found by name, and `restart_velocity` / `restart_pressure` choose them. `restart_method=:linear` interpolates instead of taking the nearest point. Restart files can be 3D, and a 2D file can start a 3D run.
- **Divergence stop.** The run stops with `SimulationDiverged` on a NaN or Inf correction, on a failed linear solve (`DIVERGED_NANORINF`, `DIVERGED_PC_FAILED`), or after more than `SolverParameters(max_diverging_steps=3)` consecutive diverging steps.
- **Input checks.** Before the run, the solver checks the number of MPI processes, the mesh, the columns of the restart file and the checkpoint, and stops with a message on process 0.
- **Pressure null space.** When the pressure has no Dirichlet condition, as in the periodic 3D Taylor–Green vortex, PETSc gets the constant null space. Before, CG could stop on several processes.
- **Profiling.** The `Profiling` module: timers per section, iterations and memory per step and per phase. `enable_profiling!(live_dir=...)` writes them to files during the run, and `summarize_profile` combines the processes ([Profiling](https://carlodev.github.io/SegregatedVMSSolver.jl/dev/Tools/profiling/)).
- **VTU output.** `ExportParameters(vtu_interval=100)` sets the interval of the `.vtu` files; `0` writes them only on request (`Log/PrintSim.txt`). `create_pvd_file` collects them into a ParaView time series (`create_vtu_file` is kept as an alias).
- **Garbage collection.** `SolverParameters(petsc_gc_interval=100)`: a full garbage collection every `petsc_gc_interval` steps instead of every step.
- **Examples.** `Rectangle2D_SEM.jl`, `Airfoil3D_PlaneInlet.jl`, `Airfoil3D_FrozenInflow.jl`, `PostProcessing/AirfoilPostProcessing.jl` and `PostProcessing/AirfoilProfiles.jl`.
- Julia 1.12 support.

### Fixed

- The Taylor extrapolation of the advection velocity combined the wrong time levels: the velocity history lost its order after the first step. Results change when the extrapolation is active (after `Number_Skip_Expansion` steps).
- 3D cases on a Cartesian mesh stopped with a `MethodError` when adding their boundary tags.
- A restart from a 3D restart file stopped with a `DimensionMismatch` in the pressure lookup.
- A time-average window whose bounds are not exactly on the time grid stopped the run with a `MethodError`.
- The 3D wall friction used a tangent that was not orthogonal to the normal on walls that are not extruded along z.
- The surface export failed on processes without faces of the exported tag.
- A PETSc matrix that refused an entry when its values were copied kept wrong values on that process without an error. The copy now checks every PETSc call and stops on all processes.
- Every `.vtu` output printed the WriteVTK warning `detected extension '.vtu_1' does not correspond to dataset type`, once per process. The files were and are correct, with the same names; the warning is no longer printed.

### Performance

- The Gmsh mesh is read and partitioned on process 0 and sent to the others: each process no longer keeps the whole mesh.
- One sparsity pattern per pair of spaces, and no separate velocity mass matrix: less memory at the allocation of the matrices.
- Matrix assembly about 2 times faster: the stabilized forms are grouped by trial function.
- The PETSc matrices are updated in place, and the full garbage collection runs every `petsc_gc_interval` steps: on the 2D reference cases, the time per step drops by 75 to 85%.
- The stabilization metrics are computed once per run, τm is type-stable, the extrapolated velocity is computed in place, and the diagnostics are computed only when requested.
