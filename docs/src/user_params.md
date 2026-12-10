# User Parameters

The simulation parameters are written step by step by the user. In this section a brief explanation of the main parameters is provided.
The Physical Parameters are defined in `src/Commons/ParametersDef/Params.jl`, where the default values are also provided.

### TimeParameters
```julia
using SegregatedVMSSolver

timep = TimeParameters(t0=0.0, dt=0.1, tF=10.0)
```
The user can also specify a `time_window::Tuple{Float64,Float64}` where to compute the average flow-field.
The user can specify a `t_endramp`, the boundary-velocity is then increased from 0.0 at `t0` up to the target value at `t_endramp`, it increases stability. `ramp_type` sets the shape of the ramp, as a function of `s = (t - t0)/(t_endramp - t0)`:
- `:linear` (default): `s`;
- `:sin`: `(1 - cos(πs))/2`. Its slope is zero at both ends, so the acceleration of the inflow does not jump at `t0` and at `t_endramp`.

```julia
timep = TimeParameters(t0=0.0, dt=0.1, tF=10.0, t_endramp=2.0, ramp_type=:sin, time_window=(5.0, 10.0))
```

### PhysicalParameters
```julia
Re = 1000
c = 1.0
u_in = [1.0, 0.0]
physicalp = PhysicalParameters(Re=Re, c=c, u_in=u_in)
```
The viscosity `ν` is computed automatically in this way

```julia
physicalp.ν
```

In case of 3D simulation, the initial velocity should be a 3-elements vector.
```julia
u_in = [1.0, 0.0, 0.0]
```

### TurbulenceParameters
A turbulent inflow made of synthetic eddies ([SyntheticEddyMethod.jl](https://github.com/carlodev/SyntheticEddyMethod.jl)) on the inlet of the `Airfoil`, `WindTunnel` and `Cylinder` cases:

```julia
using SyntheticEddyMethod: VirtualBox
using SegregatedVMSSolver.ParametersDef: PlaneInlet

TI = 0.01   # turbulence intensity
σ = 0.05    # size of the eddies
Vboxinfo = VirtualBox((-1.0, 1.0), (0.0, 0.2); σ=σ)
turbulencep = TurbulenceParameters(TI, Vboxinfo, physicalp, PlaneInlet(x_inlet=-6.0))
simparams = SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)
```

- `TI` is the turbulence intensity of an isotropic inflow: the fluctuations have an rms of `TI |u_in|` in each direction.
- `VirtualBox(ylims, zlims; σ)` is the box of the eddies: they enter where y is in `ylims` and z in `zlims`. Outside this band the inflow is the uniform free stream. Keep the band away from the boundaries where the free stream is imposed.
- The last argument is the shape of the inlet:
    - `ArcInlet(R=6.0)`, the default: the upstream half (x < 0) of the arc of radius `R` centred at the origin, as in the C-meshes around an airfoil;
    - `PlaneInlet(x_inlet=..., tol=1e-6)`: the plane x = `x_inlet`, as in a box domain. The eddies enter at the nodes closer than `tol` to it.
- The eddies are convected along x at `|u_in|`. Keep the free stream along x, normal to a plane inlet: for an angle of attack, rotate the body in the mesh.
- `TurbulenceParameters(...; seed=1234)` sets the random eddies: the same seed gives the same inflow.
- `TurbulenceParameters(...; DFSEM=true)` uses the divergence-free SEM (Poletto et al. 2013) instead of the classical SEM. The classical SEM is not divergence-free: its flux through the inlet fluctuates, and when the inlet and the far field both have Dirichlet velocities this flux leaves through the outlet, so the whole domain pulses. The DFSEM inflow has no net flux. It needs spherical eddies (one σ for x, y and z), and its integral scales differ: about 0.55σ for the streamwise velocity, against 0.75σ with the classical SEM's default shape.
- The eddies grow with the inflow ramp, from 0 at `t0` to their full intensity at `t_endramp` (see [TimeParameters](@ref)).
- The inflow reaches the solution at the matrix updates: the eddies change the solution every `matrix_freq_update` steps. `matrix_freq_update=1` brings them in at every step, at the cost of an assembly per step.
- The mesh must resolve eddies of size `σ` from the inlet to the region of interest, or they are damped on the way.

At every time step the log shows the cost of the inflow on the slowest process:

```
[ Info: SEM inflow at t = <t>: eddies convected in <ms> ms (<n> of <N> re-entered the box); fluctuations in <ms> ms at <reached> of <inlet> inlet points, <µs> µs each; Dirichlet values in <ms> ms (part <r> of <P>, the slowest)
```

The inlet points are evaluations: Gridap computes the Dirichlet values at every node of every cell on the boundary, so a node shared by k cells counts k times. The fluctuation is computed only at the points that eddies can reach.

In 2D the eddies are sampled in the plane z = 0. Use a thin band in z, `VirtualBox(ylims, (0.0, σ/2); σ=σ)`, so that every eddy reaches z = 0: the rms of the fluctuations is then `TI |u_in|`, as in 3D.

A checkpoint saves the eddies, so a restarted run continues with the same inflow (see [Checkpoint and Restart](@ref)).



### SolverParameters
```julia
solverp = SolverParameters()
```
In this example we are using the default parameters.
It is possible to supply more detailed options, as reported in the file `src/Commons/SolverOptions.jl`.

```julia
using SegregatedVMSSolver.SolverOptions: petsc_options

options = petsc_options(vel_ksp="gmres", vel_pc="gamg")
solverp = SolverParameters(petsc_options=options)
```

The user can specify `M`, the maximum number of inner iterations in each time step, and `matrix_freq_update`, the number of time steps between two updates of the matrices.

```julia
solverp = SolverParameters(M=1, matrix_freq_update=10)
```

The solver destroys the PETSc matrices and vectors it creates as soon as they are no longer needed. In addition, a full garbage collection (`GridapPETSc.gridap_petsc_gc()`) runs every `petsc_gc_interval` time steps: every 100 steps by default, `0` disables it. A full collection costs about 1 s whatever the problem size, because it scans the whole Julia heap. Between two of them, Julia's own collector frees the memory of each step, so the memory does not grow, but the Julia heap of each process can hold a few hundred MB more at its peak. Where memory is tight, use a smaller interval or start Julia with `--heap-size-hint` slightly below the memory available per process.

```julia
solverp = SolverParameters(petsc_gc_interval=1)  # full collection at every step
```

The velocity correction of each inner iteration uses a diagonal approximation of the inverse of the velocity matrix. By default (`lumping=:hrz`) it is the inverse of the HRZ-lumped mass matrix: on each cell, the diagonal of the cell mass matrix, scaled to the cell mass. Its entries are positive for every element type and order. `lumping=:rowsum` uses the inverse of the row sums of the velocity matrix, as the solver did before November 2026. Use it only to reproduce older runs. Some row sums can be zero or negative: at the vertices of P2 triangles and tetrahedra, where the solution blows up, and at some nodes next to walls also on quadrilaterals and hexahedra. The solver warns once when this happens. The lumping changes how fast the inner iterations converge, not the solution they converge to.

```julia
solverp = SolverParameters(lumping=:rowsum)  # reproduce runs made before HRZ lumping
```

The matrices are assembled with an advection velocity extrapolated from the velocity of the last four time steps (a Taylor expansion), after the first `Number_Skip_Expansion` steps, and with the velocity of the previous step before. `Number_Skip_Expansion` must be larger than 4, so that none of the four velocities is the initial condition. The default is 100. A very large value, e.g. `10^7`, disables the extrapolation.

```julia
solverp = SolverParameters(Number_Skip_Expansion=5)
```

#### Pressure solver

The pressure system is solved with the conjugate gradient method (`pres_ksp="cg"`), which needs a symmetric preconditioner.

**Pressure defined up to a constant.** When no boundary has a pressure Dirichlet condition, for example in the 3D Taylor–Green vortex, periodic in every direction, the pressure is defined up to a constant: adding the same value to every pressure DOF gives another solution. The solver then tells PETSc that the constants are the null space of the pressure matrix, and CG removes them from the right-hand side and from every preconditioned residual. There is nothing to set: this is done exactly when the pressure space has no Dirichlet DOF on any process, in the built-in cases and in custom ones. The cases with a pressure Dirichlet condition (an outlet, or a pinned point as in the 2D Taylor–Green vortex) are unchanged.

- The nodal values of each pressure increment sum to zero, so the mean of the nodal pressure values stays that of the initial condition. The velocity depends on the pressure only through its gradient, so the constant does not change it.
- Without it, CG could stop on runs with several processes, with `Linear pres_ solve did not converge due to DIVERGED_INDEFINITE_PC` (GAMG) or `DIVERGED_INDEFINITE_MAT` (LU): these preconditioners amplify the constant component, along which the matrix is zero.

**ASM on several processes.** `pres_pc="asm"` uses PETSc's default restricted additive Schwarz, which is not symmetric when the blocks of the processes overlap. CG can then stall or stop. Use GAMG, or the symmetric variant of ASM. `petsc_options` returns a string, so options can be appended to it:

```julia
options = petsc_options(pres_ksp="cg", pres_pc="asm") * " -pres_pc_asm_type basic"
```

On the 3D Taylor–Green vortex, Q1, N = 64, on 8 processes, the first pressure solve took 6 iterations with GAMG and 69 with the symmetric ASM, while the restricted ASM had not converged after 10000. On one process both variants of ASM are the same.

**Failed solves.** When a linear solve does not converge, the solver prints PETSc's reason (`-vel_ksp_converged_reason`, `-pres_ksp_converged_reason` in `petsc_options`) and goes on with the increment it has, except for two reasons that mean the increment is not usable: `DIVERGED_NANORINF` (NaN or Inf) and `DIVERGED_PC_FAILED`. These stop the run with a `SimulationDiverged` error. The others, such as `DIVERGED_ITS` or `DIVERGED_INDEFINITE_PC`, can occur at every solve of a run whose inner iterations converge, so they do not stop it. To stop the run on any failed solve, append `-vel_ksp_error_if_not_converged true -pres_ksp_error_if_not_converged true`.

**Divergence.** The run also stops with a `SimulationDiverged` error:

- at once, when a velocity or pressure correction contains NaN or Inf;
- when more than `max_diverging_steps` consecutive time steps diverge (3 by default). A time step diverges when its inner iterations end with a velocity or pressure correction larger than the first one: the last `Simulation not converging` warning of the step. Each diverging step logs a warning with the count so far, and a step that does not diverge resets it.

```julia
solverp = SolverParameters(max_diverging_steps=10)  # tolerate up to 10 consecutive diverging steps
```

With MPI, every process stops at the same time step, process 0 prints the error and the job ends with an error code. The files written before (results, checkpoints) are kept.


#### Airfoil cases

For the airfoil cases, use `petsc_options_airfoil()`:

```julia
using SegregatedVMSSolver.SolverOptions: petsc_options_airfoil

solverp = SolverParameters(petsc_options=petsc_options_airfoil())
```

- **Velocity:** GMRES (restart 50, right-preconditioned) with additive Schwarz, overlap 1 and ILU(0) on each block, `rtol` 1e-6.
- **Pressure:** CG with hypre's BoomerAMG (HMIS coarsening, ext+i interpolation, strong threshold 0.5), `rtol` 1e-4 on the unpreconditioned residual.
- **Failed solves:** they stop the run (`-vel_ksp_error_if_not_converged true`, `-pres_ksp_error_if_not_converged true`).

On the 3D SD7003 with a frozen inflow (Q1, a matrix update at every step), this was the fastest of the combinations tested. From 32 to 128 processes the time per step went down 3.2 times (81% efficiency), and the iterations per solve stayed about the same: about 9 for the velocity and 7 for the pressure.

- **GAMG:** it needed 75 iterations per pressure solve, and the pressure took about 5 times longer.
- **MUMPS:** an exact factorization reused for the whole run needed 2 iterations per pressure solve, but its triangular solves stopped scaling at 128 processes.

!!! info "Using HYPRE"
    `petsc_options_airfoil()` needs a PETSc built with hypre. The PETSc of `PETSc_jll` has none. To use the PETSc of a cluster, set `JULIA_PETSC_LIBRARY` to its library and rebuild GridapPETSc (`Pkg.build("GridapPETSc")`). Without hypre, replace `-pres_pc_type hypre` and the `-pres_pc_hypre_*` options with `-pres_pc_type gamg`.


### MeshParameters
For Cartesian cases (Lid-Driven and Taylor-Green)
```julia
D = 2
rank_partition = (2, 2)
meshp = MeshParameters(rank_partition, D; N=50, L=0.5)
```
`D` is the dimension of the problem, 2 or 3. In the example a square Cartesian mesh is created, with 50 divisions on each side, extending from (-0.5,-0.5) up to (0.5,0.5). `rank_partition` is a `Tuple` specifying how to split the domain in each direction. In this case 4 processes are necessary. 

```julia
airfoil_mesh_file = pkgdir(SegregatedVMSSolver, "models", "DU89_2D_A1_M.msh")
meshp = MeshParameters(rank_partition, D, airfoil_mesh_file)
```
In this example the mesh is read from a `.msh` file created with `Gmsh`, one of the meshes in the folder `models` of the package. With a Gmsh mesh, only the number of parts of `rank_partition` counts: the mesh is split into `prod(rank_partition)` parts by METIS.


### ExportParameters
```julia
exportp = ExportParameters()
```
It is using the default values.

The user can choose to export the initial conditions and/or the mesh. It is useful in the preliminary stage of a simulation design.
```julia
exportp = ExportParameters(printinitial=true, printmodel=true)
```
#### Surface export
The package can export the velocity `"uh"`, the pressure `"ph"` and the wall friction `"friction"` at every time step on the faces of given tags of the mesh (the physical groups of a Gmsh mesh), for example the airfoil wall, and the force of the fluid on these faces, `"force"`. `name_tags` lists the tags and `fieldexport` the fields of each tag:

```julia
exportp = ExportParameters(name_tags=["airfoil", "topairfoil"], fieldexport=[["ph", "friction", "force"], ["uh"]])
```

The friction is `(∇uᵀ·n)·t`, not multiplied by the viscosity, with `n` the unit normal pointing from the body into the fluid and `t` the tangent obtained by rotating `n` by π/2 in the xy plane (the chordwise direction of a spanwise-extruded wall). On a no-slip wall, `ν (∇uᵀ·n)·t` is the tangential component of the viscous traction `ν (∇u + ∇uᵀ)·n` along `t`: the other term, `(∂u/∂t)·n`, is a derivative along the wall, where `u = 0`.

The force is the integral over the faces of the traction of the stress `σ = -p I + ν (∇u + ∇uᵀ)`, per unit density:

```math
\mathbf{F} = \int_\Gamma \sigma \cdot \mathbf{n} \, d\Gamma = \underbrace{\int_\Gamma -p \, \mathbf{n} \, d\Gamma}_{\text{pressure}} + \underbrace{\int_\Gamma \nu \left(\nabla \mathbf{u} + \nabla \mathbf{u}^T\right) \cdot \mathbf{n} \, d\Gamma}_{\text{viscous}}
```

It is computed with the quadrature of the finite element fields on the faces (the formula of `compute_airfoil_forces` in VMSAdjoint.jl), not from the nodal values. In 2D it is a force per unit depth, in 3D the force on the whole tag. At every step the solver also logs the lift and drag coefficients, `CL = F_y / (½ |u_in|² c b)` and `CD = F_x / (½ |u_in|² c b)` with the chord `c` of `PhysicalParameters` and the span `b` (1 in 2D): the free stream is assumed along x, as in the airfoil meshes, which are rotated by the angle of attack.

The nodes are those of a Lagrangian space of the order of the solver on the tagged faces: the vertices of the faces, plus their edge and face nodes for order 2. Each node is evaluated on one face; at the nodes shared by several faces, discontinuous fields (the normal and the friction) are those of that face.

By default (`surface_format=:hdf5`) each tag is written to the folder `<surface_dir>/<tag>` (`surface_dir` is `"Results"` by default): its geometry in `geometry.h5`, and one HDF5 file per time step, `<tag>_<t>.h5`, with `t` the time of the step:

| file | dataset | size | content |
|---|---|---|---|
| `geometry.h5` | `nodes` | D × N | node coordinates |
| | `normals`, `tangents` | D × N | `n` and `t` at the nodes |
| | `owner` | N | process that owns the node |
| `<tag>_<t>.h5` | `ph`, `friction` | N | pressure and friction |
| | `uh` | D × N | velocity |
| | `force_pressure`, `force_viscous` | D | pressure and viscous force (field `"force"`) |

The attributes of `geometry.h5`, `tag`, `dimension`, `order` and `fields`, describe the export; `span` is the extent of the faces along z in 3D (1 in 2D), and with the force, `nu` is the kinematic viscosity. Each step file has the attribute `time`. Read the folder with [`SurfaceData`](@ref SegregatedVMSSolver.ReadAirfoilResults.SurfaceData) (see [Post-Processing](Tools/post_proc.md)), with `HDF5.jl`, or with any HDF5 tool (for example `h5py`, where the dimensions appear in reverse order).

The files can be read while the simulation runs. Each one is written under a temporary name, `<file>.tmp`, then renamed: a reader sees only complete files, which do not change afterwards. A run stopped while it writes loses that step only. A single file extended at every step, as in earlier versions, could be read half-written ("File has been truncated"), and a run stopped while writing it could leave the whole history unreadable.

A run makes one file per exported step, for example 7500 files for 7500 steps. [`pack_steps`](@ref SegregatedVMSSolver.ExportUtility.pack_steps) writes a folder to one file, `pack_steps("Results/airfoil")` → `Results/airfoil.h5`, with the steps along a last dimension (`ph` N × T, `uh` D × N × T, `force_pressure` D × T) and a dataset `time`. This is the layout of earlier versions, and `SurfaceData` reads it as it reads the folder. Pack a finished run to archive it, or on a file system with a quota on the number of files.

A new run (not a restart) removes the step files of an earlier run in the folder.

`surface_format=:csv` writes the former format instead: in `surface_dir`, the files `<tag>_nodes_0.0.csv`, `<tag>_n_Γ_0.0.csv`, `<tag>_t_Γ_0.0.csv`, and one file `<tag>_<field>_<t>.csv` per field and time step, with the vertices of the faces only. It has no force: `"force"` needs `surface_format=:hdf5`.

#### Profile lines

`profiles` samples the velocity (and the pressure) during the run on lines normal to the chord of an airfoil, for boundary-layer and wake profiles. Each [`ProfileLines`](@ref SegregatedVMSSolver.ExportUtility.ProfileLines) is written to the folder `<surface_dir>/<name>`, as the surface export: the geometry in `geometry.h5`, one file `<name>_<t>.h5` per sample:

```julia
α = 4.0 # angle of attack of the airfoil in the mesh, degrees
profiles = [ProfileLines(name="suction", xc=0.5:0.05:0.8, α=α, y_top=0.1, y_bottom=nothing, npoints=80, stretching=1.06, every=5),
            ProfileLines(name="wake", xc=[1.05, 1.25, 1.5, 2.0], α=α, y_top=0.2, npoints=61, stretching=1.0, every=5)]
exportp = ExportParameters(name_tags=["airfoil"], fieldexport=[["ph", "friction", "force"]], profiles=profiles)
```

Positions are in the chord frame: `x/c` along the chord from `leading_edge`, `y/c` normal to it, positive on the upper side. At each station `xc` (and, in 3D, at each `z`, by default the spanwise planes of the wall nodes), a top line goes from the upper wall up to `y_top` and a bottom line from the lower wall down to `y_bottom` (`nothing` leaves a side out). The walls are where the line crosses the faces of the tag `tag` (`"airfoil"`) of the mesh. In the wake and upstream, where a line crosses no wall, both lines start on the chord line, `y/c = 0`. The points cluster at the start of each line: the spacing grows by `stretching` from one point to the next. The values are those of the FE fields at the points, sampled every `every` time steps. The run stops if `y_top` or `y_bottom` is inside the airfoil at a station.

Read the folder, also during the run, or the file of [`pack_steps`](@ref SegregatedVMSSolver.ExportUtility.pack_steps), with [`ProfileData`](@ref SegregatedVMSSolver.ExportUtility.ProfileData); [`profile_statistics`](@ref SegregatedVMSSolver.ExportUtility.profile_statistics) gives the mean velocity and the Reynolds stresses in the chord frame, and [`line_profile`](@ref SegregatedVMSSolver.ExportUtility.line_profile) one line, or its average over z:

```julia
d = ProfileData("Results/suction")
st = profile_statistics(d; from=5.0)            # samples with t ≥ 5
p = line_profile(d, st.mean, 0.6; side=:top)   # x/c = 0.6, averaged over z
# p.distance: distance from the wall (chords), p.values[1, :]: velocity along the chord
```

`examples/2D/Airfoil2D.jl` and `examples/3D/Airfoil3D.jl` write profile lines, and `examples/PostProcessing/AirfoilProfiles.jl` reads them: boundary-layer thicknesses and reverse flow, the wake deficit, and the time series of a point for its spectrum.

The fields listed in `vtu_export` are written to `save_sim_dir` (`Results_vtu` by default) every `vtu_interval` time steps: every 100 steps by default, `0` writes them only on request.

```julia
exportp = ExportParameters(vtu_interval=500, vtu_export=["uh", "ph", "uh_avg"])
```

!!! info "Export `.vtu` files" 
    Exporting `.vtu` files can rapidly fill the disk space. You can also ask for them while the simulation runs: as long as the file `Log/PrintSim.txt` exists (`log_dir` in `ExportParameters`), the fields are written at every time step. Delete or rename the file to stop.


### InitialParameters
```julia
initialp = InitialParameters()
```

The user can specify an initial velocity in the whole domain:
```julia
initialp = InitialParameters(u0=[0.5, 0.1])
```
The package allows to re-start a simulation from a previous stored result: a `.csv` file of points with their velocity and, optionally, their pressure. By default, each node of the mesh takes the values of the nearest point of the file. The columns are found by name, case ignored:

| | accepted names |
|---|---|
| coordinates | `x y z`, `Points_0 Points_1 Points_2`, `Points:0 Points:1 Points:2` (ParaView), `Point_0 Point_1 Point_2` |
| velocity | `uh_0 uh_1 uh_2` (or `uh:0 ...`), else `uh_avg_0 uh_avg_1 uh_avg_2`, else `u_0 ...` / `U:0 ...`, else `u v w` |
| pressure | `ph` (`ph_avg` with the average velocity), else the other one, else `p` or `pressure`; none: p = 0 |

The third coordinate and the third velocity component can be left out (2D file, w = 0). Rows with missing or non-finite values are dropped. Check in folder `restarts` for examples of files.

```julia
airfoil_restart_file = pkgdir(SegregatedVMSSolver, "restarts", "BL_DU89_2D_A1_M.csv")
initialp = InitialParameters(airfoil_restart_file)
```

When the file has several fields, for example the velocity `uh` and its time average `uh_avg`, `uh` is used by default. Choose the fields with `restart_velocity` (a name, or the names of the components) and `restart_pressure`:

```julia
initialp = InitialParameters(airfoil_restart_file; restart_velocity="uh_avg")   # with ph_avg if in the file
initialp = InitialParameters(rans_file; restart_velocity=["Ux", "Uy"], restart_pressure="p")
```

The log shows the columns used. It is also possible to use a 2D solution to start a 3D simulation: if the z of the file is constant, the points are looked up with (x, y) only, so the solution is the same at every z.

`restart_method` chooses the value at a node:

- `:nearest` (default): the values of the nearest point of the file. They never leave the range of the data, but they are a staircase where the file is coarser than the mesh.
- `:linear`: a weighted least-squares plane through the nearest points (8 in 2D, 12 in 3D), exact for a linear field and clamped to the range of those points. Where the plane would extrapolate, the node takes the nearest point instead. This happens where the points lie nearly on a line and the node is off it, as between the lines of points of a boundary-layer mesh, or where the node is outside its points. The log gives how often each case happened.

```julia
initialp = InitialParameters(rans_file; restart_method=:linear)
```

The nearest points are found with a KD-tree, which gives the same points as comparing every point of the file, much faster.

The initial file can also be created with the [Boundary Layer Initialization](@ref).

#### Checkpoints
A restart file is interpolated on the new mesh, so the restarted solution is close to the one it comes from, but not the same. To continue a long simulation exactly, for example across the wall-time limit of a cluster, write checkpoints:

```julia
exportp = ExportParameters(checkpoint_interval=1000, checkpoint_dir="Checkpoint")
```

Every `checkpoint_interval` time steps (at the end of steps 999, 1999, ...), each process writes its part of the state to `checkpoint_dir`, which keeps only the latest checkpoint. `checkpoint_interval` must be a multiple of `matrix_freq_update`. To continue the run, start the same case from the checkpoint, with the same mesh, number of processes, `t0` and `dt` (`tF` can be larger):

```julia
initialp = InitialParameters(checkpoint="Checkpoint")
```

The run continues from the step after the checkpoint and gives the same solution, bit for bit, as a run without interruption. [Checkpoint and Restart](@ref) describes what is saved, what must stay the same, how the output files continue, and how to chain jobs on a cluster.