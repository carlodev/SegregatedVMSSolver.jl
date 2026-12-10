# Checkpoint and Restart

A simulation can start from a previous solution in two ways:

| | restart file | checkpoint |
|---|---|---|
| parameter | `InitialParameters(restartfile)` | `InitialParameters(checkpoint=dir)` |
| written by | the user, or the [Boundary Layer Initialization](@ref) | the solver, every `checkpoint_interval` time steps |
| content | velocity (and pressure) at the nodes, in a `.csv` file | the state of the time loop, one file per process |
| mesh and processes | any: the values are taken from the nearest nodes, and a 2D solution can start a 3D run | the same mesh and number of processes |
| first time step | the one after `t0` | the one after the checkpoint |
| solution | close to the one the file comes from | the same, bit for bit, as a run without interruption |

Use a restart file to start a new simulation from an old one, for example on a finer mesh or in 3D from a 2D solution (see [User Parameters](@ref "InitialParameters")). Use checkpoints to split one simulation into several runs, for example across the wall-time limit of a cluster.

## Writing checkpoints

```julia
exportp = ExportParameters(checkpoint_interval=1000, checkpoint_dir="Checkpoint")
```

`checkpoint_interval` is the number of time steps between two checkpoints (`0`, the default, writes none), and `checkpoint_dir` is the folder, relative to the folder where the run starts. A checkpoint is written at the end of the step before each multiple of the interval: with an interval of 1000, at the end of steps 999, 1999, 2999, and so on. The log shows:

```
[ Info: Checkpoint written to Checkpoint: step 999, t = 0.999
```

Only the latest checkpoint is kept: each one replaces the previous one in `checkpoint_dir`.

`checkpoint_interval` must be a multiple of `matrix_freq_update` (`SolverParameters`). Otherwise, the run stops at once with an `ArgumentError`. The matrices are not saved: the restarted run assembles them at its first step, from the saved state. So a checkpoint is written only at the end of a step that is followed by a matrix update, and the restarted run assembles the same matrices as a run without interruption. With `matrix_freq_update=1`, any interval works.

When the run stops, the steps after the last checkpoint are lost and the restarted run computes them again. Choose the interval from the wall time of one step (the time between two `outer iteration` lines of the log): for example, at 2 s per step, `checkpoint_interval=1800` writes a checkpoint every hour.

### What is saved

Each process saves the values of its part of the mesh, for both the nodes it owns and its ghost nodes, in double precision:

- the velocity and the pressure;
- the last four velocities, from which the Taylor extrapolation computes the advection velocity (after `Number_Skip_Expansion` steps);
- the time averages of the velocity and the pressure (zero before `time_window` starts);
- the state of the random number generator. With a synthetic-eddy inflow (`TurbulenceParameters`), it also saves the eddies and the virtual box: the eddies move at every step and are regenerated at random when they leave the box.

The run does not save the mesh, the finite element spaces or the boundary conditions, which it builds again from the case. It does not save the matrices or the PETSc solvers either: these are assembled again at the first step.

Velocity and pressure have the same order, so this is `6D + 2` values per node: about 160 bytes per node in 3D (112 bytes in 2D), plus the ghost nodes. A 3D mesh with 10 million nodes takes about 1.6 GB per checkpoint. A Q2 hexahedral mesh has about 8 nodes per cell.

### Checkpoint files

```
Checkpoint/
├── checkpoint.jls   step, time and number of processes
├── part_1.jls       state of process 1
├── part_2.jls       state of process 2
└── ...
```

Each process writes its own file, then the first process writes `checkpoint.jls` once every process has written its part. Each file is first written under a temporary name (`.tmp`) and then renamed, so a file is never half written.

The files are written with Julia's `Serialization` standard library, and they contain types from the packages (PartitionedArrays, SegregatedVMSSolver). The format can change between Julia versions. Read a checkpoint with the same Julia version and the same package versions (the same `Manifest.toml`) that wrote it.

To see the step and the time of a checkpoint:

```julia
using SegregatedVMSSolver
SegregatedVMSSolver.SolveProblem.read_checkpoint_info("Checkpoint")   # (ntime = 999, tn = 0.999, nparts = 4)
```

## Restarting from a checkpoint

```julia
initialp = InitialParameters(checkpoint="Checkpoint")
```

Then build `SimulationParameters` and the case as usual. The run:

1. reads `checkpoint.jls` and checks that this run has the same number of processes that wrote it;
2. builds the mesh, the spaces and the boundary conditions at the time of the checkpoint. The initial velocity `u0` is not used, and `checkpoint` cannot be given together with a restart file;
3. reads the file of each process into the velocity, the pressure, the velocity history and the time averages, and restores the random state and the eddies;
4. recomputes the advection velocity as it was at the end of the checkpoint step, and continues from the next step (step 1000 for a checkpoint at step 999). That step assembles the matrices from the restored state.

The log shows:

```
[ Info: Restarting from the checkpoint in Checkpoint: step 999, t = 0.999
```

### What must stay the same

The checkpoint holds the state of the run, not its parameters: the restarted run uses the parameters of its own script. To continue the run exactly, keep:

- the mesh and the number of processes (and `rank_partition` for a Cartesian mesh). Each process reads the file of its own part, so the partition must not change. METIS gives the same partition of a Gmsh mesh for the same mesh and the same number of processes;
- `t0` and `dt`, so that the checkpoint is at a step of this run. `tF` can be larger, to make the simulation longer;
- `matrix_freq_update`. The step after the checkpoint must update the matrices, and the run does not check this: with another value, the first steps would use matrices assembled from a zero velocity;
- the physical, solver and stabilization parameters, `time_window`, and the inflow (`TurbulenceParameters`);
- the Julia and package versions (see [Checkpoint files](@ref)).

The output settings can change: `vtu_interval`, `vtu_export`, `log_dir`, and `checkpoint_interval` (still a multiple of `matrix_freq_update`). To continue the HDF5 surface export, keep `name_tags` and `fieldexport` (see below).

A changed solver parameter, for example the preconditioner, does not stop the restart: the run continues from the saved state, but it no longer gives the same solution as a run without interruption.

### Output files

The steps between the checkpoint and the end of the interrupted run are computed twice. The restarted run treats its output files as follows:

| output | after a restart |
|---|---|
| `.vtu` fields (`save_sim_dir`) | Each file is named after the time of its step. The same steps are written, because `vtu_interval` counts steps from `t0`, and the steps computed again replace the old files. |
| HDF5 surface export (folder `<surface_dir>/<tag>`) | Continued: the step files after the checkpoint are removed, then the run writes its own. The run stops if `geometry.h5` does not hold the same nodes and fields; move the folder away to start a new one. A file `<surface_dir>/<tag>.h5` of an earlier version is left as it is, with a warning, and the run writes its steps to the folder. |
| profile lines (folder `<surface_dir>/<name>`) | Continued, as the HDF5 surface export: the samples after the checkpoint are removed. The run stops if `geometry.h5` does not hold the same points and fields. |
| CSV surface export (`surface_format=:csv`) | One file per field and time step: the steps computed again replace the old files. |
| diagnostic CSV files (`TGV_*_ERRRORS.csv`, `Enstrophy_EK.csv`) | Appended: the steps between the checkpoint and the end of the interrupted run appear twice. Keep the last row of each time when you read them. |

### Errors

The restart stops with an error before the first step when:

- `checkpoint_dir` has no `checkpoint.jls`;
- this run does not have the same number of processes that wrote the checkpoint;
- a part file is not from the step recorded in `checkpoint.jls`, or its size does not match the partition of this run;
- the checkpoint is not at a step of this run (different `t0` or `dt`, or `tF` before the checkpoint);
- with a synthetic-eddy inflow, the number of eddies is different;
- the folder of an HDF5 surface export or of profile lines holds other nodes (points) or other fields.

!!! warning "A run stopped while it writes a checkpoint"
    The part files are replaced one by one, and `checkpoint.jls` is replaced last. If the run stops while it writes a checkpoint, some part files can already hold the new step while `checkpoint.jls` still refers to the previous one. The restart then stops with the error `part_<p>.jls is not part <p> of the checkpoint of step <n>`, and neither checkpoint can be used. Writing a checkpoint takes a small fraction of the interval, but on a long run, keep a copy of the folder after a checkpoint is written.

## Checkpoints on a cluster

A simulation longer than the wall-time limit of a cluster can run as a chain of jobs that share the same script. The script starts the simulation the first time, then continues it from the latest checkpoint:

```julia
checkpoint_dir = "Checkpoint"
restart = isfile(joinpath(checkpoint_dir, "checkpoint.jls"))

solverp = SolverParameters(M=25, Number_Skip_Expansion=1e5, petsc_options=petsc_options_airfoil(), matrix_freq_update=5)
exportp = ExportParameters(name_tags=["airfoil"], fieldexport=[["ph", "friction", "force"]],
    checkpoint_interval=2000, checkpoint_dir=checkpoint_dir)
initialp = restart ? InitialParameters(checkpoint=checkpoint_dir) : InitialParameters(airfoil_restart_file)
```

With slurm, submit the jobs so that each one starts when the previous one ends, for any reason (`afterany`, which includes the wall-time limit):

```bash
jid=$(sbatch --parsable -t 24:00:00 -N 1 -n80 -p80CORE run_sim.sh)
for i in 1 2 3 4; do
    jid=$(sbatch --parsable --dependency=afterany:$jid -t 24:00:00 -N 1 -n80 -p80CORE run_sim.sh)
done
```

`run_sim.sh` is the job file of [MPI Run](@ref "Run in a Cluster"). Every job must use the same number of processes. Choose the interval so that the last checkpoint of each job comes shortly before the wall-time limit. Cancel the remaining jobs (`scancel`) when:

- the simulation reaches `tF`: a job that starts after the end continues from the last checkpoint and computes the last steps again;
- the simulation fails, for example if it diverges: the next job restarts from the same checkpoint and fails again.

## Exactness

On the same machine and with the same software, the restarted run computes the same solution, bit for bit, as a run without interruption. The test `test/CommonsTests/CheckpointTests.jl` checks this on a 2D Taylor-Green case on 4 processes, with the Taylor extrapolation and the time average on and the matrices updated every 2 steps. It compares 8 steps in one run with 3 steps, a checkpoint, and 5 more steps after the restart: the velocity, the pressure and the velocity history are identical. The ghost values of the velocity history can differ, but the solver never reads them. No test covers the restore of the synthetic-eddy inflow yet.

## Functions

The functions are in the module `SolveProblem`: [`write_checkpoint`](@ref SegregatedVMSSolver.SolveProblem.write_checkpoint), [`read_checkpoint!`](@ref SegregatedVMSSolver.SolveProblem.read_checkpoint!), [`read_checkpoint_info`](@ref SegregatedVMSSolver.SolveProblem.read_checkpoint_info) and [`checkpoint_step`](@ref SegregatedVMSSolver.SolveProblem.checkpoint_step).
