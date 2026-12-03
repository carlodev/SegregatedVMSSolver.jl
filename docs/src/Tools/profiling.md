# Profiling

The solver can record where the time and the memory of a run go, and how many iterations each time step takes. Profiling is off by default. Off, each instrumented section costs a single branch, and the results of a run are the same with or without it.

## Enabling it

Enable profiling before calling `solve`:

```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.Profiling

enable_profiling!()
SegregatedVMSSolver.solve(mcase, with_mpi)
```

Each process then records, in its own memory:

- `TIMER`: the time and the Julia allocations of each section of the run (a `TimerOutput`);
- `STEP_LOG`: one record per time step;
- `MEMORY_LOG`: the memory at the end of each phase of the setup and of the first matrix updates.

They can be read after `solve` returns, in the same script. With MPI, every process has its own records, and only process 0 prints (the solver sends the output of the other processes to `devnull`):

```julia
show(TIMER)                               # the table of the sections
open(io -> show(io, TIMER), "timer.txt", "w")
STEP_LOG[end].pressure_krylov             # pressure Krylov iterations of the last step
```

These records are lost if the run does not end: killed for lack of memory, or at the time limit of a cluster job. For long or large runs, write them to files as they are made (see [Live logs](@ref)).

`disable_profiling!()` turns profiling off again, and `reset_profiling!()` clears the records before another run in the same session.

## What is recorded

### Timer

The sections nest. The main ones:

| section | content |
|---|---|
| `PETSc initial setup` | the first setup of the velocity and pressure solvers |
| `time step` | the whole time step, the sum of the sections below |
| `matrix assembly` | the matrices, at the steps where they are updated; one subsection per matrix: `Auu`, `ML` (with `Tuu`), `Aup`, `Apu`, `Tpu`, `S`, `App` |
| `PETSc numerical setup` | for the `velocity` and the `pressure`: `copy to PETSc` (the new values of the matrix) and `KSPSetUp` (the preconditioner) |
| `inner iterations` | `velocity RHS`, `velocity solve`, `pressure RHS`, `pressure solve` (each solve with its `KSPSolve`), `velocity/pressure update` |
| `SEM convection`, `inflow velocity` | with a synthetic-eddy inflow: moving the eddies, and the Dirichlet values on the inlet |
| `VMS2 vector` | the second VMS term, with `VMS(order; reynolds_stress=true)` |
| `output` | `.vtu` files, surface export and diagnostics |
| `checkpoint` | writing a checkpoint |

The allocations column counts Julia allocations only. The memory allocated by PETSc (matrices, preconditioners) does not appear in it, but it is in the process memory of the step and memory logs.

### Step log

`STEP_LOG` holds one record per time step:

| field | content |
|---|---|
| `step`, `t` | time step and time |
| `wall_time` | duration of the step, in seconds |
| `matrix_update` | whether the matrices were updated at this step |
| `inner_iterations` | inner iterations of the step |
| `velocity_krylov`, `pressure_krylov` | Krylov iterations of the step, summed over its inner iterations |
| `process_memory` | memory of the process at the end of the step, in bytes |
| `julia_live_bytes` | live Julia heap, in bytes |
| `petsc_objects` | PETSc objects alive (a growing number is a leak) |

### Memory log

`MEMORY_LOG` holds the memory at the end of each phase: `model`, `FE spaces`, `initial conditions`, the allocation of each matrix (`allocate Auu`, ...), `matrices filled`, `vectors`, `PETSc initial setup`, the first two matrix updates (`update 1: matrix assembly`, `update 1: PETSc setup`, ...) and `end of time loop`. Each record has:

- `process_memory`: the memory of the process;
- `peak_memory`: the largest memory of the process so far. It only grows, so the phase where it jumps is the one with the largest temporary allocation;
- `julia_live_bytes`: the live Julia heap.

The memory of the process includes the memory allocated by PETSc. It is the resident set size on Linux (`VmRSS`, peak `VmHWM`) and the private bytes on Windows; elsewhere it is 0. On Linux, `reset_peak_memory!()` resets the peak to the current memory.

## Live logs

With `live_dir`, every process also writes each record to a file of its own as soon as it is made, one line at a time:

```julia
enable_profiling!(live_dir="Profile")
SegregatedVMSSolver.solve(mcase, with_mpi)
```

The folder gets, for every process `r`:

- `memory_rank<r>.csv`: `phase, elapsed_s, process_MiB, peak_MiB, julia_heap_MiB`;
- `steps_rank<r>.csv`: `step, t, elapsed_s, wall_time_s, matrix_update, inner_iterations, velocity_krylov, pressure_krylov, process_MiB, peak_MiB, julia_heap_MiB, petsc_objects`.

`elapsed_s` is the time since `enable_profiling!`. The files can be read while the run is going, and they keep everything that was recorded when a run is killed: the last line of the memory file is the last phase the run finished.

`summarize_profile` combines the files of all the processes:

```julia
using SegregatedVMSSolver.Profiling
memory_file, steps_file = summarize_profile("Profile")
```

It writes into the same folder:

- `memory.csv`: for each phase, the elapsed time of the slowest process, the memory summed over the processes (`total_GiB`), the sum of their peaks (`peak_total_GiB`), the largest peak of a single process (`peak_max_rank_GiB`) and the Julia heap summed over the processes;
- `steps.csv`: for each step, the elapsed and wall times of the slowest process, the iteration counts and PETSc objects of process 0, and the memory columns as in `memory.csv`.

The processes reach their peaks at different moments, so `peak_total_GiB` is an upper bound of the memory the whole run needed at once.

Run it from a single Julia process, during the run or after it, for example on the login node of a cluster:

```bash
julia --project=<env> -e 'using SegregatedVMSSolver.Profiling; summarize_profile("Profile")'
```

While the run is going, or if it was killed, the processes can be a record apart: only the records that every process has written are combined.

!!! tip "Sizing a large run"
    Run the case on a few coarser meshes with the same number of cells per process, and read the peak memory per cell from `memory.csv`. The peak usually jumps at two phases: `allocate Auu`, where the sparsity pattern of the matrices is built, and `PETSc initial setup`, where the matrices are copied to PETSc and the preconditioners are built. On a 3D Taylor–Green run with Q2 elements on 64 processes, the peak summed over the processes rose from 156 to 280 GiB at the first and to 340 GiB at the second.
