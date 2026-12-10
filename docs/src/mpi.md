# MPI Run
The code runs in parallel with the Message Passing Interface (MPI). The same script can run:
 - in the `REPL`, with `SegregatedVMSSolver.solve(simcase, with_debug)`: the parts of the mesh run one after the other in a single process. It is useful to debug the code and see the errors, but much slower.
 - with MPI, with `SegregatedVMSSolver.solve(simcase, with_mpi)`: one process per part.

Only the backend passed to `solve` changes between the two. Both come from PartitionedArrays: `using PartitionedArrays: with_debug, with_mpi`.

A script with `with_mpi` runs on one process with `julia --project=. run_simulation.jl`. On several processes, launch it from a terminal with the [`mpiexecjl`](https://juliaparallel.org/MPI.jl/stable/configuration/#Julia-wrapper-for-mpiexec) script of [`MPI.jl`](https://github.com/JuliaParallel/MPI.jl), installed once with `using MPI; MPI.install_mpiexecjl()`. For example, on 4 processes, with the environment of the current folder:

```bash
mpiexecjl --project=. -n 4 julia run_simulation.jl
```

`mpiexecjl` uses the MPI library of the environment given by its `--project` option, and starts the processes in that environment.

## Run in a Cluster
The solver is tested on a Slurm cluster with these modules:

```bash
module load julia/1.12.6
module load OpenMPI
module load PETSc/3.19.6
```

Create the environment of the simulations in a folder of the cluster, as in [Suggested setup](@ref), with GridapPETSc pinned to 0.5.3. The scripts below assume this layout: the first job runs in the folder of the environment (`--project=.`), the second in a subfolder with the simulation script `run_simulation.jl` (`--project=../`).

### Install and precompile

Before the first run, and after every change of the environment, install and precompile the packages in a short job, on a compute node with the same modules as the runs:

```bash
#!/bin/bash
#SBATCH --job-name=init
#SBATCH --partition=interactive
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=02:00:00
#SBATCH --mem=0
#SBATCH --cpus-per-task=8

module load julia/1.12.6
module load OpenMPI
module load PETSc/3.19.6

# Install and precompile the packages, and restore their artifacts (e.g. gmsh)
julia --project=. -e '
  using Pkg
  Pkg.update()
  Pkg.build()
  Pkg.instantiate()
  Pkg.precompile()
'

# Load the packages with the flags of the runs, to compile them for these flags too
julia --project=. -O3 --check-bounds=no -e '
  using PartitionedArrays
  using SegregatedVMSSolver
  using MPI
'
```

- `Pkg.update()` leaves GridapPETSc at the pinned version.
- Julia keeps compiled code for each set of flags, such as `-O3` and `--check-bounds=no`. The second command compiles the packages for the flags of the runs. Without it, the processes of the first run would compile them when the job starts.
- The partition names (`interactive` here) are those of the test cluster: use those of yours.

!!! info "PETSc and MPI of the cluster"
    `Pkg.build()` builds GridapPETSc with the PETSc library given by the environment variable `JULIA_PETSC_LIBRARY`, or with the PETSc of `PETSc_jll` when it is not set. To use the PETSc of the module, which has hypre (needed by `petsc_options_airfoil()`, see [Airfoil cases](@ref)), set the variable before `Pkg.build()` if the module does not, for example `export JULIA_PETSC_LIBRARY=$EBROOTPETSC/lib/libpetsc.so` for an EasyBuild module. The build is shared by all the environments with the same version of GridapPETSc: building it without the variable switches them all back to `PETSc_jll`.

    MPI.jl must then use the MPI library of that PETSc, the OpenMPI of the module. If the Julia module of the cluster does not set it, run once in the environment `using MPIPreferences; MPIPreferences.use_system_binary()` (with the package MPIPreferences added).

### Job script

A simulation on 128 processes over 4 nodes:

```bash
#!/bin/bash
#SBATCH --job-name=sd
#SBATCH --partition=interactive
#SBATCH --ntasks=128          # total number of MPI processes
#SBATCH --nodes=4
#SBATCH --time=8:00:00
#SBATCH --mem=0               # all the memory of the nodes

module load julia/1.12.6
module load OpenMPI
module load PETSc/3.19.6

export OPENBLAS_NUM_THREADS=1        # one thread per MPI process
export OMP_NUM_THREADS=1
export UCX_WARN_UNUSED_ENV_VARS=n    # for MPI.jl

srun julia --project=../ -O3 --check-bounds=no --heap-size-hint=8GB -L run_simulation.jl
```

Submit it with `sbatch run_sim.sh`.

- The number of processes must be the number of parts of `rank_partition` (`prod(rank_partition)`): the run stops at the start if they differ, see [Checks at the start](@ref).
- One thread per process: the MPI processes already use all the cores, and BLAS or OpenMP threads would compete with them.
- `UCX_WARN_UNUSED_ENV_VARS=n` silences the warnings of UCX, the network layer of OpenMPI, about the variables that MPI.jl sets for it.
- `--heap-size-hint` makes Julia collect garbage more often as the memory of a process approaches the given size. Set it slightly below the memory of a node divided by the processes on it (see [SolverParameters](@ref)).
- The Julia flags (`-O3 --check-bounds=no`) are those of the precompilation job, so the processes start without compiling.

If the simulation needs more time than the cluster allows for one job, write checkpoints and run it as a chain of jobs, each continuing from the latest checkpoint: see [Checkpoints on a cluster](@ref).

To see where the time and the memory of a run go, enable profiling with live logs, `enable_profiling!(live_dir="Profile")`. Every process writes its records to a file as they are made, so they can be read from the login node while the job runs, and they are kept if the job is killed: see [Profiling](Tools/profiling.md).

Only process 0 prints: the solver sends the output of the other processes to `devnull`. An error on another process shows only as the job being aborted. To see it, run a script that calls the steps of `solve` without that redirection, with `srun -l` to label each line with its process.

## Checks at the start
Before reading the mesh, `solve` checks the inputs of the case and stops with an `InvalidInputs` error listing every problem found:

- the number of MPI processes is the number of parts of `rank_partition`;
- the Gmsh mesh file exists;
- the restart file exists and has the coordinates, the velocity and the pressure the restart looks for (`restart_velocity`, `restart_pressure`), numeric; only its first 1000 rows are read at this point;
- the checkpoint folder holds a checkpoint written by as many parts as `rank_partition` has, and `checkpoint_interval` is a multiple of `matrix_freq_update`.

Every process checks, as a path can be missing on some nodes only, and process 0 prints the problems of all: a problem not found by every process names the processes and the hosts that found it.

The same checks can be run before submitting a job, on the login node, giving the number of processes of the job:
```julia
check_inputs(simcase; nranks=80)
```
