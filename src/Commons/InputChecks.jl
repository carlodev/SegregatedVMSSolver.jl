module InputChecks

# Checks of the inputs of a case, made by `solve` before anything else: the
# files the case reads exist and can be read, and the run has as many MPI
# processes as the partition has parts. Without them, a wrong path or a wrong
# number of processes shows up only after the mesh is read and partitioned,
# or as an MPI job aborted without a message.

using CSV
using DataFrames
using MPI
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.CreateProblem: restart_coordinate_columns, restart_velocity_columns,
    restart_pressure_column, restart_column_values
using SegregatedVMSSolver.SolveProblem: CHECKPOINT_INFO, read_checkpoint_info, checkpoint_part_file,
    check_checkpoint_interval

export check_inputs
export input_problems
export InvalidInputs

# The rows of the restart file read by the check: the columns are found, and
# their type inferred, from these.
const RESTART_CHECK_ROWS = 1000

"""
    InvalidInputs <: Exception

Thrown by [`check_inputs`](@ref): the problems found in the inputs of a case,
one message each.
"""
struct InvalidInputs <: Exception
    problems::Vector{String}
end

function Base.showerror(io::IO, e::InvalidInputs)
    n = length(e.problems)
    print(io, "InvalidInputs: ", n == 1 ? "1 problem" : "$n problems", " in the inputs of the case")
    foreach(p -> print(io, "\n  - ", p), e.problems)
end

"""
    input_problems(simcase; nranks=nothing) -> Vector{String}

The problems found in the inputs of `simcase`, one message each, empty if
there is none:

- `rank_partition`: positive integers, one per direction for a Cartesian mesh;
  with `nranks`, the number of MPI processes of the run, as many parts as
  processes;
- the Gmsh mesh file exists;
- the restart file (`InitialParameters(restartfile)`) exists and is a CSV file
  with the coordinates, the velocity and the pressure that the restart will
  look for (see `RestartData`), numeric. Only its first $(RESTART_CHECK_ROWS) rows are
  read: the rest is read when the initial condition is built;
- the checkpoint (`InitialParameters(checkpoint=...)`) exists, written by as
  many parts as `rank_partition` has, with the file of every part, and
  `checkpoint_interval` is a multiple of `matrix_freq_update`.
"""
function input_problems(simcase::SimulationCase; nranks::Union{Nothing,Integer}=nothing)
    meshp = mesh_params(simcase)
    problems = String[]
    append!(problems, partition_problems(meshp, nranks))
    append!(problems, mesh_file_problems(meshp.meshinfo))
    append!(problems, restart_problems(initial_params(simcase)))
    append!(problems, checkpoint_problems(simcase))
    return problems
end

"""
    check_inputs(simcase; nranks=nothing)

Throw [`InvalidInputs`](@ref) with all the problems [`input_problems`](@ref)
finds in the inputs of `simcase`. `solve` calls it first. To check a case
before submitting the job, give the number of processes of the job, e.g.
`check_inputs(simcase; nranks=80)`.
"""
function check_inputs(simcase::SimulationCase; nranks::Union{Nothing,Integer}=nothing)
    problems = input_problems(simcase; nranks)
    isempty(problems) || throw(InvalidInputs(problems))
    return nothing
end

"""
    check_inputs(simcase, comm::MPI.Comm)

Collective. Every process checks the inputs of `simcase`, as a file can be
missing on some nodes only, and process 0 throws [`InvalidInputs`](@ref)
with the problems of all of them: a problem not found by every process is
labelled with the processes and the hosts that found it.

The other processes then wait for the run to be aborted: `with_mpi` turns
the exception of process 0 into an error message and `MPI.Abort`. They do not
throw themselves, as their output goes to `devnull` and their abort could end
the run before process 0 prints the problems.
"""
function check_inputs(simcase::SimulationCase, comm::MPI.Comm)
    problems = input_problems(simcase; nranks=MPI.Comm_size(comm))
    MPI.Allreduce(length(problems), +, comm) == 0 && return nothing
    found = MPI.gather((gethostname(), problems), comm; root=0)
    MPI.Comm_rank(comm) == 0 && throw(InvalidInputs(merge_problems(found)))
    MPI.Barrier(comm) # process 0 never comes: wait for MPI.Abort
    throw(InvalidInputs(problems))
end

# The problems of all the processes, each once: found[r + 1] = (host,
# problems) of process r.
function merge_problems(found)
    nranks = length(found)
    order = String[]
    ranks = Dict{String,Vector{Int}}()
    for (r, (_, problems)) in enumerate(found), p in problems
        haskey(ranks, p) || push!(order, p)
        push!(get!(ranks, p, Int[]), r - 1)
    end
    return map(order) do p
        rs = ranks[p]
        length(rs) == nranks && return p
        hosts = unique(found[r + 1][1] for r in rs)
        shown = length(hosts) > 5 ? join(hosts[1:5], ", ") * ", ..." : join(hosts, ", ")
        "$p (on process$(length(rs) > 1 ? "es" : "") $(ranks_string(rs)) of $nranks, " *
        "host$(length(hosts) > 1 ? "s" : "") $shown)"
    end
end

# Sorted ranks as ranges: [0, 1, 2, 5] -> "0-2, 5".
function ranks_string(rs)
    runs = String[]
    i = 1
    while i <= length(rs)
        j = i
        while j < length(rs) && rs[j + 1] == rs[j] + 1
            j += 1
        end
        push!(runs, i == j ? "$(rs[i])" : "$(rs[i])-$(rs[j])")
        i = j + 1
    end
    return join(runs, ", ")
end


## Partition and number of processes

function partition_problems(meshp::MeshParameters, nranks)
    (; rank_partition, D, meshinfo) = meshp
    rp = rank_partition
    all(n -> n isa Integer && n >= 1, rp) ||
        return ["rank_partition $rp: the number of parts in each direction must be a positive integer"]
    problems = String[]
    meshinfo isa CartesianMeshParams && length(rp) != D &&
        push!(problems, "rank_partition $rp: one number of parts per direction, $D for this $(D)D Cartesian mesh")
    nparts = prod(rp)
    if nranks !== nothing && nparts != nranks
        push!(problems, "rank_partition $rp is $nparts part$(nparts > 1 ? "s" : ""), but the run has $nranks MPI " *
                        "process$(nranks > 1 ? "es" : ""): start it with $nparts (mpiexec -n $nparts, srun -n $nparts), " *
                        "or change rank_partition")
    end
    return problems
end

# Number of parts of the partition, or nothing if rank_partition is not valid.
function partition_parts(meshp::MeshParameters)
    rp = meshp.rank_partition
    return all(n -> n isa Integer && n >= 1, rp) ? prod(rp) : nothing
end


## Files

# Why `file` cannot be read, or nothing.
function file_problem(what, file)
    isempty(file) && return "$what: no file given"
    isdir(file) && return "$what $file is a folder, not a file"
    isfile(file) || return "$what $file not found" * working_directory(file)
    filesize(file) > 0 || return "$what $file is empty"
    return nothing
end

working_directory(path) = isabspath(path) ? "" : " (working directory $(pwd()))"

mesh_file_problems(::MeshInfo) = String[]

function mesh_file_problems(meshinfo::GmshMeshParams)
    problem = file_problem("mesh file", meshinfo.filename)
    return problem === nothing ? String[] : [problem]
end


## Restart file

function restart_problems(initialp::InitialParameters)
    (; restart, restartfile, restart_velocity, restart_pressure) = initialp
    restart || return String[]
    problem = file_problem("restart file", restartfile)
    problem === nothing || return [problem]
    df = try
        DataFrame(CSV.File(restartfile; limit=RESTART_CHECK_ROWS))
    catch e
        return ["restart file $restartfile cannot be read as a CSV file: $(sprint(showerror, e))"]
    end
    nrow(df) > 0 || return ["restart file $restartfile has no data rows"]
    # The columns as RestartData finds them; most of its errors start with
    # "<file>: ".
    try
        cx = restart_coordinate_columns(df, restartfile)
        cu, velocity_name = restart_velocity_columns(df, restartfile, restart_velocity)
        cp = restart_pressure_column(df, restartfile, restart_pressure, velocity_name)
        for c in (cp === nothing ? [cx; cu] : [cx; cu; cp])
            restart_column_values(df, c, restartfile)
        end
    catch e
        e isa ErrorException || rethrow()
        return ["restart file $restartfile: $(chopprefix(e.msg, "$restartfile: "))"]
    end
    return String[]
end


## Checkpoint

function checkpoint_problems(simcase::SimulationCase)
    (; checkpoint) = initial_params(simcase)
    (; checkpoint_interval) = export_params(simcase)
    (; matrix_freq_update) = solver_params(simcase)
    problems = String[]
    try
        check_checkpoint_interval(checkpoint_interval, matrix_freq_update)
    catch e
        e isa ArgumentError || rethrow()
        push!(problems, e.msg)
    end

    isempty(checkpoint) && return problems
    isdir(checkpoint) || return push!(problems, "checkpoint folder $checkpoint not found" * working_directory(checkpoint))
    isfile(joinpath(checkpoint, CHECKPOINT_INFO)) ||
        return push!(problems, "no checkpoint in $checkpoint (missing $CHECKPOINT_INFO)")
    info = try
        read_checkpoint_info(checkpoint)
    catch e
        return push!(problems, "$(joinpath(checkpoint, CHECKPOINT_INFO)) cannot be read: $(sprint(showerror, e))")
    end
    nparts = partition_parts(mesh_params(simcase))
    nparts === nothing && return problems
    if info.nparts != nparts
        push!(problems, "the checkpoint in $checkpoint was written by $(info.nparts) parts, rank_partition has " *
                        "$nparts: restart on the same partition")
    else
        absent = [p for p in 1:nparts if !isfile(checkpoint_part_file(checkpoint, p))]
        isempty(absent) || push!(problems, "the checkpoint in $checkpoint has no file for the parts $(ranks_string(absent))")
    end
    return problems
end

end
