# Exact checkpoint and restart of the time loop.
#
# Each part writes its local values (own and ghost) of the state carried from
# one time step to the next: velocity, pressure, the velocity history of the
# Taylor extrapolation and the time averages, plus the random state and the
# eddies of the synthetic-eddy inflow. A restart reads them back on the same
# partition, so the run continues bit for bit.
#
# The matrices are not saved: a checkpoint is written only at the end of a
# step followed by a matrix update, so the restarted run assembles them from
# the restored state, as the uninterrupted run does.

using Serialization
using Random

const CHECKPOINT_INFO = "checkpoint.jls"
checkpoint_part_file(dir, part) = joinpath(dir, "part_$(part).jls")

local_arrays(v::PVector) = partition(v)

"""
    checkpoint_step(ntime, checkpoint_interval)

Whether the end of time step `ntime` is a checkpoint: every
`checkpoint_interval` steps, at the step before a multiple of the interval.
The interval is a multiple of `matrix_freq_update`, so the next step updates
the matrices.
"""
checkpoint_step(ntime::Int, checkpoint_interval::Int) =
    checkpoint_interval > 0 && mod(ntime + 1, checkpoint_interval) == 0

# mkpath from several processes at once: another one may create the folder
# between the test and the creation.
safe_mkpath(dir) = try
    mkpath(dir)
catch
    isdir(dir) || rethrow()
end

function check_checkpoint_interval(checkpoint_interval::Int, matrix_freq_update::Int)
    checkpoint_interval > 0 && mod(checkpoint_interval, matrix_freq_update) != 0 &&
        throw(ArgumentError("checkpoint_interval ($checkpoint_interval) must be a multiple of matrix_freq_update ($matrix_freq_update)"))
end

# State of the synthetic-eddy inflow: the eddies move at every time step and
# are regenerated at random when they leave the virtual box.
function inflow_state(simcase::SimulationCase)
    tp = turbulence_params(simcase)
    tp.TurbulenceInlet || return nothing
    return (; eddies=deepcopy(tp.Eddies), vbox=deepcopy(tp.Vboxinfo))
end

# Copy the fields of `src` into the mutable object `dst`: the boundary
# conditions hold references to the eddies and to the virtual box.
copy_fields!(dst, src) = foreach(f -> setfield!(dst, f, getfield(src, f)), fieldnames(typeof(dst)))

function restore_inflow!(simcase::SimulationCase, state)
    state === nothing && return nothing
    tp = turbulence_params(simcase)
    length(tp.Eddies) == length(state.eddies) || error("the checkpoint has $(length(state.eddies)) eddies, the case $(length(tp.Eddies))")
    foreach(copy_fields!, tp.Eddies, state.eddies)
    copy_fields!(tp.Vboxinfo, state.vbox)
    return nothing
end

"""
    write_checkpoint(dir, problem, simcase, vectors, averages, ntime, tn)

Collective. Write the state at the end of time step `ntime` (time `tn`) to
`dir`: one file per part, then the file `checkpoint.jls` with the step and
the time, written once every part has written its own. Each file is first
written to a temporary name and then renamed, so no file is half written. The
part files are replaced one by one: a run stopped during the write can leave
part files of step `ntime` next to the `checkpoint.jls` of the previous
checkpoint, which `read_checkpoint!` reports as an error.
"""
function write_checkpoint(dir::AbstractString, problem::FEProblem, simcase::SimulationCase,
    V_::SegregatedVectors, (uh_avg, ph_avg), ntime::Int, tn::Float64)

    (; parts) = problem
    nparts = length(parts)
    inflow = inflow_state(simcase)
    written = map(parts, local_arrays(V_.um), local_arrays(V_.pm), map(local_arrays, V_.ũ_vector)...,
        local_arrays(get_free_dof_values(uh_avg)), local_arrays(get_free_dof_values(ph_avg))) do part, um, pm, h1, h2, h3, h4, ua, pa
        safe_mkpath(dir)
        state = (; part, nparts, ntime, tn, um, pm, history=(h1, h2, h3, h4), uh_avg=ua, ph_avg=pa,
            rng=copy(Random.default_rng()), inflow)
        file = checkpoint_part_file(dir, part)
        open(io -> serialize(io, state), file * ".tmp", "w")
        mv(file * ".tmp", file; force=true)
        1
    end
    # Every part has written its file: record the checkpoint.
    total = reduction(+, written; destination=MAIN)
    map_main(total) do n
        info = joinpath(dir, CHECKPOINT_INFO)
        open(io -> serialize(io, (; ntime, tn, nparts=n)), info * ".tmp", "w")
        mv(info * ".tmp", info; force=true)
    end
    @info "Checkpoint written to $dir: step $ntime, t = $tn"
    return nothing
end

"""
    read_checkpoint_info(dir) -> (; ntime, tn, nparts)

Step, time and number of parts of the checkpoint in `dir`.
"""
function read_checkpoint_info(dir::AbstractString)
    file = joinpath(dir, CHECKPOINT_INFO)
    isfile(file) || error("no checkpoint in $dir (missing $CHECKPOINT_INFO)")
    return open(deserialize, file)
end

"""
    read_checkpoint!(dir, problem, simcase, vectors, averages) -> (ntime, tn)

Collective. Restore the state written by `write_checkpoint` into the vectors
and the averages, which must have been allocated on the same partition.
"""
function read_checkpoint!(dir::AbstractString, problem::FEProblem, simcase::SimulationCase,
    V_::SegregatedVectors, (uh_avg, ph_avg))

    info = read_checkpoint_info(dir)
    (; parts) = problem
    info.nparts == length(parts) ||
        error("the checkpoint in $dir was written by $(info.nparts) parts, this run has $(length(parts)): restart on the same partition")
    fu, fp = get_free_dof_values(uh_avg), get_free_dof_values(ph_avg)
    inflow = map(parts, local_arrays(V_.um), local_arrays(V_.pm), map(local_arrays, V_.ũ_vector)...,
        local_arrays(fu), local_arrays(fp)) do part, um, pm, h1, h2, h3, h4, ua, pa
        state = open(deserialize, checkpoint_part_file(dir, part))
        (state.part == part && state.ntime == info.ntime) ||
            error("$(checkpoint_part_file(dir, part)) is not part $part of the checkpoint of step $(info.ntime)")
        for (dst, src) in zip((um, pm, h1, h2, h3, h4, ua, pa), (state.um, state.pm, state.history..., state.uh_avg, state.ph_avg))
            length(dst) == length(src) || error("the checkpoint in $dir does not match the partition of this run")
            copyto!(dst, src)
        end
        copy!(Random.default_rng(), state.rng)
        state.inflow
    end
    # The case is replicated on every process: restore the inflow on each one.
    map(state -> restore_inflow!(simcase, state), inflow)
    @info "Restarting from the checkpoint in $dir: step $(info.ntime), t = $(info.tn)"
    return info.ntime, info.tn
end
