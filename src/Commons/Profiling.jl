module Profiling

using TimerOutputs
using MPI

export TIMER
export @timeit
export profiling_enabled
export enable_profiling!
export disable_profiling!
export reset_profiling!
export record_krylov_iterations!
export record_time_step!
export STEP_LOG
export process_memory
export peak_process_memory
export reset_peak_memory!
export record_memory!
export MEMORY_LOG
export summarize_profile


"""
    TIMER

Global `TimerOutput` instrumenting the time loop: matrix assembly, PETSc
setup, linear solves, vector updates and output. It is disabled by default,
so each `@timeit TIMER` section costs a single branch. Call
`enable_profiling!()` before `solve`, then inspect it with
`TimerOutputs.print_timer(TIMER)` or `TimerOutputs.todict(TIMER)`.
"""
const TIMER = TimerOutput()

const StepRecord = @NamedTuple{
    step::Int,
    t::Float64,
    wall_time::Float64,
    matrix_update::Bool,
    inner_iterations::Int,
    velocity_krylov::Int,
    pressure_krylov::Int,
    process_memory::Int,
    julia_live_bytes::Int,
    petsc_objects::Int,
}

"""
    STEP_LOG

One record per time step, filled only while profiling is enabled: wall time,
inner iterations, Krylov iterations of the velocity and pressure solves, and
at the end of the step the process memory, the live Julia heap and the number
of live GridapPETSc objects.
"""
const STEP_LOG = StepRecord[]

# Krylov iterations accumulated during the current time step.
const KRYLOV_ITERATIONS = Dict(:velocity => 0, :pressure => 0)

const MemoryRecord = @NamedTuple{
    label::String,
    process_memory::Int,
    peak_memory::Int,
    julia_live_bytes::Int,
}

"""
    MEMORY_LOG

Memory at the end of each phase of a run (model, FE spaces, each matrix
allocation, PETSc setup, first matrix updates, ...), filled only while
profiling is enabled: process memory, peak process memory so far, live Julia
heap. The peak only grows, so the phase that raises it is the one where the
largest transient allocation happened.
"""
const MEMORY_LOG = MemoryRecord[]


# Live log: the files of this process, opened at its first record.
mutable struct LiveLog
    dir::String
    start::UInt64
    memory::Union{Nothing,IOStream}
    steps::Union{Nothing,IOStream}
end

const LIVE_LOG = Ref{Union{Nothing,LiveLog}}(nothing)

const LIVE_MEMORY_HEADER = "phase,elapsed_s,process_MiB,peak_MiB,julia_heap_MiB"
const LIVE_STEPS_HEADER = "step,t,elapsed_s,wall_time_s,matrix_update,inner_iterations,velocity_krylov," *
                          "pressure_krylov,process_MiB,peak_MiB,julia_heap_MiB,petsc_objects"


function __init__()
    disable_timer!(TIMER)
end

profiling_enabled() = TIMER.enabled

"""
    enable_profiling!(; live_dir=nothing)

Enable the timer, the step log and the memory log.

With `live_dir`, every process also appends each record to
`live_dir/memory_rank<r>.csv` and `live_dir/steps_rank<r>.csv` as soon as it
is made, one flushed line at a time. The records of a run that is still going,
or that was killed (out of memory, time limit), can then be read;
`summarize_profile(live_dir)` combines the ranks.
"""
function enable_profiling!(; live_dir::Union{Nothing,AbstractString}=nothing)
    close_live_log!()
    if live_dir !== nothing
        dir = abspath(live_dir)
        mkpath(dir)
        LIVE_LOG[] = LiveLog(dir, time_ns(), nothing, nothing)
    end
    enable_timer!(TIMER)
    return nothing
end

"""
    disable_profiling!()

Disable the timer and the logs, and close the live log files.
"""
function disable_profiling!()
    close_live_log!()
    disable_timer!(TIMER)
    return nothing
end

function close_live_log!()
    live = LIVE_LOG[]
    live === nothing && return nothing
    live.memory === nothing || close(live.memory)
    live.steps === nothing || close(live.steps)
    LIVE_LOG[] = nothing
    return nothing
end

# The MPI rank is known only once the MPI backend has started, which is why
# the files are opened at the first record and not by enable_profiling!.
process_rank() = MPI.Initialized() && !MPI.Finalized() ? MPI.Comm_rank(MPI.COMM_WORLD) : 0

function live_io!(live::LiveLog, kind::Symbol)
    io = getfield(live, kind)
    io === nothing || return io
    io = open(joinpath(live.dir, string(kind, "_rank", lpad(process_rank(), 4, '0'), ".csv")), "w")
    println(io, kind === :memory ? LIVE_MEMORY_HEADER : LIVE_STEPS_HEADER)
    setfield!(live, kind, io)
    return io
end

function write_live_line!(kind::Symbol, fields)
    live = LIVE_LOG[]
    live === nothing && return nothing
    io = live_io!(live, kind)
    println(io, join(fields, ','))
    flush(io)
    return nothing
end

live_mib(bytes) = round(bytes / 2^20; digits=1)
live_elapsed(live::LiveLog) = round((time_ns() - live.start) / 1e9; digits=3)

"""
    reset_profiling!()

Clear the timer and the step log. Call it outside of `solve`.
"""
function reset_profiling!()
    reset_timer!(TIMER)
    empty!(STEP_LOG)
    empty!(MEMORY_LOG)
    KRYLOV_ITERATIONS[:velocity] = 0
    KRYLOV_ITERATIONS[:pressure] = 0
    return nothing
end

function record_krylov_iterations!(field::Symbol, iterations::Integer)
    KRYLOV_ITERATIONS[field] += iterations
end

function record_time_step!(step::Int, t::Float64, wall_time::Float64, matrix_update::Bool,
    inner_iterations::Int, petsc_objects::Int)
    s = StepRecord((step, t, wall_time, matrix_update, inner_iterations,
        KRYLOV_ITERATIONS[:velocity], KRYLOV_ITERATIONS[:pressure],
        process_memory(), Int(Base.gc_live_bytes()), petsc_objects))
    push!(STEP_LOG, s)
    live = LIVE_LOG[]
    if live !== nothing
        write_live_line!(:steps, (s.step, s.t, live_elapsed(live), round(s.wall_time; digits=3),
            Int(s.matrix_update), s.inner_iterations, s.velocity_krylov, s.pressure_krylov,
            live_mib(s.process_memory), live_mib(peak_process_memory()), live_mib(s.julia_live_bytes),
            s.petsc_objects))
    end
    KRYLOV_ITERATIONS[:velocity] = 0
    KRYLOV_ITERATIONS[:pressure] = 0
end

# PROCESS_MEMORY_COUNTERS of the Windows API
struct ProcessMemoryCounters
    cb::UInt32
    PageFaultCount::UInt32
    PeakWorkingSetSize::Csize_t
    WorkingSetSize::Csize_t
    QuotaPeakPagedPoolUsage::Csize_t
    QuotaPagedPoolUsage::Csize_t
    QuotaPeakNonPagedPoolUsage::Csize_t
    QuotaNonPagedPoolUsage::Csize_t
    PagefileUsage::Csize_t
    PeakPagefileUsage::Csize_t
end
ProcessMemoryCounters() = ProcessMemoryCounters(sizeof(ProcessMemoryCounters), 0, 0, 0, 0, 0, 0, 0, 0, 0)

"""
    process_memory()

Memory of the process in bytes, including the memory allocated by PETSc:
resident set size on Linux, private bytes on Windows, 0 elsewhere.
"""
function process_memory()
    if Sys.islinux()
        for line in eachline("/proc/self/status")
            startswith(line, "VmRSS:") && return parse(Int, split(line)[2]) * 1024
        end
    elseif Sys.iswindows()
        counters = Ref(ProcessMemoryCounters())
        process = ccall((:GetCurrentProcess, "kernel32"), stdcall, Ptr{Cvoid}, ())
        ok = ccall((:K32GetProcessMemoryInfo, "kernel32"), stdcall, Cint,
            (Ptr{Cvoid}, Ref{ProcessMemoryCounters}, UInt32), process, counters, sizeof(ProcessMemoryCounters))
        ok != 0 && return Int(counters[].PagefileUsage)
    end
    return 0
end

"""
    peak_process_memory()

Peak memory of the process in bytes, with the definitions of
`process_memory`: peak resident set size (VmHWM) on Linux, peak private bytes
on Windows, 0 elsewhere.
"""
function peak_process_memory()
    if Sys.islinux()
        for line in eachline("/proc/self/status")
            startswith(line, "VmHWM:") && return parse(Int, split(line)[2]) * 1024
        end
    elseif Sys.iswindows()
        counters = Ref(ProcessMemoryCounters())
        process = ccall((:GetCurrentProcess, "kernel32"), stdcall, Ptr{Cvoid}, ())
        ok = ccall((:K32GetProcessMemoryInfo, "kernel32"), stdcall, Cint,
            (Ptr{Cvoid}, Ref{ProcessMemoryCounters}, UInt32), process, counters, sizeof(ProcessMemoryCounters))
        ok != 0 && return Int(counters[].PeakPagefileUsage)
    end
    return 0
end

"""
    reset_peak_memory!()

Reset the peak of `peak_process_memory` to the current memory. Possible on
Linux only; returns whether it was reset.
"""
function reset_peak_memory!()
    if Sys.islinux()
        try
            write("/proc/self/clear_refs", "5")
            return true
        catch
        end
    end
    return false
end

"""
    record_memory!(label)

When profiling is enabled, append the current and peak process memory and
the live Julia heap to `MEMORY_LOG` under `label`.
"""
function record_memory!(label::AbstractString)
    profiling_enabled() || return nothing
    r = MemoryRecord((String(label), process_memory(), peak_process_memory(), Int(Base.gc_live_bytes())))
    push!(MEMORY_LOG, r)
    live = LIVE_LOG[]
    if live !== nothing
        write_live_line!(:memory, (replace(r.label, ',' => ' '), live_elapsed(live),
            live_mib(r.process_memory), live_mib(r.peak_memory), live_mib(r.julia_live_bytes)))
    end
    return nothing
end


"""
    summarize_profile(dir) -> (memory_file, steps_file)

Combine the per-rank live logs written with `enable_profiling!(; live_dir=dir)`
into `dir/memory.csv` and `dir/steps.csv`:

- memory summed over the ranks (`total_GiB`, `peak_total_GiB`,
  `julia_heap_total_GiB`) and the largest rank (`peak_max_rank_GiB`); the sum
  of the per-rank peaks is an upper bound of the simultaneous peak;
- elapsed and wall times of the slowest rank;
- iteration counts and PETSc objects of the first rank.

Run it from a single process, during the run or after it. The ranks can be a
record apart while the run is going, or if it was killed: only the records
that every rank has written are combined.
"""
function summarize_profile(dir::AbstractString)
    memory = read_rank_logs(dir, "memory", 5)
    steps = read_rank_logs(dir, "steps", 12)
    gib(mib) = round(mib / 1024; digits=2)
    num(rows, k, j) = [parse(Float64, r[k][j]) for r in rows]

    memory_rows = map(1:minimum(length, memory)) do k
        (memory[1][k][1], maximum(num(memory, k, 2)), gib(sum(num(memory, k, 3))),
            gib(sum(num(memory, k, 4))), gib(maximum(num(memory, k, 4))), gib(sum(num(memory, k, 5))))
    end
    steps_rows = map(1:minimum(length, steps)) do k
        (steps[1][k][1:2]..., maximum(num(steps, k, 3)), maximum(num(steps, k, 4)), steps[1][k][5:8]...,
            gib(sum(num(steps, k, 9))), gib(sum(num(steps, k, 10))), gib(maximum(num(steps, k, 10))),
            gib(sum(num(steps, k, 11))), steps[1][k][12])
    end

    memory_file = write_summary(joinpath(dir, "memory.csv"),
        "phase,elapsed_s,total_GiB,peak_total_GiB,peak_max_rank_GiB,julia_heap_total_GiB", memory_rows)
    steps_file = write_summary(joinpath(dir, "steps.csv"),
        "step,t,elapsed_s,wall_time_s,matrix_update,inner_iterations,velocity_krylov,pressure_krylov," *
        "total_GiB,peak_total_GiB,peak_max_rank_GiB,julia_heap_total_GiB,petsc_objects", steps_rows)
    return memory_file, steps_file
end

# Complete records of each rank file `<kind>_rank<r>.csv`, as split fields. A
# line still being written has no newline yet, so it is left out.
function read_rank_logs(dir, kind, nfields)
    prefix = kind * "_rank"
    files = sort(filter(f -> startswith(f, prefix) && endswith(f, ".csv"), readdir(dir)))
    isempty(files) && error("no $(prefix)*.csv files in $dir")
    return map(files) do f
        lines = split(read(joinpath(dir, f), String), '\n')[2:end-1]
        filter(fields -> length(fields) == nfields, split.(chomp.(lines), ','))
    end
end

function write_summary(path, header, rows)
    open(path, "w") do io
        println(io, header)
        foreach(row -> println(io, join(row, ',')), rows)
    end
    return path
end

end
