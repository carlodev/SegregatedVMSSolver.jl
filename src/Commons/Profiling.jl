module Profiling

using TimerOutputs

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


function __init__()
    disable_timer!(TIMER)
end

profiling_enabled() = TIMER.enabled

enable_profiling!() = enable_timer!(TIMER)

disable_profiling!() = disable_timer!(TIMER)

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
    push!(STEP_LOG, StepRecord((step, t, wall_time, matrix_update, inner_iterations,
        KRYLOV_ITERATIONS[:velocity], KRYLOV_ITERATIONS[:pressure],
        process_memory(), Int(Base.gc_live_bytes()), petsc_objects)))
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
    push!(MEMORY_LOG, MemoryRecord((String(label), process_memory(), peak_process_memory(),
        Int(Base.gc_live_bytes()))))
    return nothing
end

end
