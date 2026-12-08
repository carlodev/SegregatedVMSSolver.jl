# Stop the run when it diverges. solve_case throws SimulationDiverged:
#
# - at once, when a linear solve stops on NaN/Inf or on a failed
#   preconditioner (KSP_FATAL_REASONS), or when a velocity or pressure
#   correction is not finite;
# - when more than `max_diverging_steps` (SolverParameters) consecutive time
#   steps diverge: their inner iterations end with a velocity or pressure
#   correction larger than the first one, the "Simulation not converging"
#   warning of evaluate_convergence at the last inner iteration.
#
# Every decision is taken from collective values, the KSP reason and global
# norms, so every rank throws at the same point. Under with_mpi, rank 0 prints
# the error and PartitionedArrays aborts the job.

"""
    SimulationDiverged(msg)

Thrown by `solve_case` when the run diverges: a linear solve that PETSc stops
with `DIVERGED_NANORINF` or `DIVERGED_PC_FAILED`, a correction with NaN or
Inf, or more than `max_diverging_steps` consecutive diverging time steps
(see `SolverParameters`).
"""
struct SimulationDiverged <: Exception
    msg::String
end

Base.showerror(io::IO, e::SimulationDiverged) = print(io, "SimulationDiverged: ", e.msg)

# KSPConvergedReason, petscksp.h: the same values in PETSc 3.19 and 3.25.
const KSP_DIVERGED_NAMES = Dict(
    -2 => "DIVERGED_NULL", -3 => "DIVERGED_ITS", -4 => "DIVERGED_DTOL",
    -5 => "DIVERGED_BREAKDOWN", -6 => "DIVERGED_BREAKDOWN_BICG",
    -7 => "DIVERGED_NONSYMMETRIC", -8 => "DIVERGED_INDEFINITE_PC",
    -9 => "DIVERGED_NANORINF", -10 => "DIVERGED_INDEFINITE_MAT",
    -11 => "DIVERGED_PC_FAILED", -12 => "DIVERGED_USER")

# The reasons that stop the run at once: the increment is NaN/Inf or garbage.
# The others do not: the solver goes on with the increment PETSc returns, as
# before. Runs whose inner iterations converge can hit them at every solve,
# e.g. DIVERGED_ITS, or DIVERGED_INDEFINITE_PC with CG and block Jacobi on the
# periodic TGV3D; if the run really diverges, the step rule stops it.
const KSP_FATAL_REASONS = (-9, -11)

ksp_reason_name(reason::Integer) = get(KSP_DIVERGED_NAMES, reason, "reason $reason")

step_label(ntime, tn) = "time step $ntime, t = $tn"

"""
    check_linear_solve(reason, field, ntime, tn)

Throw `SimulationDiverged` if `reason`, the `KSPConvergedReason` of the
`field` solve ("velocity" or "pressure"), is in `KSP_FATAL_REASONS`.
"""
function check_linear_solve(reason::Integer, field::AbstractString, ntime, tn)
    reason in KSP_FATAL_REASONS &&
        throw(SimulationDiverged("the $field solve stopped with $(ksp_reason_name(reason)) at $(step_label(ntime, tn))"))
    return nothing
end

check_linear_solve(ns, field::AbstractString, ntime, tn) =
    check_linear_solve(ksp_converged_reason(ns), field, ntime, tn)

"""
    check_finite_corrections(norm_Δa, norm_Δp, ntime, tn)

Throw `SimulationDiverged` if the norm of the velocity or pressure correction
of an inner iteration is NaN or Inf. Without this, a NaN would end the inner
iterations as if they had converged: the ratios of the norms are NaN, and
`NaN < a_err_threshold` is false.
"""
function check_finite_corrections(norm_Δa::Real, norm_Δp::Real, ntime, tn)
    bad = [name for (name, n) in (("velocity", norm_Δa), ("pressure", norm_Δp)) if !isfinite(n)]
    isempty(bad) ||
        throw(SimulationDiverged("the $(join(bad, " and ")) correction is not finite (NaN or Inf) at $(step_label(ntime, tn))"))
    return nothing
end

"""
    DivergenceMonitor(max_steps)

Counts the consecutive diverging time steps; see `end_of_step!`.
"""
mutable struct DivergenceMonitor
    max_steps::Int   # the run stops at max_steps + 1 consecutive diverging steps
    count::Int       # consecutive diverging steps so far
end

DivergenceMonitor(max_steps::Integer) = DivergenceMonitor(max_steps, 0)

"""
    end_of_step!(monitor, ratio_a, ratio_p, ntime, tn)

Count the time step as diverging if its inner iterations end with a velocity or
pressure ratio below 1: `ratio = ‖first correction‖ / ‖last correction‖`, as
in `evaluate_convergence`. A step that does not diverge resets the count.
Throw `SimulationDiverged` when more than `monitor.max_steps` consecutive steps
diverge.
"""
function end_of_step!(monitor::DivergenceMonitor, ratio_a::Real, ratio_p::Real, ntime, tn)
    diverging = [name for (name, r) in (("velocity", ratio_a), ("pressure", ratio_p)) if r < 1]
    if isempty(diverging)
        monitor.count = 0
        return monitor
    end
    monitor.count += 1
    what = "the inner iterations of $(step_label(ntime, tn)) diverged ($(join(diverging, " and ")): " *
           "last correction larger than the first)"
    monitor.count > monitor.max_steps &&
        throw(SimulationDiverged("$what, $(monitor.count) consecutive diverging time steps, more than max_diverging_steps = $(monitor.max_steps)"))
    @warn "$what: $(monitor.count) of at most $(monitor.max_steps) consecutive diverging time steps"
    return monitor
end
