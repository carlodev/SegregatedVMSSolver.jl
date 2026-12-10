# Test PETSc option variants on the case of Airfoil3D_FrozenInflow.jl: 3D
# airfoil with the frozen inflow of a 2D run and synthetic eddies on the inlet.
# Each variant runs STEPS time steps from the same snapshot with the same
# eddies; one line per variant reports the inner iterations, the Krylov
# iterations and time per solve, the setup time per matrix update, the solver
# time per step and the peak memory. Nothing is exported.
#
# Usage, from the repository root (the mesh is split in as many parts as ranks):
#   mpiexecjl -n 32 julia --project=. examples/3D/Airfoil3D_FrozenInflow_solvers.jl
#   srun julia --project=. examples/3D/Airfoil3D_FrozenInflow_solvers.jl asm:amg asm:mumps
# The arguments, velocity:pressure, choose the runs; none: every run in RUNS.
# progress.log starts with the placement (nodes, ranks per node, threads):
# check it before comparing runs on different rank counts.
#
# Set OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1 in the job script: hypre and
# MUMPS call a threaded BLAS, which oversubscribes the cores.
#
# Output, in ./solver_variants:
#   progress.log           rank 0: one line per stage, the last one says where it stopped
#   error_rank<r>.txt      every rank: its errors with the backtrace
#   summary_<date>.csv     one row per variant, written as soon as it finishes
#   logs/<vel>_<pres>.log  rank 0 output of the variant: converged reasons,
#                          MUMPS statistics, and at the end the options PETSc
#                          did not use (a misspelled or version-specific name)
# progress.log and error_rank<r>.txt are closed after each line: they survive
# an MPI.Abort, which loses the output still on its way to the job log.
# PETSc errors and crashes (signal 11, ...) go to stderr, i.e. to the job log.
#
# A variant that fails (unknown PC type, a solve that does not converge within
# max_it, MUMPS out of memory) is reported as FAILED and the next one runs. A
# failure on some ranks only would hang the run instead.
#
# Peak memory: on Linux it is reset before each variant, but the Julia heap is
# not returned to the system, so later variants carry the largest earlier
# footprint. Trust only large differences; for exact numbers run one variant
# per job.

using PartitionedArrays
using SyntheticEddyMethod
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolverOptions
using SegregatedVMSSolver.Profiling
using SegregatedVMSSolver.SolveProblem: solve_case
using Printf
using Dates
using Logging

include(joinpath(@__DIR__, "FrozenInflow.jl"))
using .FrozenInflow

# Dependencies of the solver, taken from it so that the environment does not
# need to list them.
const MPI = SegregatedVMSSolver.MPI
const TimerOutputs = SegregatedVMSSolver.Profiling.TimerOutputs
const GridapPETSc = SegregatedVMSSolver.SolverOptions.GridapPETSc


# ── Case: as in Airfoil3D_FrozenInflow.jl ─────────────────────────────────────

const mesh_file = joinpath(@__DIR__, "sd7003s_SEM_3D.msh")
const snapshot = joinpath(@__DIR__, "2D_START.csv")

const C = 1.0   # the inlet is the plane x = -C, 1c in front of the airfoil
const Hz = 0.2  # span, z from 0 to Hz

const t0 = 0.0
const dt = 0.002
const Re = 60_000
const D = 3
# one mesh part per MPI rank
nranks() = MPI.Comm_size(MPI.COMM_WORLD)
rank_partition() = (nranks(), 1, 1)

const TI = 0.01
const σ = 0.05

const STEPS = 10          # time steps per variant
const FREQ = 1            # matrix_freq_update, as in the run
const OUTDIR = abspath("solver_variants")

# The eddies are built with the case for every variant: TurbulenceParameters
# seeds the random generator (1234) and is changed by the run.
function build_case(petsc, inflow; steps=STEPS)
    sprob = StabilizedProblem(VMS(1))
    timep = TimeParameters(t0=t0, dt=dt, tF=t0 + steps * dt)
    physicalp = PhysicalParameters(Re=Re)
    Vboxinfo = VirtualBox((-0.5, 0.5), (0.0, Hz); σ=σ)
    turbulencep = TurbulenceParameters(TI, Vboxinfo, physicalp, PlaneInlet(x_inlet=-C))
    solverp = SolverParameters(M=25, Number_Skip_Expansion=1e5, petsc_options=petsc, matrix_freq_update=FREQ)
    exportp = ExportParameters(printinitial=false, printmodel=false, benchmark=true)
    meshp = MeshParameters(rank_partition(), D, mesh_file)
    simparams = SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)
    return FrozenInflowCase(meshp, simparams, sprob; inflow, snapshot,
                            velocity="uh_avg", pressure="ph_avg", method=:linear)
end


# ── Variants ───────────────────────────────────────────────────────────────────

# velocity half: Krylov part + preconditioner part
const GMRES = " -vel_ksp_type gmres -vel_ksp_gmres_restart 50 -vel_ksp_pc_side right -vel_ksp_rtol 1.e-6 "
const ASM = " -vel_pc_type asm -vel_sub_pc_type ilu "

const VEL = Dict(
    :asm      => GMRES * ASM * " -vel_pc_asm_overlap 1 ",
    :asm_rcm  => GMRES * ASM * " -vel_pc_asm_overlap 1 -vel_sub_pc_factor_mat_ordering_type rcm ",
    :asm_ilu1 => GMRES * ASM * " -vel_pc_asm_overlap 1 -vel_sub_pc_factor_levels 1 ",
    :asm_ov2  => GMRES * ASM * " -vel_pc_asm_overlap 2 ",
    :bjacobi  => GMRES * " -vel_pc_type bjacobi -vel_sub_pc_type ilu ",
    :bcgs     => " -vel_ksp_type bcgs -vel_ksp_pc_side right -vel_ksp_rtol 1.e-6 " * ASM * " -vel_pc_asm_overlap 1 ",
    :euclid   => GMRES * " -vel_pc_type hypre -vel_pc_hypre_type euclid ",
    :amg5     => GMRES * " -vel_pc_type hypre -vel_pc_hypre_type boomeramg \
                 -vel_pc_hypre_boomeramg_coarsen_type HMIS -vel_pc_hypre_boomeramg_interp_type ext+i \
                 -vel_pc_hypre_boomeramg_P_max 4 -vel_pc_hypre_boomeramg_strong_threshold 0.5 \
                 -vel_pc_hypre_boomeramg_max_levels 5 ",
)

# pressure half
const CG = " -pres_ksp_type cg -pres_ksp_norm_type unpreconditioned -pres_ksp_rtol 1.e-4 "
const AMG = " -pres_pc_type hypre -pres_pc_hypre_type boomeramg -pres_pc_hypre_boomeramg_interp_type ext+i \
             -pres_pc_hypre_boomeramg_P_max 4 -pres_pc_hypre_boomeramg_relax_type_all l1scaled-SOR/Jacobi "
const HMIS = " -pres_pc_hypre_boomeramg_coarsen_type HMIS "
const MUMPS = " -pres_pc_type cholesky -pres_pc_factor_mat_solver_type mumps -pres_ksp_reuse_preconditioner true \
               -pres_mat_mumps_icntl_14 50 -pres_mat_mumps_icntl_4 2 "

const PRES = Dict(
    :amg          => CG * AMG * HMIS * " -pres_pc_hypre_boomeramg_strong_threshold 0.5 ",
    :amg_reuse    => CG * AMG * HMIS * " -pres_pc_hypre_boomeramg_strong_threshold 0.5 -pres_ksp_reuse_preconditioner true ",
    :amg_thr07    => CG * AMG * HMIS * " -pres_pc_hypre_boomeramg_strong_threshold 0.7 ",
    :amg_sweeps2  => CG * AMG * HMIS * " -pres_pc_hypre_boomeramg_strong_threshold 0.5 -pres_pc_hypre_boomeramg_grid_sweeps_all 2 ",
    :amg_pmis_agg => CG * AMG * " -pres_pc_hypre_boomeramg_coarsen_type PMIS -pres_pc_hypre_boomeramg_agg_nl 1 \
                     -pres_pc_hypre_boomeramg_strong_threshold 0.5 ",
    :mumps        => CG * MUMPS,
    :mumps_blr    => CG * MUMPS * " -pres_mat_mumps_icntl_35 1 -pres_mat_mumps_cntl_7 1.e-4 ",
    :gamg_aniso   => CG * " -pres_pc_type gamg -pres_pc_gamg_aggressive_coarsening 0 -pres_pc_gamg_reuse_interpolation true \
                     -pres_mg_levels_pc_type bjacobi -pres_mg_levels_sub_pc_type ilu ",
)

# max_it 500 + error_if_not_converged: a bad variant fails fast instead of
# running 10000 iterations. -options_left lists the unused options at the end.
const TAIL = " -vel_ksp_max_it 500 -vel_ksp_converged_reason -vel_ksp_error_if_not_converged true \
               -pres_ksp_max_it 500 -pres_ksp_converged_reason -pres_ksp_error_if_not_converged true \
               -options_left "

# One half varies while the other stays at the reference. (:asm, :mumps) is
# your current petsc_options_cstm().
const RUNS = [
    # pressure variants, velocity fixed
    (:asm, :mumps), (:asm, :mumps_blr), (:asm, :amg), (:asm, :amg_reuse), (:asm, :amg_thr07),
    (:asm, :amg_sweeps2), (:asm, :amg_pmis_agg), (:asm, :gamg_aniso),
    # velocity variants, pressure fixed
    (:asm_rcm, :mumps), (:asm_ilu1, :mumps), (:asm_ov2, :mumps), (:bjacobi, :mumps),
    (:bcgs, :mumps), (:euclid, :mumps), (:amg5, :mumps),
]

# Warm-up, not reported: compiles the assembly and solve paths so that the
# first variant is not charged for it. PETSc-native, available everywhere.
const WARMUP = " -vel_ksp_type gmres -vel_pc_type bjacobi -vel_ksp_rtol 1.e-6 \
                -pres_ksp_type cg -pres_pc_type gamg -pres_ksp_rtol 1.e-4 "


# ── Progress and errors ────────────────────────────────────────────────────────

# rank 0: a line in OUTDIR/progress.log and in the job log
function note(rank, msg)
    rank == 0 || return nothing
    line = Dates.format(now(), "HH:MM:SS") * "  " * msg
    open(f -> println(f, line), joinpath(OUTDIR, "progress.log"), "a")
    println(stderr, line)
    flush(stderr)
    return nothing
end

# every rank: the error and its backtrace in OUTDIR/error_rank<r>.txt
function record_error(rank, where, e, bt)
    open(joinpath(OUTDIR, "error_rank$rank.txt"), "a") do f
        println(f, Dates.format(now(), "HH:MM:SS"), "  ", where)
        showerror(f, e, bt)
        println(f, "\n")
    end
    return nothing
end

short(e) = first(split(sprint(showerror, e), '\n'))


# ── Run ────────────────────────────────────────────────────────────────────────

function run_variant(rank, distribute, petsc, inflow; steps=STEPS)
    GC.gc()
    reset_peak_memory!()
    note(rank, "  building the case")
    simcase = build_case(petsc, inflow; steps)
    problem = SegregatedVMSSolver.setup_case(simcase, distribute)
    note(rank, "  case set up, solving $steps steps")
    reset_profiling!()
    enable_profiling!()
    try
        solve_case(problem, simcase)
    finally
        disable_profiling!()
    end
    # every timed section of rank 0, at the end of the variant's log
    if rank == 0
        println()
        TimerOutputs.print_timer(stdout, TIMER; allocations=false)
        println()
    end
    return nothing
end

# Nodes and ranks per node, from the groups of ranks that share memory
function placement(comm)
    node = MPI.Comm_split_type(comm, MPI.COMM_TYPE_SHARED, MPI.Comm_rank(comm))
    per_node = MPI.Comm_size(node)
    leader = MPI.Comm_rank(node) == 0 ? 1 : 0
    MPI.free(node)
    return (nodes=MPI.Allreduce(leader, MPI.SUM, comm),
            min_per_node=MPI.Allreduce(per_node, MPI.MIN, comm),
            max_per_node=MPI.Allreduce(per_node, MPI.MAX, comm))
end
const PLACEMENT = Ref((nodes=0, min_per_node=0, max_per_node=0))

# Runs f with the stdout of rank 0 in `file` (Julia and C output alike).
function log_to(f, rank, file)
    rank == 0 || return f()
    open(file, "w") do io
        redirect_stdout(io) do
            try
                f()
            finally
                Libc.flush_cstdio()
            end
        end
    end
end

# (seconds, calls) of a TIMER section by its path; (0.0, 0) if it never ran
function section(path...)
    t = TIMER
    for name in path
        haskey(t.inner_timers, name) || return (0.0, 0)
        t = t.inner_timers[name]
    end
    return (TimerOutputs.time(t) / 1e9, TimerOutputs.ncalls(t))
end

ratio(a, b) = b == 0 ? NaN : a / b

# Times are those of the calling rank (the solves are collective); memory is
# reduced over the ranks. The synthetic eddies are computed only by the ranks
# that own inlet points: their time is also given as the maximum over ranks.
function summarize(comm)
    steps = length(STEP_LOG)
    solves = sum(s -> s.inner_iterations, STEP_LOG; init=0)  # one velocity and one pressure solve per inner iteration
    t_vs, n_vs = section("time step", "inner iterations", "velocity solve")
    t_ps, n_ps = section("time step", "inner iterations", "pressure solve")
    t_vu, n_vu = section("time step", "PETSc numerical setup", "velocity")
    t_pu, n_pu = section("time step", "PETSc numerical setup", "pressure")
    t_first, _ = section("PETSc initial setup")
    t_asm, n_asm = section("time step", "matrix assembly")
    t_rhs = section("time step", "inner iterations", "velocity RHS")[1] +
            section("time step", "inner iterations", "pressure RHS")[1]
    t_upd, _ = section("time step", "inner iterations", "velocity/pressure update")
    t_fe, _ = section("time step", "FE functions update")
    t_sem = section("time step", "FE functions update", "SEM convection")[1] +
            section("time step", "FE functions update", "inflow velocity")[1]
    t_clean, _ = section("time step", "PETSc cleanup")
    peak = peak_process_memory()
    return (
        steps=steps,
        inner_per_step=ratio(solves, steps),
        vel_its=ratio(sum(s -> s.velocity_krylov, STEP_LOG; init=0), solves),
        pres_its=ratio(sum(s -> s.pressure_krylov, STEP_LOG; init=0), solves),
        vel_solve=ratio(t_vs, n_vs),
        pres_solve=ratio(t_ps, n_ps),
        vel_setup=ratio(t_vu, n_vu),
        pres_setup=ratio(t_pu, n_pu),
        first_setup=t_first,
        solver_per_step=ratio(t_vs + t_ps + t_vu + t_pu, steps),
        step=ratio(sum(s -> s.wall_time, STEP_LOG; init=0.0), steps),
        peak_rank=MPI.Allreduce(peak, MPI.MAX, comm) / 2^30,
        peak_total=MPI.Allreduce(peak, MPI.SUM, comm) / 2^30,
        assembly=ratio(t_asm, n_asm),
        rhs=ratio(t_rhs, steps),
        vp_update=ratio(t_upd, steps),
        fe_update=ratio(t_fe, steps),
        sem_rank0=ratio(t_sem, steps),
        sem_max=ratio(MPI.Allreduce(t_sem, MPI.MAX, comm), steps),
        cleanup=ratio(t_clean, steps),
        ranks=MPI.Comm_size(comm),
        nodes=PLACEMENT[].nodes,
    )
end

const HEADER = @sprintf("%-9s %-13s %5s %8s %8s %8s %9s %9s %9s %9s %9s %9s %8s %8s  %s",
    "velocity", "pressure", "steps", "inner/st", "vel its", "pres its", "vel s/sv", "pres s/sv",
    "vel setup", "pres setup", "1st setup", "solver/st", "step s", "GiB/rank", "status")

function report(io, csv, v, p, status, r)
    @printf(io, "%-9s %-13s %5d %8.2f %8.1f %8.1f %9.3f %9.3f %9.3f %9.3f %9.2f %9.3f %8.3f %8.2f  %s\n",
        v, p, r.steps, r.inner_per_step, r.vel_its, r.pres_its, r.vel_solve, r.pres_solve,
        r.vel_setup, r.pres_setup, r.first_setup, r.solver_per_step, r.step, r.peak_rank, status)
    flush(io)
    open(csv, "a") do f
        println(f, join((v, p, replace(status, ',' => ';'), r.steps, r.inner_per_step, r.vel_its, r.pres_its,
            r.vel_solve, r.pres_solve, r.vel_setup, r.pres_setup, r.first_setup, r.solver_per_step,
            r.step, r.peak_rank, r.peak_total, r.assembly, r.rhs, r.vp_update, r.fe_update,
            r.sem_rank0, r.sem_max, r.cleanup, r.ranks, r.nodes), ','))
    end
end

function main(args)
    MPI.Initialized() || MPI.Init()
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    mkpath(joinpath(OUTDIR, "logs"))   # on every rank: mkpath tolerates the others
    note(rank, "started: $(MPI.Comm_size(comm)) ranks, Julia $VERSION, " *
               "arguments: $(isempty(args) ? "none, every run in RUNS" : join(args, ' '))")
    try
        PLACEMENT[] = pl = placement(comm)
        env(name) = get(ENV, name, "unset")
        note(rank, "placement: $(MPI.Comm_size(comm)) ranks on $(pl.nodes) node(s), " *
                   "$(pl.min_per_node)–$(pl.max_per_node) per node; rank 0 on $(MPI.Get_processor_name()) " *
                   "($(Sys.CPU_THREADS) logical CPUs); SLURM_JOB_NODELIST=$(env("SLURM_JOB_NODELIST")), " *
                   "SLURM_CPUS_ON_NODE=$(env("SLURM_CPUS_ON_NODE")); threads per rank: Julia $(Threads.nthreads()), " *
                   "OMP_NUM_THREADS=$(env("OMP_NUM_THREADS")), OPENBLAS_NUM_THREADS=$(env("OPENBLAS_NUM_THREADS"))")
        pl.max_per_node > Sys.CPU_THREADS &&
            note(rank, "WARNING: more ranks than logical CPUs on a node: the timings are not comparable")
        run_all(args, comm, rank)
        note(rank, "done")
    catch e
        record_error(rank, "main", e, catch_backtrace())
        note(rank, "stopped by an error: $(short(e)) (all ranks: error_rank*.txt)")
        rethrow()
    end
end

function run_all(args, comm, rank)
    runs = isempty(args) ? RUNS : [Tuple(Symbol.(split(a, ':'))) for a in args]
    for (v, p) in runs
        haskey(VEL, v) || error("unknown velocity variant $v, known: $(join(sort!(collect(keys(VEL))), ", "))")
        haskey(PRES, p) || error("unknown pressure variant $p, known: $(join(sort!(collect(keys(PRES))), ", "))")
    end
    isfile(mesh_file) || error("no mesh file $mesh_file")
    isfile(snapshot) || error("no snapshot file $snapshot")

    cd(OUTDIR)
    out = stdout
    csv = joinpath(OUTDIR, "summary_" * Dates.format(now(), "yyyymmdd_HHMMSS") * ".csv")
    if rank == 0
        open(csv, "w") do f
            println(f, "velocity,pressure,status,steps,inner_per_step,vel_its_per_solve,pres_its_per_solve," *
                       "vel_solve_s,pres_solve_s,vel_setup_s,pres_setup_s,first_setup_s,solver_s_per_step," *
                       "step_s,peak_rank_GiB,peak_total_GiB,assembly_s_per_update,rhs_s_per_step," *
                       "vp_update_s_per_step,fe_update_s_per_step,sem_s_per_step_rank0,sem_s_per_step_max," *
                       "cleanup_s_per_step,ranks,nodes")
        end
    else
        redirect_stdout(devnull)
    end
    # The solver logs every inner iteration with @info: keep warnings only.
    global_logger(ConsoleLogger(stderr, rank == 0 ? Logging.Warn : Logging.Error))

    # The frozen inflow, read once (every process reads the file).
    note(rank, "reading the snapshot $snapshot")
    inflow = InflowField(snapshot; velocity="uh_avg")

    with_mpi() do distribute
        # with_mpi turns an uncaught error into MPI.Abort: record it first
        try
            note(rank, "$(nranks()) ranks, Re $Re, dt $dt, $STEPS steps per variant, " *
                       "matrix update every $FREQ; warm-up (2 steps)")
            log_to(rank, joinpath("logs", "warmup.log")) do
                try
                    run_variant(rank, distribute, WARMUP, inflow; steps=2)
                catch e
                    record_error(rank, "warm-up", e, catch_backtrace())
                    note(rank, "warm-up failed: $(short(e))")
                    GridapPETSc.Finalize()
                end
            end
            rank == 0 && println(out, HEADER)

            for (i, (v, p)) in enumerate(runs)
                note(rank, "run $i/$(length(runs)): $v:$p")
                status = "ok"
                log_to(rank, joinpath("logs", "$(v)_$(p).log")) do
                    try
                        run_variant(rank, distribute, VEL[v] * PRES[p] * TAIL, inflow)
                    catch e
                        status = "FAILED: " * short(e)
                        record_error(rank, "run $v:$p", e, catch_backtrace())
                        # solve_case left PETSc initialized: close it before the next variant
                        try
                            GridapPETSc.Finalize()
                        catch
                        end
                    end
                end
                r = summarize(comm)
                rank == 0 && report(out, csv, v, p, status, r)
                note(rank, "run $i/$(length(runs)) $v:$p: $status")
            end
        catch e
            record_error(rank, "with_mpi", e, catch_backtrace())
            note(rank, "stopped by an error: $(short(e)) (all ranks: error_rank*.txt)")
            rethrow()
        end
    end
end

main(ARGS)
