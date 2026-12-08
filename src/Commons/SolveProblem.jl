module SolveProblem
using Gridap
using GridapDistributed
using GridapPETSc
using SparseArrays
using PartitionedArrays
using Parameters
using LinearAlgebra
using Gridap.FESpaces

using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Equations: has_reynolds_stress
using SegregatedVMSSolver.SolverOptions
using SegregatedVMSSolver.CreateProblem
using SegregatedVMSSolver.MatrixCreation
using SegregatedVMSSolver.VectorsOperations
using SegregatedVMSSolver.ExportUtility
using SegregatedVMSSolver.Interfaces
using SegregatedVMSSolver.Profiling

export solve_case
export SimulationDiverged

include("Checkpoint.jl")
include("Divergence.jl")


"""
    initialize_solve(simcase, problem) -> (matrices, vectors, (uh_avg, ph_avg), n_start, t_start)

Initial state, matrices and vectors. `n_start` is the last time step already
done and `t_start` its time: 0 and t0, or the step and time of the checkpoint
given by `InitialParameters(checkpoint=...)`.
"""
function initialize_solve(simcase::SimulationCase, problem::FEProblem)
    (; U, P) = problem

    (; t0, dt) = time_params(simcase)
    (; save_sim_dir) = export_params(simcase)
    (; checkpoint) = initial_params(simcase)
    restart = !isempty(checkpoint)

    # Time of the initial state: t0, or the time of the checkpoint.
    t_start = restart ? read_checkpoint_info(checkpoint).tn : t0
    Ut0 = U(t_start)
    Pt0 = P(t_start)
    Ut0_1 = U(t_start + dt)
    Pt0_1 = P(t_start + dt)

    problem.Utn, problem.Ptn, problem.Utn1, problem.Ptn1 = Ut0, Pt0, Ut0_1, Pt0_1

    if restart
        # The state is read from the checkpoint once the vectors exist; the
        # first time step assembles the matrices from it.
        uh0 = FEFunction(Ut0, zero_free_values(Ut0))
        ph0 = FEFunction(Pt0, zero_free_values(Pt0))
    else
        uh0, ph0 = create_initial_conditions(simcase, problem)
        @info "Initial Conditions Created"
    end
    record_memory!("initial conditions")

    matrices = initialize_matrices(uh0, problem, simcase)
    vectors = initialize_vectors(matrices, uh0, ph0; reynolds_stress=has_reynolds_stress(simcase))
    record_memory!("vectors")

    initialize_export_nodes(problem, simcase; restart_time=restart ? t_start : nothing)
    initialize_profiles(problem, simcase; restart_time=restart ? t_start : nothing)
    mkpath(save_sim_dir)
    record_memory!("export nodes")

    uh_avg = FEFunction(Ut0, vectors.um)
    set_zeros!(uh_avg.fields)
    ph_avg = FEFunction(Pt0, vectors.pm)
    set_zeros!(ph_avg.fields)

    n_start = restart ? first(read_checkpoint!(checkpoint, problem, simcase, vectors, (uh_avg, ph_avg))) : 0

    return matrices, vectors, (uh_avg, ph_avg), n_start, t_start
end


"""
    velocity_space_at(U, t, simcase, parts)

The velocity space `U(t)`. With synthetic eddies at the inlet, it convects
the eddies to `t` before evaluating the Dirichlet values, and logs the time
to convect them, the time spent computing their fluctuation, and the time of
the whole evaluation of the Dirichlet values. These are the numbers of the
slowest part (MPI rank), with its inlet points and those within reach of the
eddies (see `SEMCounters`). Collective.
"""
function velocity_space_at(U, t, simcase::SimulationCase, parts)
    tp = turbulence_params(simcase)
    tp.TurbulenceInlet || return U(t)
    (; u_in_mag) = physical_params(simcase)

    tp.counters = SEMCounters()
    start = time_ns()
    n_reentered = @timeit TIMER "SEM convection" convect_inflow_eddies!(tp, t, u_in_mag)
    convect_ns = time_ns() - start
    start = time_ns()
    Ut = @timeit TIMER "inflow velocity" U(t)
    dirichlet_ns = time_ns() - start

    (; inlet_points, reached_points, fluct_ns) = tp.counters
    stats = Float64[convect_ns, fluct_ns, dirichlet_ns, inlet_points, reached_points]
    map_main(gather(map(_ -> stats, parts))) do rank_stats
        r = argmax(k -> rank_stats[k][3], eachindex(rank_stats))
        convect, fluct, dirichlet, inlet, reached = rank_stats[r]
        ms(ns) = round(ns / 1e6; sigdigits=3)
        per_point = reached > 0 ? ", $(round(fluct / reached / 1e3; sigdigits=3)) µs each" : ""
        on_rank = length(rank_stats) > 1 ? " (part $r of $(length(rank_stats)), the slowest)" : ""
        @info "SEM inflow at t = $(round(t; sigdigits=10)): eddies convected in $(ms(convect)) ms " *
              "($n_reentered of $(length(tp.Eddies)) re-entered the box); " *
              "fluctuations in $(ms(fluct)) ms at $(Int(reached)) of $(Int(inlet)) inlet points$per_point; " *
              "Dirichlet values in $(ms(dirichlet)) ms$on_rank"
    end
    return Ut
end


"""
Number of time steps, from the first one, without the second VMS term: the
term starts at step 5, as the Taylor extrapolation at the earliest
(`Number_Skip_Expansion > 4`). Before, Rm is the residual of the initial
condition, or of the first steps of the transient from it.
"""
const VMS2_SKIP_STEPS = 4

"""
    solve_case(problem::FEProblem, simcase::SimulationCase)

It solves iteratively the velocity and pressure system using the LS-VMS
segregated scheme described in equations (27) and (30) of the paper.
It returns the `SegregatedMatrices` and `SegregatedVectors` at the final time.
"""
function solve_case(problem::FEProblem, simcase::SimulationCase)
    (; U, P) = problem

    (; t0, dt, tF) = time_params(simcase)
    (; petsc_options, matrix_freq_update, M,
    a_err_threshold, θ, Number_Skip_Expansion, petsc_gc_interval, max_diverging_steps) = solver_params(simcase)

    (; checkpoint_interval, checkpoint_dir) = export_params(simcase)
    check_checkpoint_interval(checkpoint_interval, matrix_freq_update)

    time_step = collect(t0+dt:dt:tF)

    @timeit TIMER "initialize" begin
        matrices, vectors, (uh_avg, ph_avg), n_start, t_start = initialize_solve(simcase, problem)
    end
    (; Utn, Utn1, Ptn, Ptn1) = problem
    # The velocity space one step before Utn, for the time derivative in the
    # second VMS term.
    Utn_prev = n_start > 0 ? U(t_start - dt) : Utn
    if n_start > 0
        n_start <= length(time_step) && abs(time_step[n_start] - t_start) <= 1e-9 * dt ||
            error("the checkpoint is at step $n_start, t = $t_start, which is not a step of this run: use the same t0 and dt, and tF > $t_start")
    end

    GridapPETSc.with(args=split(petsc_options)) do
        any(kw -> occursin(kw, petsc_options), ["cuda", "aijcusparse"]) && run(`nvidia-smi`)

        M_ = matrices
        V_ = vectors

        @timeit TIMER "PETSc initial setup" begin
            ns1 = create_PETSc_setup(M_.ML, vel_kspsetup)
            ns2 = create_PETSc_setup(M_.S, pres_kspsetup)
            pressure_up_to_a_constant(problem.Q) && set_constant_null_space!(ns2)
        end
        record_memory!("PETSc initial setup")

        n_updates = 0
        divergence = DivergenceMonitor(max_diverging_steps)
        # Buffer of the extrapolated velocity ũ, see update_ũ!.
        ũ_buffer = pazeros(V_.um)

        # Advection velocity of the first step. After a checkpoint it is the
        # one computed at the end of the checkpoint step (see below).
        uh_tn_updt = if n_start == 0
            FEFunction(Utn, V_.um)
        elseif n_start > Number_Skip_Expansion
            FEFunction(Utn1, update_ũ!(ũ_buffer, V_.ũ_vector))
        else
            FEFunction(Utn1, V_.um)
        end
        for ntime in (n_start + 1):length(time_step)
            tn = time_step[ntime]
            step_start = time_ns()
            matrix_update = mod(ntime, matrix_freq_update) == 0

            @timeit TIMER "time step" begin
                @info "outer iteration $ntime, t = $tn"

                if matrix_update
                    n_updates += 1
                    @info "updating matrices, vectors and PETSc setup"
                    @timeit TIMER "matrix assembly" @time update_all_matrices_vectors!(matrices, uh_tn_updt, problem, simcase)
                    n_updates <= 2 && record_memory!("update $n_updates: matrix assembly")
                    @timeit TIMER "PETSc numerical setup" @time begin
                        @timeit TIMER "velocity" numerical_setup!(ns1, M_.ML)
                        @timeit TIMER "pressure" numerical_setup!(ns2, M_.S)
                    end
                    n_updates <= 2 && record_memory!("update $n_updates: PETSc setup")
                end

                # Second VMS term, explicit: from the state at the end of the
                # previous step, uⁿ = um and pⁿ = pm, and uⁿ⁻¹ = ũ_vector[2].
                if V_.f_vms2 !== nothing && ntime > VMS2_SKIP_STEPS
                    @timeit TIMER "VMS2 vector" update_vms2_vector!(V_.f_vms2,
                        FEFunction(Utn, V_.um), FEFunction(Utn_prev, V_.ũ_vector[2]), FEFunction(Ptn, V_.pm),
                        problem, simcase)
                end

                time_solve = @elapsed @timeit TIMER "inner iterations" begin
                    fill!(V_.am, 0.0)
                    fill!(V_.sum_pm, 0.0)

                    m = 0
                    norm_Δa0 = 10.0
                    norm_Δp0 = 10.0
                    err_norm_Δa0 = 1.0
                    err_norm_Δp0 = 1.0

                    while (m <= M) && (err_norm_Δa0 < a_err_threshold)
                        fill!(V_.Δpm1, 0.0)
                        fill!(V_.Δa_star, 0.0)

                        solve_velocity!(ns1, M_, V_, dt, θ)
                        check_linear_solve(ns1, "velocity", ntime, tn)
                        solve_pressure!(ns2, M_, V_, dt)
                        check_linear_solve(ns2, "pressure", ntime, tn)

                        @timeit TIMER "velocity/pressure update" begin
                            Δpm1 = GridapDistributed.change_ghost(V_.Δpm1, M_.Aup)

                            # Δa = Δa* - θ * inv_ML * (Aup * Δpm1), where inv_ML, the
                            # inverse lumped mass (see hrz_lumped_mass), approximates ML⁻¹
                            mul!(V_.Δa, M_.Aup, Δpm1)
                            Δa_cg = GridapDistributed.change_ghost(V_.Δa, M_.ML)
                            map(own_values(Δa_cg), own_values(V_.Δa_star), own_values(M_.inv_ML)) do da, da_star, iml
                                @. da = da_star - θ * iml * da
                            end
                            # update velocity
                            map(own_values(V_.um), own_values(Δa_cg)) do u, da
                                @. u = u + dt * da
                            end

                            # update pressure
                            V_.pm .+= Δpm1

                            norm_Δa = pvnorm(Δa_cg)
                            norm_Δp = pvnorm(Δpm1)
                            check_finite_corrections(norm_Δa, norm_Δp, ntime, tn)

                            if m == 0
                                copy!(V_.sum_pm, Δpm1)

                                map(own_values(V_.am), own_values(Δa_cg)) do a, da
                                    @. a = da
                                end

                                norm_Δa0 = norm_Δa
                                norm_Δp0 = norm_Δp
                            else
                                V_.sum_pm .+= Δpm1
                                map(own_values(V_.am), own_values(Δa_cg)) do a, da
                                    @. a = a + da
                                end
                            end

                            err_norm_Δa0 = norm_Δa0 / norm_Δa
                            err_norm_Δp0 = norm_Δp0 / norm_Δp
                        end

                        evaluate_convergence(err_norm_Δa0, "velocity")
                        evaluate_convergence(err_norm_Δp0, "pressure")

                        m += 1
                    end
                    end_of_step!(divergence, err_norm_Δa0, err_norm_Δp0, ntime, tn)
                end

                @info "solution time at t = $tn : $time_solve s"
                @timeit TIMER "PETSc cleanup" begin
                    if petsc_gc_interval > 0 && mod(ntime, petsc_gc_interval) == 0
                        @time GridapPETSc.GridapPETSc.gridap_petsc_gc()
                    else
                        destroy_petsc_objects()
                    end
                end

                @timeit TIMER "FE functions update" begin
                    update_ũ_vector!(V_.ũ_vector, V_.um)

                    Utn_prev = Utn
                    Utn = Utn1
                    Utn1 = velocity_space_at(U, tn + dt, simcase, problem.parts)
                    Ptn = Ptn1
                    Ptn1 = P(tn + dt)
                    problem.Ptn1 = Ptn1
                    problem.Utn1 = Utn1

                    uh_tn_updt = FEFunction(Utn1, V_.um)
                    if ntime > Number_Skip_Expansion
                        uh_tn_updt = FEFunction(Utn1, update_ũ!(ũ_buffer, V_.ũ_vector))
                    end

                    uh_tn = FEFunction(Utn, V_.um)
                    ph_tn = FEFunction(Ptn, V_.pm)
                end

                @timeit TIMER "output" begin
                    uh_avg = update_time_average(uh_tn, uh_avg, Utn, tn, ntime, time_step, simcase.simulationp.timep)
                    ph_avg = update_time_average(ph_tn, ph_avg, Ptn, tn, ntime, time_step, simcase.simulationp.timep)

                    writesolution(problem, simcase, ntime, tn, (uh_tn, ph_tn), (uh_avg, ph_avg))
                    export_fields(problem, simcase, tn, uh_tn, ph_tn)
                    export_profiles(problem, ntime, tn, uh_tn, ph_tn)
                end

                if checkpoint_step(ntime, checkpoint_interval)
                    @timeit TIMER "checkpoint" write_checkpoint(checkpoint_dir, problem, simcase, V_, (uh_avg, ph_avg), ntime, tn)
                end
            end

            profiling_enabled() && record_time_step!(ntime, tn, (time_ns() - step_start) / 1e9, matrix_update, m,
                GridapPETSc._NREFS[])
        end
        record_memory!("end of time loop")

        return matrices, vectors
    end
end


# ---------------------------------------------------------------------------
# RHS assembly for the velocity sub-problem, paper equation (27):
#
#   (Tvu + θ Δt Avu) Δa* =  −Auu·uᵐ − Aup·pᵐ − ML·aᵐ
#                          + Δt·Auu·aᵐ + (1−θ)·Aup·Σ Δp_i   + Vec_Au
#                          + f_vms2
#
# where ML = Tvu + θ Δt Avu. Vec_Au carries the Dirichlet contribution that
# Gridap returns as the RHS of the corresponding AffineFEOperator. f_vms2 is
# the second VMS term, explicit (see vms2_rhs), when it is enabled: it has
# test functions v only, so it enters the pressure system through Δa* alone.
#
# The previous implementation built this expression with five matrix-vector
# products composed via `*`, each of which allocates a fresh PVector and
# triggers a halo exchange. Using the 5-argument `mul!(C, A, B, α, β)`,
# which computes  C .= α·A·B + β·C  in place, we accumulate the result
# directly into the pre-allocated buffer `b1` with zero extra allocations.
#
# Auu and ML share their column partition (trial space Utn1), so a single
# `change_ghost` per operand suffices.
# ---------------------------------------------------------------------------

function _assemble_velocity_rhs!(b1, M_, um, pm, am, sum_pm, dt::Float64, θ::Float64, f_vms2=nothing)
    um = GridapDistributed.change_ghost(um, M_.Auu)   # cols: Utn1
    pm = GridapDistributed.change_ghost(pm, M_.Aup)   # cols: Ptn1
    am = GridapDistributed.change_ghost(am, M_.ML)    # cols: Utn1
    sum_pm = GridapDistributed.change_ghost(sum_pm, M_.Aup)   # cols: Ptn1

    copy!(b1, M_.Vec_Au)                              # b1  =  Vec_Au
    mul!(b1, M_.Auu, um, -1.0, 1.0)            # b1 += -Auu·um
    mul!(b1, M_.Aup, pm, -1.0, 1.0)            # b1 += -Aup·pm
    mul!(b1, M_.ML, am, -1.0, 1.0)            # b1 += -ML·am
    mul!(b1, M_.Auu, am, dt, 1.0)            # b1 +=  dt·Auu·am
    mul!(b1, M_.Aup, sum_pm, 1 - θ, 1.0)            # b1 += (1-θ)·Aup·Σ Δp
    add_own_values!(b1, f_vms2)                       # b1 +=  f_vms2
    return b1
end

# f_vms2 has the layout of b1 (both are allocated from Vec_Au).
add_own_values!(b1, ::Nothing) = b1
function add_own_values!(b1::PVector, f::PVector)
    map(own_values(b1), own_values(f)) do b, f
        b .+= f
    end
    return b1
end

function solve_velocity!(ns1, M_::SegregatedMatrices, V_::SegregatedVectors, dt::Float64, θ::Float64)
    @timeit TIMER "velocity RHS" _assemble_velocity_rhs!(V_.b1, M_, V_.um, V_.pm, V_.am, V_.sum_pm, dt, θ, V_.f_vms2)
    @info "solving velocity"
    x = @timeit TIMER "velocity solve" @time solve!(V_.Δa_star, ns1, V_.b1)
    profiling_enabled() && record_krylov_iterations!(:velocity, krylov_iterations(ns1))
    return x
end


# ---------------------------------------------------------------------------
# RHS assembly for the pressure sub-problem, paper equation (30):
#
#   ((Tqu + Δt·Aqu)(M̃L)⁻¹ θ Avp − Aqp) Δp^{m+1}
#       = Tqu·Δa* + Aqu·(uᵐ + Δt·Δa*) + Aqp·pᵐ + Tqu·aᵐ
#
# The sign on Vec_Ap is flipped because the continuity equation uses the
# opposite sign convention from the momentum equation (the original code
# had a comment to that effect).
# ---------------------------------------------------------------------------

function _assemble_pressure_rhs!(b2, M_, um, pm, am, Δa_star, dt::Float64)
    um = GridapDistributed.change_ghost(um, M_.Apu)
    pm = GridapDistributed.change_ghost(pm, M_.App)
    am = GridapDistributed.change_ghost(am, M_.Tpu)
    Δa_star = GridapDistributed.change_ghost(Δa_star, M_.Tpu)

    # b2 starts as −Vec_Ap (continuity sign convention).
    copy!(b2, M_.Vec_Ap)
    rmul!(b2, -1.0)

    mul!(b2, M_.Tpu, Δa_star, 1.0, 1.0)               # b2 += Tpu·Δa*
    mul!(b2, M_.Apu, um, 1.0, 1.0)               # b2 += Apu·um
    mul!(b2, M_.Apu, Δa_star, dt, 1.0)               # b2 += dt·Apu·Δa*
    mul!(b2, M_.App, pm, 1.0, 1.0)               # b2 += App·pm
    mul!(b2, M_.Tpu, am, 1.0, 1.0)               # b2 += Tpu·am
    return b2
end


function solve_pressure!(ns2, M_::SegregatedMatrices, V_::SegregatedVectors, dt::Float64)
    @timeit TIMER "pressure RHS" _assemble_pressure_rhs!(V_.b2, M_, V_.um, V_.pm, V_.am, V_.Δa_star, dt)
    @info "solving pressure"
    x = @timeit TIMER "pressure solve" @time solve!(V_.Δpm1, ns2, V_.b2)
    profiling_enabled() && record_krylov_iterations!(:pressure, krylov_iterations(ns2))
    return x
end


end # module
