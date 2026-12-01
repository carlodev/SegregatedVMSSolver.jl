module CheckpointTests

using Test
using Gridap
using PartitionedArrays
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolveProblem: solve_case

# A small TGV 2D case, with the Taylor extrapolation from step 6, the second
# VMS term from step 5 with `reynolds_stress`, and a time average over steps
# 2 to 8.
function tgv_case(nsteps; checkpoint_interval=0, checkpoint="", dir, reynolds_stress=false)
    dt = 0.01
    timep = TimeParameters(t0=0.0, dt=dt, tF=nsteps * dt, time_window=(dt, min(8, nsteps) * dt))
    physicalp = PhysicalParameters(Re=1000, c=1.0)
    solverp = SolverParameters(M=5, matrix_freq_update=2, Number_Skip_Expansion=5)
    exportp = ExportParameters(printmodel=false, printinitial=false, benchmark=true,
        checkpoint_interval=checkpoint_interval, checkpoint_dir=joinpath(dir, "Checkpoint"))
    meshp = MeshParameters((2, 2), 2; N=8, L=0.5)
    simparams = SimulationParameters(timep, physicalp, solverp, exportp, InitialParameters(checkpoint=checkpoint))
    bc = Periodic(meshp, physicalp)
    return TaylorGreen(bc, meshp, simparams, StabilizedProblem(VMS(1; reynolds_stress)))
end

# The own values: the ghost entries of the velocity history are never read
# (update_ũ! uses the own values, FEFunction makes the ghosts consistent).
state(vectors) = map(v -> map(copy, own_values(v)), (vectors.um, vectors.pm, vectors.ũ_vector...))

function run_case(distribute, simcase)
    problem = SegregatedVMSSolver.setup_case(simcase, distribute)
    _, vectors = solve_case(problem, simcase)
    return state(vectors)
end

function main(distribute)
    @testset "Checkpoint, reynolds_stress = $reynolds_stress" for reynolds_stress in (false, true)
        mktempdir() do dir
            cd(dir) do
                straight = run_case(distribute, tgv_case(10; dir, reynolds_stress))

                # 8 steps with a checkpoint every 8: written at the end of step
                # 7, after the start of the extrapolation and of the second VMS
                # term.
                run_case(distribute, tgv_case(8; checkpoint_interval=8, dir, reynolds_stress))
                info = SegregatedVMSSolver.SolveProblem.read_checkpoint_info(joinpath(dir, "Checkpoint"))
                @test info.ntime == 7
                @test info.tn ≈ 0.07

                # Restart from step 7 to step 10: the same state as the straight run.
                restarted = run_case(distribute, tgv_case(10; checkpoint=joinpath(dir, "Checkpoint"), dir, reynolds_stress))
                @test all(reduce(&, map(==, a, b); init=true) for (a, b) in zip(restarted, straight))

                # The checkpoint interval must be a multiple of matrix_freq_update.
                @test_throws ArgumentError run_case(distribute, tgv_case(4; checkpoint_interval=3, dir))
            end
        end
    end
end

end
