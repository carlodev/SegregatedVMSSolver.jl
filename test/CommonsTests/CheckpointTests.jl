module CheckpointTests

using Test
using Gridap
using PartitionedArrays
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.SolveProblem: solve_case

# A small TGV 2D case, with the Taylor extrapolation from step 3 and a time
# average over steps 2 to the end.
function tgv_case(nsteps; checkpoint_interval=0, checkpoint="", dir)
    dt = 0.01
    timep = TimeParameters(t0=0.0, dt=dt, tF=nsteps * dt, time_window=(dt, min(8, nsteps) * dt))
    physicalp = PhysicalParameters(Re=1000, c=1.0)
    solverp = SolverParameters(M=5, matrix_freq_update=2, Number_Skip_Expansion=2)
    exportp = ExportParameters(printmodel=false, printinitial=false, benchmark=true,
        checkpoint_interval=checkpoint_interval, checkpoint_dir=joinpath(dir, "Checkpoint"))
    meshp = MeshParameters((2, 2), 2; N=8, L=0.5)
    simparams = SimulationParameters(timep, physicalp, solverp, exportp, InitialParameters(checkpoint=checkpoint))
    bc = Periodic(meshp, physicalp)
    return TaylorGreen(bc, meshp, simparams, StabilizedProblem(VMS(1)))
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
    mktempdir() do dir
        cd(dir) do
            straight = run_case(distribute, tgv_case(8; dir))

            # 4 steps with a checkpoint every 4: written at the end of step 3.
            run_case(distribute, tgv_case(4; checkpoint_interval=4, dir))
            info = SegregatedVMSSolver.SolveProblem.read_checkpoint_info(joinpath(dir, "Checkpoint"))
            @test info.ntime == 3
            @test info.tn ≈ 0.03

            # Restart from step 3 to step 8: the same state as the straight run.
            restarted = run_case(distribute, tgv_case(8; checkpoint=joinpath(dir, "Checkpoint"), dir))
            @test all(reduce(&, map(==, a, b); init=true) for (a, b) in zip(restarted, straight))

            # The checkpoint interval must be a multiple of matrix_freq_update.
            @test_throws ArgumentError run_case(distribute, tgv_case(4; checkpoint_interval=3, dir))
        end
    end
end

end
