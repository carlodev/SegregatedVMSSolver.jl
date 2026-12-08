module DivergenceTests

using Test
using Gridap, GridapDistributed, PartitionedArrays
using Gridap.Algebra: solve!
import SegregatedVMSSolver
using SegregatedVMSSolver.SolveProblem: SimulationDiverged, DivergenceMonitor, end_of_step!,
    check_finite_corrections, check_linear_solve, solve_case
using SegregatedVMSSolver.SolverOptions: create_PETSc_setup, vel_kspsetup, ksp_converged_reason
using SegregatedVMSSolver.ParametersDef

const GP = SegregatedVMSSolver.SolverOptions.GridapPETSc

function test_monitor()
    # Default: up to 3 consecutive diverging steps, the 4th stops the run.
    mon = DivergenceMonitor(3)
    @test_logs (:warn, r"time step 1.*diverged \(velocity:.*1 of at most 3") end_of_step!(mon, 0.5, 2.0, 1, 0.1)
    @test_logs (:warn, r"\(pressure:") end_of_step!(mon, 300.0, 0.9, 2, 0.2)
    @test_logs (:warn, r"\(velocity and pressure:") end_of_step!(mon, 0.5, 0.5, 3, 0.3)
    @test mon.count == 3
    # A step that converges resets the count, without a warning.
    @test_logs end_of_step!(mon, 300.0, 2.0, 4, 0.4)
    @test mon.count == 0
    # A step with ratio 1 (one inner iteration) or NaN (zero corrections)
    # does not diverge.
    @test_logs end_of_step!(mon, 1.0, NaN, 5, 0.5)
    @test mon.count == 0
    for n in 6:8
        @test_logs (:warn,) end_of_step!(mon, 0.5, 2.0, n, n / 10)
    end
    err = try
        end_of_step!(mon, 0.5, 2.0, 9, 0.9)
        nothing
    catch e
        e
    end
    @test err isa SimulationDiverged
    @test occursin("time step 9", sprint(showerror, err))
    @test occursin("4 consecutive", sprint(showerror, err))

    # max_diverging_steps = 0: the first diverging step stops the run.
    @test_throws SimulationDiverged end_of_step!(DivergenceMonitor(0), 2.0, 0.5, 1, 0.1)
    @test_throws AssertionError SolverParameters(max_diverging_steps=-1)
    @test SolverParameters().max_diverging_steps == 3
end

function test_finite_corrections()
    @test check_finite_corrections(1.0, 0.0, 1, 0.1) === nothing
    @test_throws SimulationDiverged check_finite_corrections(NaN, 1.0, 1, 0.1)
    @test_throws SimulationDiverged check_finite_corrections(1.0, Inf, 1, 0.1)
    msg = try
        check_finite_corrections(NaN, -Inf, 7, 0.7)
    catch e
        sprint(showerror, e)
    end
    @test occursin("velocity and pressure correction is not finite", msg)
    @test occursin("time step 7", msg)
end

function test_ksp_reasons()
    for reason in (-9, -11)   # DIVERGED_NANORINF, DIVERGED_PC_FAILED
        @test_throws SimulationDiverged check_linear_solve(reason, "velocity", 1, 0.1)
    end
    # Converged, DIVERGED_ITS, DIVERGED_INDEFINITE_PC: the run goes on.
    for reason in (2, 3, -3, -8)
        @test check_linear_solve(reason, "pressure", 1, 0.1) === nothing
    end
    msg = try
        check_linear_solve(-9, "pressure", 3, 0.3)
    catch e
        sprint(showerror, e)
    end
    @test occursin("pressure solve stopped with DIVERGED_NANORINF at time step 3", msg)
end

# A distributed FE matrix: Q1 Laplacian plus mass, 2D, on 4 parts.
function fe_matrix(distribute)
    parts = distribute(LinearIndices((4,)))
    model = CartesianDiscreteModel(parts, (2, 2), (0, 1, 0, 1), (6, 6))
    V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1))
    dΩ = Measure(Triangulation(model), 2)
    return assemble_matrix((u, v) -> ∫(∇(u) ⋅ ∇(v) + u * v)dΩ, TrialFESpace(V), V)
end

# A PETSc solve: converged with a finite right-hand side, DIVERGED_NANORINF
# with a NaN on one part only.
function test_petsc_reason(distribute)
    GP.with(args=String[]) do
        A = fe_matrix(distribute)
        ns = create_PETSc_setup(A, vel_kspsetup)
        b = pones(partition(axes(A, 1)))
        x = pzeros(partition(axes(A, 2)))

        solve!(x, ns, b)
        @test ksp_converged_reason(ns) > 0
        @test check_linear_solve(ns, "velocity", 1, 0.1) === nothing

        map(own_values(b), linear_indices(own_values(b))) do v, part
            part == 1 && (v[1] = NaN)
        end
        fill!(x, 0.0)
        solve!(x, ns, b)
        @test ksp_converged_reason(ns) == -9
        @test_throws SimulationDiverged check_linear_solve(ns, "velocity", 2, 0.2)
    end
end

# A whole run whose solution is NaN (ν = NaN): it stops at the first step
# instead of going on as if the inner iterations had converged.
function test_nan_run(distribute)
    timep = TimeParameters(t0=0.0, dt=0.01, tF=0.05)
    physicalp = PhysicalParameters(Re=1000, c=1.0, ν=NaN)
    solverp = SolverParameters(M=2)
    exportp = ExportParameters(printmodel=false, printinitial=false, benchmark=true)
    meshp = MeshParameters((2, 2), 2; N=8, L=0.5)
    simparams = SimulationParameters(timep, physicalp, solverp, exportp)
    simcase = TaylorGreen(Periodic(meshp, physicalp), meshp, simparams, StabilizedProblem(VMS(1)))
    mktempdir() do dir
        cd(dir) do
            problem = SegregatedVMSSolver.setup_case(simcase, distribute)
            err = try
                solve_case(problem, simcase)
                nothing
            catch e
                e
            end
            @test err isa SimulationDiverged
            err isa SimulationDiverged && @test occursin("time step 1,", sprint(showerror, err))
        end
    end
    # solve_case threw inside GridapPETSc.with, which left PETSc initialized.
    GP.Finalize()
end

function main(distribute)
    @testset "divergence stop" begin
        test_monitor()
        test_finite_corrections()
        test_ksp_reasons()
        test_petsc_reason(distribute)
        test_nan_run(distribute)
    end
end

end
