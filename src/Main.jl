using MPI
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.CreateProblem
using SegregatedVMSSolver.SolveProblem
using SegregatedVMSSolver.InputChecks
using SegregatedVMSSolver.Profiling: record_memory!
using PartitionedArrays, Gridap, GridapDistributed

function solve(simcase::SimulationCase,backend::Function)
    backend() do distribute
        if backend == with_mpi
            comm = MPI.COMM_WORLD
            #To avoid multiple printing of the same line in parallel
            if MPI.Comm_rank(comm) != 0
              redirect_stderr(devnull)
              redirect_stdout(devnull)
            end
            check_inputs(simcase, comm)
        else
            check_inputs(simcase)
        end

        printstructure(simcase)
        problem = setup_case(simcase,distribute)
        solve_case(problem,simcase)
    end

return true

end


"""
    setup_case(simcase::SimulationCase, distribute) -> FEProblem

Build the discrete problem of `simcase`: parts, model, FE spaces,
triangulation and measure.
"""
function setup_case(simcase::SimulationCase,distribute)
    (; rank_partition) = mesh_params(simcase)
    order = fe_order(simcase)

    parts  = distribute(LinearIndices((prod(rank_partition),)))

    model = create_model(parts, simcase)
    @info "model read completed"
    record_memory!("model")

    boundary_conditions = create_boundary_conditions(simcase)
    @info "boundary conditions created"

    V, U, P, Q = creation_fe_spaces(simcase, model, boundary_conditions)

    @info "FE Spaces Created"
    record_memory!("FE spaces")

    degree = 2*order
    Ω = Triangulation(model)
    dΩ = Measure(Ω, degree)

    return FEProblem(parts, model, U, V, P, Q, Ω, dΩ, degree)
end



