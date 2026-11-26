module InitialConditionsTests

using Test
using SegregatedVMSSolver
using Gridap
using GridapDistributed
using PartitionedArrays

using SegregatedVMSSolver.CreateProblem
using SegregatedVMSSolver.ParametersDef



include(joinpath("..","..","case_test.jl")) 



function test_initialconditions(rank_partition, distribute, D)
    parts  = distribute(LinearIndices((prod(rank_partition),)))
    
    TestCase,mesh_file = first(iterate_test_cases(D))

    simcase = create_simulation_test(TestCase, D; meshfile = mesh_file)
    order = fe_order(simcase)

        model = create_model(parts, simcase)
    
        boundary_conditions = create_boundary_conditions(simcase) 
    
        V, U, P, Q = creation_fe_spaces(simcase, model, boundary_conditions)

        degree = 4*order
        Ω = Triangulation(model)
        dΩ = Measure(Ω, degree)
    
        
        params = FEProblem(parts, model, U, V, P, Q, Ω, dΩ, degree)
        
        Ut0 = U(0)
        Pt0 = P(0)
      
        params.Utn, params.Ptn = Ut0, Pt0

        uh0,ph0 = create_initial_conditions(simcase,params)

        return true

end



function main(distribute)
        D = 2
        rank_partition = (2, 2)

        @test test_initialconditions(rank_partition, distribute, D)
end





end