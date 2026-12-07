"""
    create_initial_conditions(simcase::SimulationCase)

It creates the initial conditions for velocity and pressure. If `restart` is `true`, the velocity and the pressure come from the restart file, by `restart_method` of `InitialParameters` (see [`RestartData`](@ref)).
"""
function create_initial_conditions(simcase::VelocityBoundaryCase, problem::FEProblem)
    (; Utn, Ptn) = problem ## initial fields

    (; restart, u0, restartfile, restart_velocity, restart_pressure, restart_method) = initial_params(simcase)
    D = space_dim(simcase)

    Ut0 = Utn
    Pt0 = Ptn

    if restart
        data = RestartData(restartfile, D; velocity=restart_velocity, pressure=restart_pressure, method=restart_method)
        @info "Initial condition from the restart file: $data"
        uh0 = interpolate(restart_uh_field(data, D), Ut0)
        ph0 = interpolate(restart_ph_field(data), Pt0)
        restart_method === :linear && @info "Restart, $(restart_summary(data))"
    else
        uh0 = interpolate(VectorValue(u0[1:D]...), Ut0)
        ph0 = interpolate(0.0, Pt0)
    end

    
    print_initial_conditions((uh0,ph0,uh0,uh0,ph0), simcase,problem)

    return uh0,ph0
end


#TaylorGreenCase Natural and Periodic
function create_initial_conditions(simcase::TaylorGreen,problem::FEProblem)
    (; U,P) = problem
    @unpack a_solution = simcase.bc_type
    (; t0) = time_params(simcase)

    uh0 = interpolate(a_solution[:velocity](t0), U(t0))
    ph0 = interpolate(a_solution[:pressure](t0), P(t0))
    print_initial_conditions((uh0,ph0), simcase,problem)
    return uh0,ph0
end



function print_initial_conditions(fields, simcase::SimulationCase,problem::FEProblem)
    if simcase.simulationp.exportp.printinitial
      case = typeof(simcase)
      (; Ω) = problem
      order = fe_order(simcase)
      dir = "Initial_Conditions"
      mkpath(dir)
      save_path = joinpath("Initial_Conditions","InitialCondition_$(case)_.vtu")
      
      
      writesolution(simcase, problem, order, save_path,0.0, fields,fields)
    end
end
