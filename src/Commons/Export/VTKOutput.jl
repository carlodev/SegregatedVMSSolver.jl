# Output of the fields in Paraview format (.vtu/.pvtu).

"""
    print_on_request(log_dir::String)

If in the directory `log_dir` exists and there is the `PrintSim.txt` file return true. If true is printing simulations results in Paraview format (.vtu and .pvtu). 
"""
function print_on_request(log_dir::String)
    flag = false
    current_dir = readdir()
    log_idx = findfirst(x -> x == log_dir, current_dir)

    if !isnothing(log_idx)
        log_dir = readdir(current_dir[log_idx])
        print_idx = findfirst(x -> x == "PrintSim.txt", log_dir)
        if !isnothing(print_idx)
            flag = true
        end
    end

    return flag
end

"""
    print_on_request(log_dir::String, parts)

`print_on_request(log_dir)` evaluated on the main part only and broadcast to
all parts: one directory listing per step instead of one per rank, and every
rank takes the same decision before the collective VTU output.
"""
function print_on_request(log_dir::String, parts)
    flag = map_main(_ -> print_on_request(log_dir), parts; otherwise=_ -> false)
    return PartitionedArrays.getany(emit(flag))
end


function writesolution(problem::FEProblem, simcase::SimulationCase, ntime::Int64, tn::Float64, fields::Tuple, avg_fields::Tuple)
    @unpack benchmark, log_dir, vtu_interval = simcase.simulationp.exportp
    nsub = simcase.sprob.method.order

    if !benchmark
        on_interval = vtu_interval > 0 && mod(ntime, vtu_interval) == 0
        if on_interval || print_on_request(log_dir, problem.parts)
            save_sim_dir = simcase.simulationp.exportp.save_sim_dir
            case = typeof(simcase)
            save_path = joinpath(save_sim_dir, "$(case)_$(tn)_.vtu")
        
            writesolution(simcase, problem, nsub, save_path, tn, fields,avg_fields)
        end
        compute_enstrophy_ek(simcase, problem,fields,tn)

    end
    compute_error(simcase, problem,   tn, fields)

end


function writesolution(simcase, problem::FEProblem, nsub::Int64, save_path::String, tn::Float64, fields::Tuple, avg_fields::Tuple)
    uh, ph = fields
    uh_avg, ph_avg =avg_fields
    fields_names = simcase.simulationp.exportp.vtu_export
    (; Ω) = problem

    ALLOWED_EXPORTS = ["uh", "ph", "uh_avg", "ph_avg"]
    selected_exports = intersect(fields_names,ALLOWED_EXPORTS)
    cell_fields = Dict{String,Any}()
    if "uh" in selected_exports
        merge!(cell_fields,Dict("uh"=>uh))
    end
    if "ph" in selected_exports
        merge!(cell_fields,Dict("ph"=>ph))
    end
    if "uh_avg" in selected_exports
        merge!(cell_fields,Dict("uh_avg"=>uh_avg))
    end
    if "ph_avg" in selected_exports
        merge!(cell_fields,Dict("ph_avg"=>ph_avg))
    end
   
    writesolution(simcase, tn, fields_names,cell_fields)

    with_logger(VTKExtensionFilter(current_logger())) do
        writevtk(Ω, save_path, nsubcells=nsub, cellfields=cell_fields)
    end
end

# GridapDistributed writes the piece of each part to `<save_path>_<part>`, and
# WriteVTK then appends `.vtu`. The solver's names already contain dots
# (`<case>_<t>_.vtu`), so WriteVTK reads `.vtu_<part>` as a wrong extension and
# warns once per part and per output, although the files are written
# correctly. This logger drops that warning and passes on every other message.
struct VTKExtensionFilter{L<:AbstractLogger} <: AbstractLogger
    logger::L
end

Logging.min_enabled_level(f::VTKExtensionFilter) = Logging.min_enabled_level(f.logger)
Logging.shouldlog(f::VTKExtensionFilter, args...) = Logging.shouldlog(f.logger, args...)
Logging.catch_exceptions(f::VTKExtensionFilter) = Logging.catch_exceptions(f.logger)

function Logging.handle_message(f::VTKExtensionFilter, level, message, _module, args...; kwargs...)
    is_vtk_extension_warning(level, message, _module) && return nothing
    return Logging.handle_message(f.logger, level, message, _module, args...; kwargs...)
end

is_vtk_extension_warning(level, message, _module) =
    level == Logging.Warn && nameof(_module) === :WriteVTK &&
    message isa AbstractString && startswith(message, "detected extension")

function writesolution(simcase, tn::Float64, fields_names, cell_fields::Dict{String,Any})
end

function writesolution(simcase::TaylorGreen{Periodic}, tn::Float64, fields_names, cell_fields::Dict{String,Any})
    D = space_dim(simcase)

    if D == 2
        ALLOWED_EXPORTS = ["uh_analytic", "ph_analytic"]
            uh_analytic = simcase.bc_type.a_solution[:velocity](tn) # Compute analytic velocity at tn
            ph_analytic = simcase.bc_type.a_solution[:pressure](tn) # Compute analytic pressure at tn
            selected_exports = intersect(fields_names,ALLOWED_EXPORTS)


            if "uh_analytic" in selected_exports
                merge!(cell_fields,Dict("uh_analytic"=>uh_analytic))
        
            end
            if "ph_analytic" in selected_exports
                merge!(cell_fields,Dict("ph_analytic"=>ph_analytic))
            end


    end

end
