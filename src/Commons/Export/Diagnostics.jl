# Diagnostics written at every time step: errors against the analytical
# solution (TaylorGreen 2D), kinetic energy and enstrophy.

"""
    compute_error(problem::FEProblem, simcase::TaylorGreen{Periodic},  tn::Float64, fields::Tuple)

Compute L2 error norm for velocity and pressure for TGV2D case. https://doi.org/10.1016/j.enganabound.2020.12.018
"""
function compute_error(simcase::TaylorGreen{Periodic}, problem::FEProblem,   tn::Float64, fields::Tuple)
    uh, ph = fields
    (; U,P,V,Q) = problem
    uh_analytic = simcase.bc_type.a_solution[:velocity](tn) # Compute analytic velocity at tn
    ph_analytic = simcase.bc_type.a_solution[:pressure](tn) # Compute analytic pressure at tn

    uha =interpolate(uh_analytic, U(tn))
    pha = interpolate(ph_analytic, P(tn))

    (; dΩ,parts) = problem
    eu = uh_analytic - uh    #error velocity 
    ep = ph_analytic - ph #error pressure

    # m_eu = maximum(norm(eu))
    m_eu = maximum(norm.(get_free_dof_values((interpolate(eu, V(tn))))))
    m_ep = maximum(abs.(get_free_dof_values((interpolate(ep, Q(tn))))))

    println(m_eu)
    println(m_ep)


    #L2 norm error velocity and pressure
    l2eu_rel = sqrt(sum(∫(eu ⋅ eu) * dΩ)) ./sqrt(sum(∫(uha ⋅ uha) * dΩ))
    l2ep_rel = sqrt(sum(∫(ep * ep) * dΩ)) ./ sqrt(sum(∫(pha ⋅ pha) * dΩ))

    #L2 norm error velocity and pressure
    l2eu_abs = sqrt(sum(∫(eu ⋅ eu) * dΩ)) 
    l2ep_abs = sqrt(sum(∫(ep * ep) * dΩ))


    ALLOWED_EXPORTS = ["VelocityError", "PressureError"]
    selected_exports = intersect(ALLOWED_EXPORTS, simcase.simulationp.exportp.extra_export)

    # Construct data array dynamically
    data_rel = [tn]
    data_abs = [tn]
    data_max = [tn]

    headers = ["time"]
    if "VelocityError" in selected_exports
        push!(data_rel, l2eu_rel)
        push!(data_abs, l2eu_abs)
        push!(data_max, m_eu)

        push!(headers, "VelocityError")
    end
    if "PressureError" in selected_exports
        push!(data_rel, l2ep_rel)
        push!(data_abs, l2ep_abs)
        push!(data_max, m_ep)
        push!(headers, "PressureError")

    end

    write_to_csv("TGV_L2_relative_ERRRORS.csv", data_rel, headers, parts)
    write_to_csv("TGV_L2_absolute_ERRRORS.csv", data_abs, headers, parts)
    write_to_csv("TGV_max_absolute_ERRRORS.csv", data_max, headers, parts)

    
end

function compute_error(simcase, problem,   tn, fields)
    
end

"""
    compute_enstrophy_ek(simcase, problem::FEProblem, fields::Tuple)

Compute enstrophy and Kinetic Energy - not normalized with volume.
"""
function compute_enstrophy_ek(simcase, problem::FEProblem, fields::Tuple, tn::Float64)
    uh, _ = fields
    (; dΩ,parts) = problem

    ALLOWED_EXPORTS = ["Enstrophy", "KineticEnergy"]
    selected_exports = intersect(ALLOWED_EXPORTS, simcase.simulationp.exportp.extra_export)
    # Each quantity is an integral over the whole domain: compute only the
    # requested ones.
    isempty(selected_exports) && return

    # Construct data array dynamically
    data = [tn]
    headers = ["time"]
    if "Enstrophy" in selected_exports
        ### Compute Dissipation or Enstrophy https://en.wikipedia.org/wiki/Enstrophy
        wh = ∇×uh
        Enstrophy = sum(∫(wh ⋅ wh) * dΩ) #not normalized with the volume
        push!(data, Enstrophy)
        push!(headers, "Enstrophy")

    end
    if "KineticEnergy" in selected_exports
        ### Compute Kinetic Energy
        Ek = 0.5 .* sum(∫(uh ⋅ uh) * dΩ) #not normalized with the volume
        push!(data, Ek)
        push!(headers, "KineticEnergy")

    end

    write_to_csv("Enstrophy_EK.csv", data, headers, parts)

end



"""
    write_to_csv(file_path::String, data::Vector{Vector{Any}}, parts)

Write Results on CSV file
"""
function write_to_csv(file_path::String, data::Vector{Float64}, headers::Vector{String}, parts)
    if length(data) > 1 #if length(data) ==1 only would be time exported
    map( parts) do part
        if part == 1
            
            file_exists = isfile(file_path)

            open(file_path, "a") do file
                # Write headers if the file does not exist
                if !file_exists
                    writedlm(file, [headers], ',')
                end
            end

            open(file_path, "a") do file
                writedlm(file, [data], ',')
            end
        end
    end
end

end
