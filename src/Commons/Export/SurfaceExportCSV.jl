# Legacy surface export (ExportParameters(surface_format=:csv)): one CSV file per
# field and time step, with the vertices of the tagged faces, deduplicated by
# coordinates. The default format is HDF5, see SurfaceExport.jl.

function unwrap_vector(a)
    V = Float64[]
    for v in a
        append!(V, v...)
    end
    return V
end

function wrap_vector(vv, p::Int64)
    L = length(vv)
    l = Int(L / p)
    V = [Vector{Float64}(undef, p) for _ in 1:l]
    for i in 1:l
        for j in 1:p
            idx = (i - 1) * p + j
            V[i][j] = vv[idx]
        end
    end

    return V
end


# """
#     conv_VectorValue(v::VectorValue)

# Convert VectorValue (Gridap Type) to a Vector
# """
function conv_VectorValue(v::VectorValue)
    [v...]
end

# """
#     get_dimension(vv::Vector)

# It provides the dimension
# """
function get_dimension(vv::Vector)
    D = 0
    if length(vv) > 0
        D = length(vv[1])
    end
    return D

end

"""
    conv_to_df(vv::Vector)

Convert a Vector{Vector} to a DataFrame. It is used for export nodes, normals.
"""
function conv_to_df(vv::Vector)
    D = get_dimension(vv)
    x = getindex.(vv, 1)
    y = getindex.(vv, 2)
    z = (D == 2) ? zeros(length(x)) : getindex.(vv, 3)
    df = DataFrame(x=x, y=y, z=z)
    return df
end


"""
    conv_to_df(vv::Vector)

Convert a Vector{Float64} to a DataFrame. It is used for export pressure field.
"""
function conv_to_df(vv::Vector{Float64})
    df = DataFrame(p=vv)
    return df
end

# """
#     export_time_step(t::Float64, vv::Vector, fname::String)

# Save .csv file global nodes
# """
function export_time_step(t::Float64, vv::Vector, fname::String, dir::String)
    df = conv_to_df(vv)
    filename = joinpath(dir, "$(fname)_$t.csv")
    CSV.write(filename, df)
end


function extract_global_unique(dfield, parts, global_unique_idx, timestep::Float64, fieldname::String, dir::String)
    gfield = gather(dfield)
    map(gfield, parts) do g, part
        if part == 1 #On Main procs
            values_uniques = g.data[global_unique_idx]
            export_time_step(timestep, values_uniques, fieldname, dir)
        end
    end
end


function get_visgrid(ttrian)
    f = (reffe) -> Gridap.Geometry.UnstructuredGrid(reffe)
    ref_grids = map(f, Gridap.Geometry.get_reffes(ttrian))
    visgrid = Gridap.Visualization.VisualizationGrid(ttrian, ref_grids)
    return visgrid
end

# """
#     get_local_unique_idx(parts, trian)

# For each part (aka processors), only non-duplicated nodes indexes are extracted.
# """
function get_local_unique_idx(problem)

    export_tags = problem.surface_export
    @unpack Γ_ = export_tags

    local_unique_idx = []
    for Γ in Γ_

        #export nodes
        local_unique_idx_ = map(Γ.trians) do ttrian
            visgrid = get_visgrid(ttrian)
            visgrid_ = conv_VectorValue.(visgrid.sub_grid.node_coordinates)
            unique_idx = unique(i -> visgrid_[i], eachindex(visgrid_)) #Indexes of unique nodes on each part
            return unique_idx
        end
        push!(local_unique_idx, local_unique_idx_)
    end #end for

    merge!(export_tags, Dict(:local_unique_idx_ => local_unique_idx))

    return local_unique_idx
end




# """
#     export_nodes_glob(parts, trian)

# It gathers on MAIN procs (==1) the non-duplicates nodes for each procs. It computes the non-duplicate global indexes.
# It also extracts non-duplicated nodes.
# """
function export_nodes_glob(parts, trian, tagname::String, D::Int64, dir::String)

    #export nodes
    local_unique_nodes = map(trian.trians) do ttrian
        visgrid = get_visgrid(ttrian)
        visgrid_ = conv_VectorValue.(visgrid.sub_grid.node_coordinates)
        nodes_tri = unique(visgrid_)
        return unwrap_vector(nodes_tri)
    end


    glun = gather(local_unique_nodes)

    global_unique_idx = 0.0
    map(glun, parts) do g, part
        if part == 1 #On Main procs
            gg = wrap_vector(g.data, D)
            nodes_uniques = unique(gg)

            export_time_step(0.0, nodes_uniques, "$(tagname)_nodes", dir)
            global_unique_idx = unique(i -> gg[i], eachindex(gg))
        end
    end
    return global_unique_idx
end


function export_nodes_glob(problem::FEProblem, D::Int64)
    (; parts) = problem
    export_tags = problem.surface_export
    @unpack name_tags, Γ_, dir = export_tags

    global_unique_idx = []
    for (name_tag, Γ) in zip(name_tags, Γ_)
        push!(global_unique_idx, export_nodes_glob(parts, Γ, name_tag, D, dir))
    end
    merge!(export_tags, Dict(:global_unique_idx_ => global_unique_idx))
end


# """
#     export_n_Γ(problem::FEProblem, local_unique_idx, global_unique_idx)

# Export tangent and normal vectors at the corresponding points.
# """
function export_n_Γ(problem::FEProblem)
    #get unique values in each processor

    (; parts) = problem
    export_tags = problem.surface_export

    @unpack name_tags, Γ_, n_Γ_, local_unique_idx_, global_unique_idx_, dir = export_tags

    for (name_tag, Γ, n_Γ, local_unique_idx, global_unique_idx) in zip(name_tags, Γ_, n_Γ_, local_unique_idx_, global_unique_idx_)

        n_Γ = -n_Γ #pointing from the body to the outside
        t_Γ = rotation ∘ n_Γ #extract tangent

        cellfields = Dict("$(name_tag)_n_Γ" => n_Γ, "$(name_tag)_t_Γ" => t_Γ)

        fdat = GridapDistributed._prepare_fdata(Γ.trians, cellfields)
        for field in keys(cellfields)
            fieldh = map(Γ.trians, fdat, local_unique_idx) do ttrian, cf, unique_idx
                visgrid = get_visgrid(ttrian)
                pdata = Gridap.Visualization._prepare_pdata(ttrian, cf, visgrid.cell_to_refpoints)
                field_h = 0.0

                field_h = pdata[field][unique_idx]
                return field_h
            end
            extract_global_unique(fieldh, parts, global_unique_idx, 0.0, field, dir)
        end

    end #for

end


"""
    export_fields_csv(problem::FEProblem, fieldexport::Vector, tt::Float64, uh0, ph0)
Export pressure and friction (not multiplied by viscosity) - airfoil simulations oriented
"""
function export_fields_csv(problem::FEProblem, fieldexport::Vector, tt::Float64, uh0, ph0)
    #get unique values in each processor

    (; parts) = problem
    export_tags = problem.surface_export
    @unpack name_tags, Γ_, n_Γ_, local_unique_idx_, global_unique_idx_, dir = export_tags

    for (name_tag, Γ, n_Γ, local_unique_idx, global_unique_idx, fieldexp) in zip(name_tags, Γ_, n_Γ_, local_unique_idx_, global_unique_idx_, fieldexport)
        n_Γ = -n_Γ #pointing from the body to the outside
        t_Γ = rotation ∘ n_Γ #extract tangent

        friction = (transpose(∇(uh0)) ⋅ n_Γ) ⋅ t_Γ

        cellfields = create_cellfield(name_tag, uh0, ph0, friction, fieldexp)
        fdat = GridapDistributed._prepare_fdata(Γ.trians, cellfields)

        for field in keys(cellfields)
            fieldh = map(Γ.trians, fdat, local_unique_idx) do ttrian, cf, unique_idx
                visgrid = get_visgrid(ttrian)
                pdata = Gridap.Visualization._prepare_pdata(ttrian, cf, visgrid.cell_to_refpoints)
                field_h = pdata[field][unique_idx]
                return field_h
            end #end map
            extract_global_unique(fieldh, parts, global_unique_idx, tt, field, dir)
        end #end for field in keys(cellfields)

    end #for () in zip ()
end


function create_cellfield(name_tag::String, uh, ph, friction, fieldexp)
    cellfields = Dict()
    for fe in fieldexp
        if fe == "uh"
            cf = Dict("$(name_tag)_uh" => uh)
        elseif fe == "ph"
            cf = Dict("$(name_tag)_ph" => ph)
        elseif fe == "friction"
            cf = Dict("$(name_tag)_friction" => friction)
        else
            @error "export field $fe not recognized as valid, use uh,ph,friction"
        end
        merge!(cellfields, cf)
    end
    return cellfields
end


function initialize_export_nodes_csv(problem::FEProblem, simcase::SimulationCase)
    (; name_tags, surface_dir) = export_params(simcase)
    D = space_dim(simcase)
    mkpath(surface_dir)
    @info "Folder $surface_dir created"

    create_export_tags!(problem, name_tags, surface_dir)
    get_local_unique_idx(problem)
    export_nodes_glob(problem, D)
    export_n_Γ(problem)
    @info "Nodes Coordinates Exported"
end

"""
    create_export_tags!(problem::FEProblem, name_tags, dir)

For each ´name_tags´ it creates the ´export_tags´ dictionary
"""
function create_export_tags!(problem::FEProblem, name_tags::Vector, dir::String)
    (; model) = problem

    Γ = []
    n_Γ = []
    for nt in name_tags
        Γ_tmp = BoundaryTriangulation(model; tags=nt)
        n_Γ_tmp = get_normal_vector(Γ_tmp)
        push!(Γ, Γ_tmp)
        push!(n_Γ, n_Γ_tmp)
    end
    export_tags = Dict(:name_tags => name_tags, :Γ_ => Γ, :n_Γ_ => n_Γ, :dir => dir)

    problem.surface_export = export_tags
end
