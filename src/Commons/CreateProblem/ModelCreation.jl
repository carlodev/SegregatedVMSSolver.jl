function create_model(parts, simcase::VelocityBoundaryCase)
    mesh = simcase.meshp
    turbulencep = simcase.simulationp.turbulencep
    model = create_model(parts, mesh.meshinfo, mesh.D, mesh.rank_partition)
    add_SEM_tag!(model, turbulencep)
    
    print_model(model,simcase)
    return model
end



"""
    create_model(parts, meshinfo::GmshMeshParams, D, rank_partition)

Read a Gmsh mesh and distribute it over `parts`. The distributed model is the
same as `GmshDiscreteModel(parts, filename)` of GridapGmsh (same METIS
partition, same local cells, same local numbering), with two differences in
memory:

- the mesh is read and partitioned on the first part only, which builds the
  local model of each part and sends it; with GridapGmsh every part reads the
  whole mesh at the same time;
- the local models are detached from the serial model. GridapGmsh's local
  models are `DiscreteModelPortion`s, whose model and grid (a `GridPortion`)
  keep references to the serial model, so every part keeps the whole mesh
  for the whole run.
"""
function create_model(parts, meshinfo::GmshMeshParams, D, rank_partition)
    model = distributed_gmsh_model(parts, meshinfo.filename)
    # Free the serial model and the received buffers now, not at an
    # arbitrary later garbage collection.
    GC.gc()
    return model
end

# METIS partition of the cells, as GridapGmsh does.
gmsh_partition(cell_graph, np) = np == 1 ? fill(Int32(1), size(cell_graph, 1)) :
                                 GridapGmsh.Metis.partition(cell_graph, np)

function distributed_gmsh_model(parts::MPIArray, filename)
    comm = parts.comm
    np = length(parts)
    local_parts = map(parts) do part
        if part == MAIN
            smodel = GmshDiscreteModel(filename)
            cell_graph = GridapDistributed.compute_cell_graph(smodel)
            cell_to_part = gmsh_partition(cell_graph, np)
            mine = nothing
            for p in 1:np
                local_part = local_gmsh_part(smodel, cell_graph, cell_to_part, p)
                if p == part
                    mine = local_part
                else
                    # MPI rank p-1 holds part p
                    MPI.send(local_part, comm; dest=p - 1, tag=p)
                end
            end
            mine
        else
            MPI.recv(comm; source=MAIN - 1, tag=part)
        end
    end
    return distributed_model(parts, local_parts)
end

# Debug backend: all parts live in this process.
function distributed_gmsh_model(parts, filename)
    smodel = GmshDiscreteModel(filename)
    cell_graph = GridapDistributed.compute_cell_graph(smodel)
    cell_to_part = gmsh_partition(cell_graph, length(parts))
    local_parts = map(part -> local_gmsh_part(smodel, cell_graph, cell_to_part, part), parts)
    return distributed_model(parts, local_parts)
end

"""
    local_gmsh_part(smodel, cell_graph, cell_to_part, part)

Local cells of `part` (its own cells and one layer of neighbours) and its
local model, computed as in GridapDistributed's
`DiscreteModel(parts, model, cell_to_part, cell_graph)`, with the local model
detached from the serial one: its grid is an `UnstructuredGrid` holding its
own node coordinates instead of a `GridPortion` of the serial grid.
"""
function local_gmsh_part(smodel, cell_graph, cell_to_part, part)
    ncells = num_cells(smodel)
    cell_to_mask = fill(false, ncells)
    icell_to_jcells_ptrs = cell_graph.colptr
    icell_to_jcells_data = cell_graph.rowval
    for icell in 1:ncells
        if cell_to_part[icell] == part
            cell_to_mask[icell] = true
            for p in icell_to_jcells_ptrs[icell]:icell_to_jcells_ptrs[icell+1]-1
                cell_to_mask[icell_to_jcells_data[p]] = true
            end
        end
    end
    lcell_to_cell = findall(cell_to_mask)
    lcell_to_part = zeros(Int32, length(lcell_to_cell))
    lcell_to_part .= cell_to_part[lcell_to_cell]

    portion = Gridap.Geometry.DiscreteModelPortion(smodel, lcell_to_cell)
    model = Gridap.Geometry.UnstructuredDiscreteModel(
        Gridap.Geometry.UnstructuredGrid(get_grid(portion)),
        get_grid_topology(portion),
        get_face_labeling(portion))
    return (ncells=ncells, lcell_to_cell=lcell_to_cell, lcell_to_part=lcell_to_part, model=model)
end

function distributed_model(parts, local_parts)
    partition = map(parts, local_parts) do part, l
        LocalIndices(l.ncells, part, l.lcell_to_cell, l.lcell_to_part)
    end
    # As in GridapDistributed: the communication pattern is symmetric.
    assembly_neighbors(partition; symmetric=true)
    gids = PRange(partition)
    models = map(l -> l.model, local_parts)
    return GridapDistributed.GenericDistributedDiscreteModel(models, gids)
end


function create_model(meshinfo::CartesianMeshParams, D::Int64)
    N = meshinfo.N
    L = meshinfo.L
    @assert length(L) == D
    if D == 2
        domain = (-L[1], L[1], -L[2], L[2])
        partition = (N[1],N[2])
    elseif D == 3
        domain = (-L[1], L[1], -L[2], L[2], -L[3], L[3])
        partition = (N[1],N[2],N[3])
    end

    return domain,partition

end


function create_model(parts, meshinfo::CartesianMeshParams, D::Int64, rank_partition)

    domain,partition = create_model(meshinfo,D)

    function stretching_y_function(x)
        gamma1 = 2.5
        S = 0.5815356159649889 #for rescaling the function over the domain -0.5 -> 0.5
        -tanh.(gamma1 .* (x)) ./ tanh.(gamma1) .* S
    end

    
    function stretching(x::Point)
        m = zeros(length(x))
        m[1] = stretching_y_function(x[1])
        m[2] = stretching_y_function(x[2])
        if length(x)>2
            m[3] = stretching_y_function(x[3])
        end
        Point(m)
    end

    model =CartesianDiscreteModel(parts,rank_partition, domain, partition, map=stretching)
    labels = get_face_labeling(model)

    if D == 2
        add_tag_from_tags!(labels, "diri1", [5,])
        add_tag_from_tags!(labels, "diri0", [1, 2, 4, 3, 6, 7, 8])
        add_tag_from_tags!(labels, "p", [4,])
    elseif D == 3
        add_tag_from_tags!(model, "diri1", [3,4,7,8,10,12,19,20,24])
        add_tag_from_tags!(model, "diri0", [1, 2,5,6,9,11,13,14,15,16,17,18,21,22,23,25,26])
        add_tag_from_tags!(model, "p", [1,])
    end

    return model 
end


function create_model(parts, simcase::TaylorGreen{Periodic})
    mesh = simcase.meshp
    @unpack rank_partition,D, meshinfo = mesh

    domain,partition = create_model(meshinfo, mesh.D)

    model =CartesianDiscreteModel(parts,rank_partition, domain, partition;isperiodic=simcase.bc_type.bc )
    if D == 2
        model = add_centre_tag!(model, Point(0.0, 0.0)) #(0.0, 0.0) is the centre coordinate
    end

    
    print_model(model,simcase)
    return model 
end





function create_model(parts, simcase::TaylorGreen{Natural})
    mesh = simcase.meshp
    rank_partition = mesh.rank_partition
    D = mesh.D
    L = mesh.meshinfo.L
    domain,partition = create_model(mesh.meshinfo, D)

    model =CartesianDiscreteModel(parts,rank_partition, domain, partition)
    

    labels = get_face_labeling(model)

    if D == 2
        add_tag_from_tags!(labels, "external", collect(1:8))

    elseif D == 3
        add_tag_from_tags!(labels, "external", collect(1:26))
    end

    print_model(model,simcase)
    return model 
end


"""
    print_model(model,simcase::SimulationCase)

It prints the model mesh
"""
function print_model(model,simcase::SimulationCase)
  @sunpack printmodel = simcase
  if printmodel
      writevtk(model,"$(typeof(simcase))")
  end
end

