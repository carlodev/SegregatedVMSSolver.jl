# Export of fields on tagged boundaries (surface export), HDF5 format: one
# file per tag, `<surface_dir>/<tag>.h5`, written by the main part.
#
#   nodes[c, node]          coordinates of the nodes (D × N)
#   normals[c, node]        unit normal, from the body to the fluid (D × N)
#   tangents[c, node]       unit tangent used for the friction, rotation(normal)
#   owner[node]             part that owns the node
#   time[t]                 times of the exported steps
#   ph[node, t]             pressure
#   friction[node, t]       (∇uᵀ·n)·t, not multiplied by the viscosity
#   uh[c, node, t]          velocity
#
# The nodes are those of a scalar Lagrangian space of the solver's order on
# the tagged faces: the vertices, plus the edge and face nodes for order ≥ 2.
# They are numbered by the global ids of that space, so no coordinates are
# compared. Each node is evaluated on one face, the first local face of its
# owner that contains it: discontinuous fields (normals, friction) are those
# of that face.

const SURFACE_FIELDS = ("uh", "ph", "friction")

"""
    rotation(n::VectorValue)

Unit tangent used for the wall friction: the normal `n` rotated by π/2 in
the xy plane, i.e. the chordwise direction of a spanwise-extruded surface.

- 2D: `(-n₂, n₁)`.
- 3D: `e_z × n / |e_z × n|`, which is `(-n₂, n₁, 0)` when `n₃ = 0` (an
  extruded surface: computed exactly as before). When `n` is along `z`
  (a spanwise end face) there is no chordwise direction, and `e_x` is
  returned.
"""
rotation(n::VectorValue{2,Float64}) = VectorValue(-n[2], n[1])

function rotation(n::VectorValue{3,Float64})
    n1, n2, n3 = n.data
    iszero(n3) && return VectorValue(-n2, n1, n3)
    l = hypot(n1, n2)
    iszero(l) && return VectorValue(1.0, 0.0, 0.0)
    return VectorValue(-n2 / l, n1 / l, 0.0)
end

"""
    SurfaceExporter

Export of fields at the nodes of the faces with one tag, built once by
`initialize_export_nodes`; `write_step!` appends one time step to its file.
"""
struct SurfaceExporter{Tt,Tp,Tf,Tn,Tτ,Tg}
    tag::String
    fields::Vector{String}
    file::String
    D::Int
    nnodes::Int
    trian::Tt       # tagged faces, with the ghost faces of each part
    points::Tp      # per part: CellPoint, on each face the nodes it evaluates
    face_nodes::Tf  # per part: on each face, the own-node indices of its points
    n_Γ::Tn         # normal, from the body to the fluid
    t_Γ::Tτ         # tangent
    gids::Tg        # gathered on the main part: global ids of the own nodes of each part
end

field_components(name::AbstractString, D::Int) = name == "uh" ? D : 1

"""
    SurfaceExporter(problem, tag, fields; order, dir, restart_time=nothing)

Collective. Builds the nodes of `tag`, writes the file `<dir>/<tag>.h5`
with the geometry (nodes, normals, tangents, owners) and empty, extendible
datasets for `time` and `fields`. When restarting from a checkpoint at
`restart_time`, an existing file of the same nodes is continued instead: the
steps after `restart_time` are dropped.
"""
function SurfaceExporter(problem::FEProblem, tag::AbstractString, fields::AbstractVector; order::Int,
    dir::AbstractString, restart_time::Union{Nothing,Float64}=nothing)
    unknown = setdiff(fields, SURFACE_FIELDS)
    isempty(unknown) || throw(ArgumentError("surface export of $tag: unknown fields $unknown, the fields are $SURFACE_FIELDS"))
    (; model, parts) = problem
    D = num_point_dims(model)

    # The tagged faces with the ghost faces of each part: FESpace keeps this
    # triangulation as it is (it already holds the ghost faces), so the space
    # and the normals live on the same faces.
    Γ = BoundaryTriangulation(GridapDistributed.with_ghost, model; tags=tag)
    S = FESpace(Γ, ReferenceFE(lagrangian, Float64, order))
    @assert get_triangulation(S) === Γ
    node_gids = get_free_dof_ids(S)
    nnodes = length(node_gids)
    nnodes > 0 || error("surface export: no faces with tag $tag")

    local_nodes = map(local_views(S), local_views(Γ), partition(node_gids)) do space, trian, ids
        face_points, face_nodes = assign_nodes_to_faces(space, trian, ids, order)
        CellPoint(face_points, trian, ReferenceDomain()), face_nodes, collect(own_to_global(ids))
    end
    points, face_nodes, own_gids = tuple_of_arrays(local_nodes)

    n_Γ = -get_normal_vector(Γ) # from the body to the fluid
    t_Γ = rotation ∘ n_Γ
    exporter = SurfaceExporter(String(tag), collect(String, fields), joinpath(dir, "$tag.h5"), D, nnodes,
        Γ, points, face_nodes, n_Γ, t_Γ, gather(own_gids))

    # Geometry: coordinates, normals, tangents and owner of each node.
    coords = gather_nodal(exporter, map((x, nodes) -> scatter_to_nodes(x.cell_phys_point, nodes, D), points, face_nodes), D)
    normals = gather_nodal(exporter, nodal_values(exporter, n_Γ, D), D)
    tangents = gather_nodal(exporter, nodal_values(exporter, t_Γ, D), D)
    owners = gather_nodal(exporter, map((p, f) -> fill(Float64(p), count_nodes(f)), parts, face_nodes), 1)
    map_main(coords, normals, tangents, owners) do x, n, t, o
        if restart_time !== nothing && isfile(exporter.file)
            continue_surface_file(exporter, x, restart_time)
        else
            create_surface_file(exporter, x, n, t, vec(Int32.(o)), order)
        end
    end
    return exporter
end

# Keep the steps of an existing file up to `restart_time`, after checking
# that it holds the same nodes and fields.
function continue_surface_file(e::SurfaceExporter, coords, restart_time::Float64)
    h5open(e.file, "r+") do f
        read(f["nodes"]) == coords || error("$(e.file) does not hold the nodes of tag $(e.tag): move it away to restart")
        all(name -> haskey(f, name), e.fields) || error("$(e.file) does not hold the fields $(e.fields): move it away to restart")
        times = read(f["time"])
        keep = count(t -> t <= restart_time + 1e-9 * max(1.0, abs(restart_time)), times)
        HDF5.set_extent_dims(f["time"], (keep,))
        for name in e.fields
            ds = f[name]
            HDF5.set_extent_dims(ds, (size(ds)[1:end-1]..., keep))
        end
        @info "Surface export of $(e.tag): continuing $(e.file) after t = $restart_time ($keep steps kept)"
    end
end

count_nodes(face_nodes) = sum(length, face_nodes; init=0)

# For the own nodes of one part, the first local face that contains each of
# them and their reference coordinates in that face. The reference elements
# are those of the space, ReferenceFE(lagrangian, Float64, order), on the face
# polytopes, so their dof order is the order of the face's dof ids.
function assign_nodes_to_faces(space, trian, ids, order::Int)
    cell_dofs = get_cell_dof_ids(space)
    type_reffe = [LagrangianRefFE(Float64, get_polytope(r), order) for r in get_reffes(trian)]
    cell_reffe = lazy_map(Reindex(type_reffe), get_cell_type(trian))
    lid_to_own = local_to_own(ids)
    n_own = own_length(ids)

    own_face = zeros(Int32, n_own)
    own_dof = zeros(Int32, n_own)
    for face in eachindex(cell_dofs)
        for (k, dof) in enumerate(cell_dofs[face])
            dof > 0 || continue
            o = lid_to_own[dof]
            (o > 0 && iszero(own_face[o])) || continue
            own_face[o] = face
            own_dof[o] = k
        end
    end
    @assert all(!iszero, own_face) "surface export: an own node is not on a local face"

    Dt = num_cell_dims(trian)
    face_points = [Point{Dt,Float64}[] for _ in eachindex(cell_dofs)]
    face_nodes = [Int32[] for _ in eachindex(cell_dofs)]
    for o in 1:n_own
        face = own_face[o]
        reffe = cell_reffe[face]
        node = get_dof_to_node(reffe)[own_dof[o]]
        push!(face_points[face], get_node_coordinates(reffe)[node])
        push!(face_nodes[face], o)
    end
    return face_points, face_nodes
end

# Scatter per-face values (one array per face, in the order of the face's
# points) into a vector of the own nodes, `ncomp` components per node.
function scatter_to_nodes(face_values, face_nodes, ncomp::Int)
    out = zeros(ncomp, count_nodes(face_nodes))
    for face in eachindex(face_nodes)
        nodes = face_nodes[face]
        isempty(nodes) && continue
        values = face_values[face]
        for (j, o) in enumerate(nodes), c in 1:ncomp
            out[c, o] = values[j][c]
        end
    end
    return vec(out)
end

# Values of `field` (a DistributedCellField) at the nodes, per part.
nodal_values(e::SurfaceExporter, field, ncomp::Int) =
    map((f, x, nodes) -> scatter_to_nodes(f(x), nodes, ncomp), local_views(field), e.points, e.face_nodes)

# Gather per-part nodal values on the main part, as a ncomp × nnodes matrix
# in the order of the global ids.
function gather_nodal(e::SurfaceExporter, values, ncomp::Int)
    map_main(gather(values), e.gids) do part_values, part_gids
        out = zeros(ncomp, e.nnodes)
        for (v, gids) in zip(part_values, part_gids)
            out[:, gids] .= reshape(v, ncomp, :)
        end
        out
    end
end

function create_surface_file(e::SurfaceExporter, coords, normals, tangents, owners, order::Int)
    N = e.nnodes
    h5open(e.file, "w") do f
        f["nodes"] = coords
        f["normals"] = normals
        f["tangents"] = tangents
        f["owner"] = owners
        attrs = HDF5.attributes(f)
        attrs["tag"] = e.tag
        attrs["dimension"] = e.D
        attrs["order"] = order
        attrs["fields"] = join(e.fields, ",")
        create_dataset(f, "time", Float64, dataspace((0,); max_dims=(-1,)); chunk=(1024,))
        for name in e.fields
            ncomp = field_components(name, e.D)
            dims, max_dims, chunk = ncomp == 1 ? ((N, 0), (N, -1), (N, 1)) : ((ncomp, N, 0), (ncomp, N, -1), (ncomp, N, 1))
            create_dataset(f, name, Float64, dataspace(dims; max_dims); chunk)
        end
    end
end

function surface_field(e::SurfaceExporter, name::AbstractString, uh, ph)
    name == "uh" && return uh
    name == "ph" && return ph
    return (transpose(∇(uh)) ⋅ e.n_Γ) ⋅ e.t_Γ # friction
end

"""
    write_step!(e::SurfaceExporter, t, uh, ph)

Collective. Appends the time `t` and the fields of `e` at time `t` to its file.
"""
function write_step!(e::SurfaceExporter, t::Float64, uh, ph)
    gathered = map(e.fields) do name
        ncomp = field_components(name, e.D)
        gather_nodal(e, nodal_values(e, surface_field(e, name, uh, ph), ncomp), ncomp)
    end
    map_main(gathered...) do values...
        h5open(e.file, "r+") do f
            nt = length(f["time"]) + 1
            HDF5.set_extent_dims(f["time"], (nt,))
            f["time"][nt] = t
            for (name, v) in zip(e.fields, values)
                ds = f[name]
                if size(v, 1) == 1
                    HDF5.set_extent_dims(ds, (e.nnodes, nt))
                    ds[:, nt] = vec(v)
                else
                    HDF5.set_extent_dims(ds, (size(v, 1), e.nnodes, nt))
                    ds[:, :, nt] = v
                end
            end
        end
    end
    return nothing
end

"""
    initialize_export_nodes(problem::FEProblem, simcase::SimulationCase; restart_time=nothing)

Prepare the surface export of the tags `name_tags` of `ExportParameters`, in
the format `surface_format`, and write the geometry of each tag. When the run
restarts from a checkpoint at `restart_time`, the HDF5 files are continued.
"""
function initialize_export_nodes(problem::FEProblem, simcase::SimulationCase; restart_time::Union{Nothing,Float64}=nothing)
    (; export_field, name_tags, fieldexport, surface_format, surface_dir) = export_params(simcase)
    export_field || return nothing
    if surface_format == :csv
        initialize_export_nodes_csv(problem, simcase)
    else
        map_main(_ -> mkpath(surface_dir), problem.parts)
        order = fe_order(simcase)
        problem.surface_export = [SurfaceExporter(problem, tag, fields; order, dir=surface_dir, restart_time)
                                  for (tag, fields) in zip(name_tags, fieldexport)]
        for e in problem.surface_export
            @info "Surface export of $(e.tag): $(e.nnodes) nodes, fields $(e.fields), file $(e.file)"
        end
    end
    return nothing
end

"""
    export_fields(problem::FEProblem, simcase::SimulationCase, t, uh, ph)

Write the surface export of time `t` (collective).
"""
function export_fields(problem::FEProblem, simcase::SimulationCase, t::Float64, uh, ph)
    (; export_field, fieldexport, surface_format) = export_params(simcase)
    export_field || return nothing
    if surface_format == :csv
        export_fields_csv(problem, fieldexport, t, uh, ph)
    else
        foreach(e -> write_step!(e, t, uh, ph), problem.surface_export)
    end
    return nothing
end
