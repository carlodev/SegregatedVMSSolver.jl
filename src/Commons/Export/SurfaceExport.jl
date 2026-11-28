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
#   force_pressure[c, t]    field "force": ∫_Γ -p n dΓ, pressure force on the body
#   force_viscous[c, t]     field "force": ∫_Γ ν (∇u + ∇uᵀ)·n dΓ, viscous force on the body
#
# Attributes: tag, dimension, order, fields, nu (kinematic viscosity) and span
# (extent of the faces along z in 3D, 1 in 2D).
#
# The nodes are those of a scalar Lagrangian space of the solver's order on
# the tagged faces: the vertices, plus the edge and face nodes for order ≥ 2.
# They are numbered by the global ids of that space, so no coordinates are
# compared. Each node is evaluated on one face, the first local face of its
# owner that contains it: discontinuous fields (normals, friction) are those
# of that face. The forces are integrals over the faces, with the quadrature
# of the FE fields, not sums over the nodes.

const SURFACE_FIELDS = ("uh", "ph", "friction", "force")
const FORCE_DATASETS = ("force_pressure", "force_viscous")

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
    WallForce

Force of the fluid on the faces of a tag, the integral of the traction of the
Cauchy stress per unit density, σ = -p I + ν (∇u + ∇uᵀ):

    F = ∫_Γ σ·n dΓ = ∫_Γ -p n dΓ + ∫_Γ ν (∇u + ∇uᵀ)·n dΓ,

with `n` the unit normal from the body into the fluid. The two integrals
(pressure and viscous force) are computed with the quadrature of the FE
fields on the faces, as `compute_airfoil_forces` of VMSAdjoint.jl. In 2D they
are forces per unit depth.
"""
struct WallForce{Tm,Tn}
    dΓ::Tm      # tagged faces, each one once (no ghost faces)
    n_Γ::Tn     # normal, from the body to the fluid
    ν::Float64
    D::Int
end

function WallForce(model, tag::AbstractString, order::Int, ν::Real)
    Γ = BoundaryTriangulation(model; tags=tag) # no ghost faces: every face is integrated once
    return WallForce(Measure(Γ, 2 * order), -get_normal_vector(Γ), Float64(ν), num_point_dims(model))
end

# Sum over the parts of the integral of a vector field, one component at a
# time: the parts reduce Float64 values only, which every MPI supports.
function sum_components(contribution, D::Int)
    part_sums = map(sum, local_views(contribution))
    return [sum(map(v -> v[i], part_sums)) for i in 1:D]
end

"""
    wall_force(w::WallForce, uh, ph) -> (pressure, viscous)

Collective. The pressure force ∫_Γ -p n dΓ and the viscous force
∫_Γ ν (∇u + ∇uᵀ)·n dΓ on the faces of `w`, as vectors of D components,
available on every part.
"""
function wall_force(w::WallForce, uh, ph)
    (; dΓ, n_Γ, ν, D) = w
    pressure = sum_components(∫(-ph * n_Γ)dΓ, D)
    viscous = sum_components(∫(ν * ((∇(uh) + transpose(∇(uh))) ⋅ n_Γ))dΓ, D)
    return pressure, viscous
end

# Extent of the faces of Γ along z (the span of an extruded wall) in 3D, 1 in
# 2D: the force per unit span is F / span. Computed from the coordinates of
# the faces, which are those of the mesh also when it is periodic along z.
function wall_span(Γ, D::Int)
    D == 2 && return 1.0
    z_range = map(local_views(Γ)) do trian
        z = [x[3] for face in get_cell_coordinates(trian) for x in face]
        isempty(z) ? (Inf, -Inf) : extrema(z)
    end
    return reduce(max, map(last, z_range); init=-Inf) - reduce(min, map(first, z_range); init=Inf)
end

"""
    SurfaceExporter

Export of fields at the nodes of the faces with one tag, and of the force on
these faces, built once by `initialize_export_nodes`; `write_step!` appends
one time step to its file.
"""
struct SurfaceExporter{Tt,Tp,Tf,Tn,Tτ,Tg,Tw}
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
    force::Tw       # WallForce when the field "force" is exported, nothing otherwise
    span::Float64   # extent of the faces along z in 3D, 1 in 2D
end

field_components(name::AbstractString, D::Int) = name == "uh" ? D : 1

"Fields of `e` exported at the nodes (all but the force)."
nodal_fields(e::SurfaceExporter) = filter(!=("force"), e.fields)

"Datasets of the file of `e` that grow with the time steps."
time_datasets(e::SurfaceExporter) =
    ["time"; [name for f in e.fields for name in (f == "force" ? FORCE_DATASETS : (f,))]]

"""
    SurfaceExporter(problem, tag, fields; order, dir, ν=nothing, restart_time=nothing)

Collective. Builds the nodes of `tag`, writes the file `<dir>/<tag>.h5`
with the geometry (nodes, normals, tangents, owners) and empty, extendible
datasets for `time` and `fields`. The field `"force"` needs the kinematic
viscosity `ν`. When restarting from a checkpoint at `restart_time`, an
existing file of the same nodes is continued instead: the steps after
`restart_time` are dropped.
"""
function SurfaceExporter(problem::FEProblem, tag::AbstractString, fields::AbstractVector; order::Int,
    dir::AbstractString, ν::Union{Nothing,Real}=nothing, restart_time::Union{Nothing,Float64}=nothing)
    unknown = setdiff(fields, SURFACE_FIELDS)
    isempty(unknown) || throw(ArgumentError("surface export of $tag: unknown fields $unknown, the fields are $SURFACE_FIELDS"))
    "force" in fields && ν === nothing && throw(ArgumentError("surface export of $tag: the force needs the viscosity ν"))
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
    force = "force" in fields ? WallForce(model, tag, order, ν) : nothing
    exporter = SurfaceExporter(String(tag), collect(String, fields), joinpath(dir, "$tag.h5"), D, nnodes,
        Γ, points, face_nodes, n_Γ, t_Γ, gather(own_gids), force, wall_span(Γ, D))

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
        datasets = time_datasets(e)
        all(name -> haskey(f, name), datasets) || error("$(e.file) does not hold the fields $(e.fields): move it away to restart")
        times = read(f["time"])
        keep = count(t -> t <= restart_time + 1e-9 * max(1.0, abs(restart_time)), times)
        for name in datasets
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

    # Typed: on a part without faces of the tag an untyped comprehension would
    # be a Vector{Any}, which CellPoint does not accept.
    Dt = num_cell_dims(trian)
    face_points = Vector{Point{Dt,Float64}}[Point{Dt,Float64}[] for _ in eachindex(cell_dofs)]
    face_nodes = Vector{Int32}[Int32[] for _ in eachindex(cell_dofs)]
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
        attrs["span"] = e.span
        e.force === nothing || (attrs["nu"] = e.force.ν)
        create_dataset(f, "time", Float64, dataspace((0,); max_dims=(-1,)); chunk=(1024,))
        for name in nodal_fields(e)
            ncomp = field_components(name, e.D)
            dims, max_dims, chunk = ncomp == 1 ? ((N, 0), (N, -1), (N, 1)) : ((ncomp, N, 0), (ncomp, N, -1), (ncomp, N, 1))
            create_dataset(f, name, Float64, dataspace(dims; max_dims); chunk)
        end
        if e.force !== nothing
            for name in FORCE_DATASETS
                create_dataset(f, name, Float64, dataspace((e.D, 0); max_dims=(e.D, -1)); chunk=(e.D, 1024))
            end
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

Collective. Appends the time `t` and the fields of `e` at time `t` to its
file. Returns the pressure and viscous forces `(pressure, viscous)` when `e`
exports the force (see [`wall_force`](@ref)), `nothing` otherwise.
"""
function write_step!(e::SurfaceExporter, t::Float64, uh, ph)
    names = nodal_fields(e)
    gathered = map(names) do name
        ncomp = field_components(name, e.D)
        gather_nodal(e, nodal_values(e, surface_field(e, name, uh, ph), ncomp), ncomp)
    end
    force = e.force === nothing ? nothing : wall_force(e.force, uh, ph)
    map_main(e.gids, gathered...) do _, values...
        h5open(e.file, "r+") do f
            nt = length(f["time"]) + 1
            HDF5.set_extent_dims(f["time"], (nt,))
            f["time"][nt] = t
            for (name, v) in zip(names, values)
                ds = f[name]
                if size(v, 1) == 1
                    HDF5.set_extent_dims(ds, (e.nnodes, nt))
                    ds[:, nt] = vec(v)
                else
                    HDF5.set_extent_dims(ds, (size(v, 1), e.nnodes, nt))
                    ds[:, :, nt] = v
                end
            end
            if force !== nothing
                for (name, v) in zip(FORCE_DATASETS, force)
                    HDF5.set_extent_dims(f[name], (e.D, nt))
                    f[name][:, nt] = v
                end
            end
        end
    end
    return force
end

# Log the lift and drag coefficients of a force (free stream along x, as in
# the airfoil meshes): C = F / (½ |u_in|² c b), with b the span (1 in 2D).
function log_force(e::SurfaceExporter, (pressure, viscous), physicalp)
    (; c, u_in_mag) = physicalp
    qS = 0.5 * u_in_mag^2 * c * e.span
    F = pressure .+ viscous
    @info "Force on $(e.tag): CL = $(F[2] / qS), CD = $(F[1] / qS) (pressure $(pressure[1] / qS), viscous $(viscous[1] / qS))"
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
        ν = physical_params(simcase).ν
        problem.surface_export = [SurfaceExporter(problem, tag, fields; order, dir=surface_dir, ν, restart_time)
                                  for (tag, fields) in zip(name_tags, fieldexport)]
        for e in problem.surface_export
            @info "Surface export of $(e.tag): $(e.nnodes) nodes, fields $(e.fields), file $(e.file)"
        end
    end
    return nothing
end

"""
    export_fields(problem::FEProblem, simcase::SimulationCase, t, uh, ph)

Write the surface export of time `t` (collective), and log the lift and drag
coefficients of the tags that export the force.
"""
function export_fields(problem::FEProblem, simcase::SimulationCase, t::Float64, uh, ph)
    (; export_field, fieldexport, surface_format) = export_params(simcase)
    export_field || return nothing
    if surface_format == :csv
        export_fields_csv(problem, fieldexport, t, uh, ph)
    else
        for e in problem.surface_export
            force = write_step!(e, t, uh, ph)
            force === nothing || log_force(e, force, physical_params(simcase))
        end
    end
    return nothing
end
