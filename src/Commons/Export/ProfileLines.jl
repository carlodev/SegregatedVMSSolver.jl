# Profile lines: the velocity (and the pressure) sampled during the run on
# lines normal to the chord of an airfoil, written by the main part to one
# HDF5 file per set of lines, `<surface_dir>/<name>.h5`.
#
# The lines are defined in the chord frame of `chord_frame` (ReadAirfoilResults):
# x/c along the chord from the leading edge, y/c normal to it, positive on the
# upper side. For an airfoil pitched by α in the mesh, the chord goes from the
# leading edge in the direction (cos α, -sin α).
#
#   - At each station x/c of `xc` (and, in 3D, at each z of `z`) there is a
#     top line, from the upper wall up to y/c = y_top, and a bottom line, from
#     the lower wall down to y/c = y_bottom.
#   - The walls are the crossings of the line with the faces of the tag `tag`,
#     the faces of the mesh (not the exact airfoil): the top line starts at
#     the highest crossing below y_top, the bottom line at the lowest crossing
#     above y_bottom.
#   - A station without crossings (the wake, x/c > 1, or upstream, x/c < 0)
#     has both lines starting on the chord line, y/c = 0.
#   - The points are clustered towards the start of each line: from one point
#     to the next, the spacing grows by the factor `stretching`.
#
# Each part finds once, in its own cells, the cell and the reference
# coordinates of each point; a point on the boundary between parts goes to
# the first part. At each sample, every part evaluates the FE functions at its
# points (the exact FE value, for any order), and the main part gathers the
# values and appends them to the file.
#
# File layout (D = 2 or 3, N points, L lines of `npoints` points each, the
# points of line l being (l-1)*npoints+1 : l*npoints):
#
#   nodes[c, p]      coordinates of the points in the mesh (D × N)
#   normals[c, p]    unit direction of the line of the point, away from its start
#   tangents[c, p]   unit vector along the chord, from the leading edge
#   y[p]             y/c of the point
#   distance[p]      distance from the start of its line, in chords
#   line[p]          line of the point
#   found[p]         1 if the point is in the mesh, 0 otherwise (its values are NaN)
#   line_xc[l], line_z[l]  station and spanwise position (0 in 2D)
#   line_side[l]     +1 top line, -1 bottom line
#   line_wall[l]     1 if the line starts on the wall, 0 on the chord line
#   line_y0[l]       y/c of the start of the line
#   time[t]          times of the samples
#   uh[c, p, t]      velocity, components in the mesh frame
#   ph[p, t]         pressure
#
# Attributes: tag (the name of the set), wall_tag, dimension, fields, alpha
# (degrees), chord, leading_edge, npoints, stretching, y_top and y_bottom (NaN
# when absent), every. The file also reads as a `SurfaceData`.

const PROFILE_FIELDS = ("uh", "ph")

# Tolerance on the reference coordinates of a point found in a cell: a point
# that far outside the cell (relative to its size) is still taken, at the
# nearest point of the cell. It covers the round-off of the start points on
# the wall faces.
const PROFILE_REF_TOL = 1e-6

"""
    ProfileLines(; xc, α, y_top=0.1, y_bottom=-y_top, npoints=100, stretching=1.05,
                 z=nothing, chord=1.0, leading_edge=[0.0, 0.0], tag="airfoil",
                 fields=["uh"], every=1, name="profiles")

Lines normal to the chord of an airfoil on which the solver samples the fields
during the run, given to `ExportParameters(profiles=[...])`. Each set of lines
is written to `<surface_dir>/<name>.h5`; read it with [`ProfileData`](@ref).

Positions are in the chord frame (as `chord_frame`): `x/c` along the chord
from `leading_edge`, `y/c` normal to it, positive on the upper side.

- `xc`: the stations x/c. On the airfoil (crossing the wall faces of `tag`),
  a top line goes from the upper wall up to `y_top`, and a bottom line from
  the lower wall down to `y_bottom`. Elsewhere (the wake, x/c > 1, or
  upstream), both lines start on the chord line, y/c = 0.
- `α`: angle of attack of the airfoil in the mesh, in degrees (the same as for
  `airfoil_surface`); 0 when the airfoil lies along x and the inflow is
  rotated instead.
- `y_top`, `y_bottom`: ends of the lines, y/c. `nothing` leaves out the top or
  the bottom lines.
- `npoints`: points per line, the first at its start. `stretching`: ratio of
  two consecutive spacings, from the start of the line (1: uniform).
- `z`: spanwise positions of the lines (3D). `nothing`: the z of the nodes of
  the wall faces, i.e. the spanwise planes of an extruded mesh.
- `chord`, `leading_edge`: chord length and leading edge (x, y) in the mesh.
- `fields`: `"uh"` (velocity) and/or `"ph"` (pressure).
- `every`: sample every `every` time steps.
"""
@with_kw struct ProfileLines
    name::String = "profiles"
    xc::Vector{Float64}
    α::Float64
    y_top::Union{Nothing,Float64} = 0.1
    y_bottom::Union{Nothing,Float64} = y_top === nothing ? nothing : -y_top
    npoints::Int = 100
    stretching::Float64 = 1.05
    z::Union{Nothing,Vector{Float64}} = nothing
    chord::Float64 = 1.0
    leading_edge::Vector{Float64} = [0.0, 0.0]
    tag::String = "airfoil"
    fields::Vector{String} = ["uh"]
    every::Int = 1
    @assert !isempty(name) && name == basename(name) "ProfileLines: name must be a file name, got \"$name\""
    @assert !isempty(xc) "ProfileLines: xc is empty"
    @assert y_top !== nothing || y_bottom !== nothing "ProfileLines: give y_top, y_bottom or both"
    @assert y_top === nothing || y_top > 0 "ProfileLines: y_top must be above the chord line (> 0)"
    @assert y_bottom === nothing || y_bottom < 0 "ProfileLines: y_bottom must be below the chord line (< 0)"
    @assert npoints >= 2 "ProfileLines: npoints must be >= 2"
    @assert stretching > 0 "ProfileLines: stretching must be > 0"
    @assert z === nothing || !isempty(z) "ProfileLines: z is empty"
    @assert chord > 0 "ProfileLines: chord must be > 0"
    @assert length(leading_edge) == 2 "ProfileLines: leading_edge is (x, y)"
    @assert !isempty(fields) && all(in(PROFILE_FIELDS), fields) "ProfileLines: fields must be among $PROFILE_FIELDS"
    @assert every >= 1 "ProfileLines: every must be >= 1"
end

# ─────────────────────────────────────────────────────────────────────────────
# Chord frame

# Unit vectors, in the xy plane of the mesh, along the chord (t) and normal to
# it towards the upper side (n).
chord_vectors(α::Real) = ((cosd(α), -sind(α)), (sind(α), cosd(α)))

# (x/c, y/c, z) of a mesh point (z = 0 in 2D).
function chord_coordinates(spec::ProfileLines, x)
    dx, dy = x[1] - spec.leading_edge[1], x[2] - spec.leading_edge[2]
    (tx, ty), (nx, ny) = chord_vectors(spec.α)
    return ((dx * tx + dy * ty) / spec.chord, (dx * nx + dy * ny) / spec.chord, length(x) == 3 ? x[3] : 0.0)
end

# Mesh coordinates of the point (x/c, y/c) = (ξ, η) at z, as D numbers.
function mesh_coordinates(spec::ProfileLines, ξ, η, z, D::Int)
    (tx, ty), (nx, ny) = chord_vectors(spec.α)
    x = spec.leading_edge[1] + spec.chord * (ξ * tx + η * nx)
    y = spec.leading_edge[2] + spec.chord * (ξ * ty + η * ny)
    return D == 2 ? (x, y) : (x, y, z)
end

# Positions of `n` points on [0, 1], from 0 to 1, the spacing growing by `r`.
function line_fractions(n::Int, r::Float64)
    r == 1 && return collect(range(0.0, 1.0; length=n))
    return [(r^k - 1) / (r^(n - 1) - 1) for k in 0:n-1]
end

# ─────────────────────────────────────────────────────────────────────────────
# Lines: where they cross the wall

# Sorted values within [lo, hi], with a round-off margin.
value_range(sorted, lo, hi) =
    searchsortedfirst(sorted, lo - 1e-12 * max(1.0, abs(lo))):searchsortedlast(sorted, hi + 1e-12 * max(1.0, abs(hi)))

# z of the nodes of the faces of `tag`, merged within round-off: the spanwise
# planes of an extruded mesh. Collective; the same on every part.
function wall_z_planes(model, tag::AbstractString)
    Γ = BoundaryTriangulation(model; tags=tag)
    local_z = map(local_views(Γ)) do trian
        unique!(sort!(Float64[x[3] for face in get_cell_coordinates(trian) for x in face]))
    end
    z = map(gather(local_z; destination=:all)) do part_z
        all_z = sort!(reduce(vcat, part_z; init=Float64[]))
        isempty(all_z) && error("profile lines: no faces with tag $tag")
        tol = 1e-9 * max(1.0, all_z[end] - all_z[1])
        merged = [all_z[1]]
        for v in all_z
            v - merged[end] > tol && push!(merged, v)
        end
        merged
    end
    return PartitionedArrays.getany(z)
end

# Crossings of the lines x/c = xsorted[i] (and z = zsorted[k] in 3D) with a
# straight segment or a triangle of a wall face, of chord coordinates
# (ξ, η, z): `record(i, k, η)` for each crossing, i and k in sorted order.
function segment_crossings(record, a, b, xsorted)
    lo, hi = minmax(a[1], b[1])
    hi - lo > 1e-12 * max(1.0, abs(hi)) || return # along the lines
    for i in value_range(xsorted, lo, hi)
        t = clamp((xsorted[i] - a[1]) / (b[1] - a[1]), 0.0, 1.0)
        record(i, 1, a[2] + t * (b[2] - a[2]))
    end
end

function triangle_crossings(record, a, b, c, xsorted, zsorted)
    # The triangle projected on the (ξ, z) plane, where each line is a point.
    e1ξ, e1z, e2ξ, e2z = b[1] - a[1], b[3] - a[3], c[1] - a[1], c[3] - a[3]
    det = e1ξ * e2z - e2ξ * e1z
    abs(det) > 1e-12 * max(abs(e1ξ), abs(e1z), abs(e2ξ), abs(e2z))^2 || return # along the lines
    ξlo, ξhi = extrema((a[1], b[1], c[1]))
    zlo, zhi = extrema((a[3], b[3], c[3]))
    for i in value_range(xsorted, ξlo, ξhi), k in value_range(zsorted, zlo, zhi)
        rξ, rz = xsorted[i] - a[1], zsorted[k] - a[3]
        λ2 = (rξ * e2z - e2ξ * rz) / det
        λ3 = (e1ξ * rz - rξ * e1z) / det
        (λ2 >= -1e-10 && λ3 >= -1e-10 && λ2 + λ3 <= 1 + 1e-10) || continue
        record(i, k, a[2] + λ2 * (b[2] - a[2]) + λ3 * (c[2] - a[2]))
    end
end

"""
    wall_crossings(model, spec, zs) -> (; top, bottom, highest, lowest)

Collective. For each station x/c of `spec` (rows) and position z of `zs`
(columns): the highest crossing of the wall below `y_top` (`top`, -Inf if
none), the lowest above `y_bottom` (`bottom`, Inf if none), and the highest
and lowest of all crossings. The same on every part.
"""
function wall_crossings(model, spec::ProfileLines, zs::Vector{Float64})
    D = num_cell_dims(model)
    ns, nz = length(spec.xc), length(zs)
    xorder, zorder = sortperm(spec.xc), sortperm(zs)
    xsorted, zsorted = spec.xc[xorder], zs[zorder]
    y_top, y_bottom = something(spec.y_top, Inf), something(spec.y_bottom, -Inf)
    Γ = BoundaryTriangulation(model; tags=spec.tag)

    local_crossings = map(local_views(Γ)) do trian
        top, bottom = fill(-Inf, ns, nz), fill(Inf, ns, nz)
        highest, lowest = fill(-Inf, ns, nz), fill(Inf, ns, nz)
        function record(i, k, η)
            s, kz = xorder[i], zorder[k]
            highest[s, kz] = max(highest[s, kz], η)
            lowest[s, kz] = min(lowest[s, kz], η)
            η <= y_top && (top[s, kz] = max(top[s, kz], η))
            η >= y_bottom && (bottom[s, kz] = min(bottom[s, kz], η))
        end
        for face in get_cell_coordinates(trian)
            q = [chord_coordinates(spec, x) for x in face]
            if D == 2
                length(q) == 2 || error("profile lines: the faces of $(spec.tag) must be straight segments (linear mesh)")
                segment_crossings(record, q[1], q[2], xsorted)
            elseif length(q) == 3
                triangle_crossings(record, q[1], q[2], q[3], xsorted, zsorted)
            elseif length(q) == 4
                # Any three of the four nodes: the four triangles cover the
                # quadrilateral, whatever the order of its nodes.
                for (i, j, k) in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
                    triangle_crossings(record, q[i], q[j], q[k], xsorted, zsorted)
                end
            else
                error("profile lines: the faces of $(spec.tag) must be triangles or quadrilaterals (linear mesh)")
            end
        end
        vcat(vec(top), vec(bottom), vec(highest), vec(lowest))
    end

    n = ns * nz
    reduced = map(gather(local_crossings; destination=:all)) do part_values
        top, bottom, highest, lowest = fill(-Inf, n), fill(Inf, n), fill(-Inf, n), fill(Inf, n)
        for v in part_values
            top .= max.(top, view(v, 1:n))
            bottom .= min.(bottom, view(v, n+1:2n))
            highest .= max.(highest, view(v, 2n+1:3n))
            lowest .= min.(lowest, view(v, 3n+1:4n))
        end
        (; top=reshape(top, ns, nz), bottom=reshape(bottom, ns, nz),
            highest=reshape(highest, ns, nz), lowest=reshape(lowest, ns, nz))
    end
    return PartitionedArrays.getany(reduced)
end

"""
    profile_lines(spec, zs, crossings) -> (; xc, z, side, wall, y0, y1)

The lines of `spec`, one entry per line: station, spanwise position, side (+1
top, -1 bottom), whether it starts on the wall, and its start and end y/c.
Ordered by station, then side (top first), then z.
"""
function profile_lines(spec::ProfileLines, zs::Vector{Float64}, crossings)
    xc, z, side, wall, y0, y1 = Float64[], Float64[], Int8[], Bool[], Float64[], Float64[]
    sides = Int8[]
    spec.y_top === nothing || push!(sides, 1)
    spec.y_bottom === nothing || push!(sides, -1)
    for s in eachindex(spec.xc), sd in sides, k in eachindex(zs)
        at = "ProfileLines $(spec.name): x/c = $(spec.xc[s])" * (length(zs) > 1 || zs[1] != 0 ? ", z = $(zs[k])" : "")
        if sd == 1
            start, stop, other = crossings.top[s, k], spec.y_top, crossings.highest[s, k]
            other > start && error("$at: the wall crosses the line at y/c = $other, above y_top = $stop: raise y_top")
        else
            start, stop, other = crossings.bottom[s, k], spec.y_bottom, crossings.lowest[s, k]
            other < start && error("$at: the wall crosses the line at y/c = $other, below y_bottom = $stop: lower y_bottom")
        end
        on_wall = isfinite(start)
        on_wall || (start = 0.0) # no crossing: the wake or upstream
        push!(xc, spec.xc[s]); push!(z, zs[k]); push!(side, sd); push!(wall, on_wall)
        push!(y0, start); push!(y1, stop)
    end
    return (; xc, z, side, wall, y0, y1)
end

"""
    line_points(spec, lines, D) -> (; X, y, distance, line, normals, tangents)

The points of the lines: coordinates in the mesh (D × N), y/c, distance from
the start of the line (in chords), line, direction of the line and of the
chord.
"""
function line_points(spec::ProfileLines, lines, D::Int)
    n = spec.npoints
    σ = line_fractions(n, spec.stretching)
    L = length(lines.xc)
    N = L * n
    X, normals, tangents = zeros(D, N), zeros(D, N), zeros(D, N)
    y, distance, line = zeros(N), zeros(N), zeros(Int32, N)
    (tx, ty), (nx, ny) = chord_vectors(spec.α)
    for l in 1:L, j in 1:n
        p = (l - 1) * n + j
        η = lines.y0[l] + (lines.y1[l] - lines.y0[l]) * σ[j]
        X[:, p] .= mesh_coordinates(spec, lines.xc[l], η, lines.z[l], D)
        y[p] = η
        distance[p] = abs(η - lines.y0[l])
        line[p] = l
        normals[1, p], normals[2, p] = lines.side[l] * nx, lines.side[l] * ny
        tangents[1, p], tangents[2, p] = tx, ty
    end
    return (; X, y, distance, line, normals, tangents)
end

# ─────────────────────────────────────────────────────────────────────────────
# Points: the cell and the reference coordinates of each point

# Geometry of a cell type: :ncube (multilinear, nodes in lexicographic order)
# or :simplex (affine). Higher-order geometries are not supported.
function geometry_kind(reffe, D::Int)
    p = get_polytope(reffe)
    nodes = get_node_coordinates(reffe)
    if is_n_cube(p) && length(nodes) == 2^D &&
       all(a -> Tuple(nodes[a]) == ntuple(d -> Float64(((a - 1) >> (d - 1)) & 1), D), 1:2^D)
        return :ncube
    elseif is_simplex(p) && length(nodes) == D + 1 &&
           all(a -> Tuple(nodes[a]) == ntuple(d -> Float64(a == d + 1), D), 1:D+1)
        return :simplex
    end
    error("profile lines: cells of type $p with $(length(nodes)) nodes are not supported (linear meshes only)")
end

# The geometry map of a cell of nodes Xc at the reference point ξ, and its
# Jacobian J[i, k] = ∂x_i/∂ξ_k.
function geometry_map(kind::Symbol, Xc, ξ::VectorValue{D,Float64}) where {D}
    x = zero(VectorValue{D,Float64})
    J = zero(TensorValue{D,D,Float64})
    if kind === :ncube
        for a in 1:2^D
            f = ntuple(d -> isodd((a - 1) >> (d - 1)) ? ξ[d] : 1 - ξ[d], Val(D))
            s = ntuple(d -> isodd((a - 1) >> (d - 1)) ? 1.0 : -1.0, Val(D))
            dN = VectorValue(ntuple(k -> s[k] * prod(ntuple(d -> d == k ? 1.0 : f[d], Val(D))), Val(D)))
            x += prod(f) * Xc[a]
            J += outer(Xc[a], dN)
        end
    else
        x = Xc[1]
        for d in 1:D
            e = Xc[d+1] - Xc[1]
            x += ξ[d] * e
            J += outer(e, VectorValue(ntuple(k -> Float64(k == d), Val(D))))
        end
    end
    return x, J
end

# How far ξ is outside the reference cell (≤ 0 inside).
outside_distance(kind::Symbol, ξ::VectorValue{D}) where {D} = kind === :ncube ?
    maximum(d -> max(-ξ[d], ξ[d] - 1), 1:D) : max(maximum(d -> -ξ[d], 1:D), sum(ξ) - 1)

# The nearest point of the reference cell to ξ, for ξ outside by round-off.
function clamp_reference(kind::Symbol, ξ::VectorValue{D,Float64}) where {D}
    kind === :ncube && return VectorValue(ntuple(d -> clamp(ξ[d], 0.0, 1.0), Val(D)))
    ξ = VectorValue(ntuple(d -> max(ξ[d], 0.0), Val(D)))
    s = sum(ξ)
    return s > 1 ? ξ / s : ξ
end

# Reference coordinates of x in the cell of nodes Xc, by Newton's method.
# Returns (ξ, converged). The steps stall at the round-off of ξ, about
# eps |x| / h: ~1e-12 in the wall cells of an airfoil mesh (h ~ 1e-5). The
# convergence is quadratic, so after a step below 1e-9 the error of ξ is at
# round-off level.
function reference_coordinates(kind::Symbol, Xc, x::VectorValue{D,Float64}) where {D}
    ξ = VectorValue(ntuple(_ -> kind === :ncube ? 0.5 : 1 / (D + 1), Val(D)))
    for _ in 1:30
        xξ, J = geometry_map(kind, Xc, ξ)
        detJ = det(J)
        (isfinite(detJ) && detJ != 0) || return ξ, false
        Δ = inv(J) ⋅ (x - xξ)
        ξ += Δ
        norm(Δ) <= 1e-9 && return ξ, true
        norm(ξ) > 1e3 && return ξ, false # diverging: far from this cell
    end
    return ξ, false
end

# The points of `points` in the own cells of a part: the cell with the
# smallest outside distance (≤ PROFILE_REF_TOL) for each point found.
function points_in_own_cells(m, ids, points::Vector{VectorValue{D,Float64}}, tree) where {D}
    grid = get_grid(m)
    kinds = [geometry_kind(r, D) for r in get_reffes(grid)]
    cell_type = get_cell_type(grid)
    coords = get_cell_coordinates(grid)
    cache = array_cache(coords)
    N = length(points)
    best = fill(Inf, N)
    best_cell = zeros(Int32, N)
    best_ξ = Vector{VectorValue{D,Float64}}(undef, N)
    for cell in own_to_local(ids)
        Xc = getindex!(cache, coords, cell)
        lo = VectorValue(ntuple(d -> minimum(x -> x[d], Xc), Val(D)))
        hi = VectorValue(ntuple(d -> maximum(x -> x[d], Xc), Val(D)))
        tol = 2 * PROFILE_REF_TOL * maximum(Tuple(hi - lo))
        center = 0.5 * (lo + hi)
        kind = kinds[cell_type[cell]]
        for p in inrange(tree, collect(Tuple(center)), 0.5 * norm(hi - lo) + 2tol)
            x = points[p]
            all(d -> lo[d] - tol <= x[d] <= hi[d] + tol, 1:D) || continue
            ξ, converged = reference_coordinates(kind, Xc, x)
            converged || continue
            dist = outside_distance(kind, ξ)
            if dist <= PROFILE_REF_TOL && dist < best[p]
                best[p], best_cell[p], best_ξ[p] = dist, cell, clamp_reference(kind, ξ)
            end
        end
    end
    found = Int32.(findall(isfinite, best))
    return found, best_cell[found], best_ξ[found]
end

"""
    locate_points(parts, model, X) -> (cells, xi, pids, missing)

Collective. Finds the points of the columns of `X` in the own cells of the
parts; a point found by several parts goes to the first. Per part: the cells
holding points (local ids), the reference coordinates of the points in each of
these cells, and the points in the same order (flat). `missing`: the points
found by no part.
"""
locate_points(parts, model, X::Matrix{Float64}) = locate_points(parts, model, X, Val(size(X, 1)))

function locate_points(parts, model, X::Matrix{Float64}, ::Val{D}) where {D}
    N = size(X, 2)
    points = [VectorValue{D,Float64}(ntuple(c -> X[c, p], Val(D))) for p in 1:N]
    tree = KDTree(X)
    local_found = map(local_views(model), partition(get_cell_gids(model))) do m, ids
        points_in_own_cells(m, ids, points, tree)
    end
    found_ids = map(first, local_found)
    located = map(parts, local_found, gather(found_ids; destination=:all)) do part, (ids, cells, ξs), all_ids
        owner = zeros(Int32, N)
        for (q, q_ids) in enumerate(all_ids), p in q_ids
            owner[p] == 0 && (owner[p] = q)
        end
        keep = findall(i -> owner[ids[i]] == part, eachindex(ids))
        keep = keep[sortperm(cells[keep])]
        cell_list = Int32[]
        cell_ξ = Vector{VectorValue{D,Float64}}[]
        for i in keep
            if isempty(cell_list) || cell_list[end] != cells[i]
                push!(cell_list, cells[i])
                push!(cell_ξ, VectorValue{D,Float64}[])
            end
            push!(cell_ξ[end], ξs[i])
        end
        cell_list, cell_ξ, ids[keep], findall(iszero, owner)
    end
    cells, xi, pids, missing = tuple_of_arrays(located)
    return cells, xi, pids, PartitionedArrays.getany(missing)
end

# ─────────────────────────────────────────────────────────────────────────────
# Export

"""
    ProfileExporter

The profile lines of a [`ProfileLines`](@ref), built once by
`initialize_profiles`; `write_profile_step!` appends one sample to its file.
"""
struct ProfileExporter{Tc,Tx,Tp,Tg}
    spec::ProfileLines
    file::String
    D::Int
    npoints::Int    # number of points of all lines
    nlines::Int
    nmissing::Int   # points outside the mesh
    cells::Tc       # per part: the own cells holding points
    xi::Tx          # per part: reference coordinates of the points of each of these cells
    pids::Tp        # per part: the points, in the order of evaluation
    gids::Tg        # gathered on the main part: the points of each part
end

"""
    ProfileExporter(problem, spec::ProfileLines; dir, restart_time=nothing)

Collective. Builds the lines of `spec`, locates their points and writes the
file `<dir>/<spec.name>.h5` with the geometry and empty, extendible datasets
for the time and the fields. When restarting from a checkpoint at
`restart_time`, an existing file of the same points is continued instead: the
samples after `restart_time` are dropped.
"""
function ProfileExporter(problem::FEProblem, spec::ProfileLines; dir::AbstractString,
    restart_time::Union{Nothing,Float64}=nothing)
    (; model, parts) = problem
    D = num_cell_dims(model)
    zs = D == 2 ? [0.0] : spec.z === nothing ? wall_z_planes(model, spec.tag) : copy(spec.z)
    lines = profile_lines(spec, zs, wall_crossings(model, spec, zs))
    pts = line_points(spec, lines, D)
    cells, xi, pids, missing = locate_points(parts, model, pts.X)
    N = size(pts.X, 2)
    e = ProfileExporter(spec, joinpath(dir, "$(spec.name).h5"), D, N, length(lines.xc), length(missing),
        cells, xi, pids, gather(pids))

    found = ones(Int8, N)
    found[missing] .= 0
    map_main(parts) do _
        if restart_time !== nothing && isfile(e.file)
            continue_profile_file(e, pts.X, restart_time)
        else
            create_profile_file(e, lines, pts, found)
        end
    end

    nwall = count(lines.wall)
    @info "Profile lines $(spec.name): $(e.nlines) lines ($nwall from the wall, $(e.nlines - nwall) from the chord line) " *
          "of $(spec.npoints) points, $(spec.fields) every $(spec.every) steps, " *
          "$(round(N * sum(f -> f == "uh" ? D : 1, spec.fields) * 8 / 1024; digits=1)) KiB per sample, file $(e.file)"
    if !isempty(missing)
        shown = join(["(x/c, y/c, z) = $(round.(chord_coordinates(spec, pts.X[:, p]); digits=5))" for p in first(missing, 5)], ", ")
        @warn "Profile lines $(spec.name): $(length(missing)) of $N points are outside the mesh (NaN in the file), e.g. $shown"
    end
    return e
end

function create_profile_file(e::ProfileExporter, lines, pts, found)
    (; spec, D) = e
    N = e.npoints
    h5open(e.file, "w") do f
        f["nodes"] = pts.X
        f["normals"] = pts.normals
        f["tangents"] = pts.tangents
        f["y"] = pts.y
        f["distance"] = pts.distance
        f["line"] = pts.line
        f["found"] = found
        f["line_xc"] = lines.xc
        f["line_z"] = lines.z
        f["line_side"] = lines.side
        f["line_wall"] = Int8.(lines.wall)
        f["line_y0"] = lines.y0
        attrs = HDF5.attributes(f)
        attrs["tag"] = spec.name
        attrs["wall_tag"] = spec.tag
        attrs["dimension"] = D
        attrs["fields"] = join(spec.fields, ",")
        attrs["alpha"] = spec.α
        attrs["chord"] = spec.chord
        attrs["leading_edge"] = spec.leading_edge
        attrs["npoints"] = spec.npoints
        attrs["stretching"] = spec.stretching
        attrs["y_top"] = something(spec.y_top, NaN)
        attrs["y_bottom"] = something(spec.y_bottom, NaN)
        attrs["every"] = spec.every
        create_dataset(f, "time", Float64, dataspace((0,); max_dims=(-1,)); chunk=(1024,))
        for name in spec.fields
            dims, max_dims, chunk = name == "uh" ? ((D, N, 0), (D, N, -1), (D, N, 1)) : ((N, 0), (N, -1), (N, 1))
            create_dataset(f, name, Float64, dataspace(dims; max_dims); chunk)
        end
    end
end

# Keep the samples of an existing file up to `restart_time`, after checking
# that it holds the same points and fields.
function continue_profile_file(e::ProfileExporter, X, restart_time::Float64)
    h5open(e.file, "r+") do f
        read(f["nodes"]) == X || error("$(e.file) does not hold the points of the profile lines $(e.spec.name): move it away to restart")
        datasets = ["time"; e.spec.fields]
        all(name -> haskey(f, name), datasets) || error("$(e.file) does not hold the fields $(e.spec.fields): move it away to restart")
        keep = count(t -> t <= restart_time + 1e-9 * max(1.0, abs(restart_time)), read(f["time"]))
        for name in datasets
            ds = f[name]
            HDF5.set_extent_dims(ds, (size(ds)[1:end-1]..., keep))
        end
        @info "Profile lines $(e.spec.name): continuing $(e.file) after t = $restart_time ($keep samples kept)"
    end
end

# Cell-wise data of an FE function in the reference domain.
reference_data(f) = DomainStyle(f) == ReferenceDomain() ? get_data(f) :
                    get_data(change_domain(f, DomainStyle(f), ReferenceDomain()))

# Values of the local FE function `f` at the points of a part, `ncomp`
# components per point, in the order of the part's points.
function sample_part(f, cells, xi, ncomp::Int)
    out = Vector{Float64}(undef, ncomp * sum(length, xi; init=0))
    isempty(cells) && return out
    values = lazy_map(evaluate, lazy_map(Reindex(reference_data(f)), cells), xi)
    cache = array_cache(values)
    k = 0
    for i in eachindex(cells)
        for v in getindex!(cache, values, i)
            for c in 1:ncomp
                out[k+c] = v[c]
            end
            k += ncomp
        end
    end
    return out
end

"""
    write_profile_step!(e::ProfileExporter, t, uh, ph)

Collective. Appends the time `t` and the fields of `e` at time `t` to its file.
"""
function write_profile_step!(e::ProfileExporter, t::Float64, uh, ph)
    names = e.spec.fields
    gathered = map(names) do name
        field, ncomp = name == "uh" ? (uh, e.D) : (ph, 1)
        values = map((f, c, x) -> sample_part(f, c, x, ncomp), local_views(field), e.cells, e.xi)
        map_main(gather(values), e.gids) do part_values, part_ids
            out = fill(NaN, ncomp, e.npoints)
            for (v, ids) in zip(part_values, part_ids)
                out[:, ids] .= reshape(v, ncomp, :)
            end
            out
        end
    end
    map_main(e.gids, gathered...) do _, values...
        h5open(e.file, "r+") do f
            nt = length(f["time"]) + 1
            HDF5.set_extent_dims(f["time"], (nt,))
            f["time"][nt] = t
            for (name, v) in zip(names, values)
                ds = f[name]
                if name == "uh"
                    HDF5.set_extent_dims(ds, (e.D, e.npoints, nt))
                    ds[:, :, nt] = v
                else
                    HDF5.set_extent_dims(ds, (e.npoints, nt))
                    ds[:, nt] = vec(v)
                end
            end
        end
    end
    return nothing
end

"""
    initialize_profiles(problem, simcase; restart_time=nothing)

Collective. Builds the profile lines of `ExportParameters(profiles=...)`, one
file `<surface_dir>/<name>.h5` per [`ProfileLines`](@ref). When the run
restarts from a checkpoint at `restart_time`, the files are continued.
"""
function initialize_profiles(problem::FEProblem, simcase::SimulationCase; restart_time::Union{Nothing,Float64}=nothing)
    (; profiles, surface_dir, name_tags, export_field) = export_params(simcase)
    isempty(profiles) && return nothing
    all(p -> p isa ProfileLines, profiles) || throw(ArgumentError("ExportParameters: profiles must be a vector of ProfileLines"))
    names = [p.name for p in profiles]
    allunique(names) || throw(ArgumentError("ExportParameters: the names of the profile lines must differ, got $names"))
    clash = export_field ? intersect(names, name_tags) : String[]
    isempty(clash) || throw(ArgumentError("ExportParameters: the profile lines $clash would overwrite the surface export of the same tag"))
    map_main(_ -> mkpath(surface_dir), problem.parts)
    problem.profile_export = [ProfileExporter(problem, spec; dir=surface_dir, restart_time) for spec in profiles]
    return nothing
end

"""
    export_profiles(problem, ntime, t, uh, ph)

Collective. Appends the sample of time step `ntime`, time `t`, to the files of
the profile lines that sample at this step.
"""
function export_profiles(problem::FEProblem, ntime::Int, t::Float64, uh, ph)
    problem.profile_export === nothing && return nothing
    for e in problem.profile_export
        mod(ntime, e.spec.every) == 0 && write_profile_step!(e, t, uh, ph)
    end
    return nothing
end

# ─────────────────────────────────────────────────────────────────────────────
# Reading

"""
    ProfileData(file)

The profile lines written by the solver (see [`ProfileLines`](@ref)). The
geometry is read at once, the samples on demand:

- `d.nodes`: coordinates of the points (D × N); `d.y`: their y/c;
  `d.distance`: their distance from the start of their line, in chords;
  `d.line`: their line; `d.found`: false for the points outside the mesh;
- per line: `d.xc`, `d.z`, `d.side` (+1 top, -1 bottom), `d.wall` (starts on
  the wall, or on the chord line), `d.y0` (y/c of its start);
- `d.times`: the times of the samples.

See [`profile_statistics`](@ref), [`line_profile`](@ref) and
[`read_profile_field`](@ref).
"""
struct ProfileData
    file::String
    name::String
    D::Int
    α::Float64
    chord::Float64
    fields::Vector{String}
    npoints::Int
    nodes::Matrix{Float64}
    y::Vector{Float64}
    distance::Vector{Float64}
    line::Vector{Int32}
    found::BitVector
    xc::Vector{Float64}
    z::Vector{Float64}
    side::Vector{Int8}
    wall::BitVector
    y0::Vector{Float64}
    times::Vector{Float64}
end

function ProfileData(file::AbstractString)
    h5open(file) do f
        a = HDF5.attributes(f)
        ProfileData(abspath(file), read(a["tag"]), read(a["dimension"]), read(a["alpha"]), read(a["chord"]),
            String.(split(read(a["fields"]), ",")), read(a["npoints"]), read(f["nodes"]), read(f["y"]),
            read(f["distance"]), read(f["line"]), read(f["found"]) .== 1, read(f["line_xc"]), read(f["line_z"]),
            read(f["line_side"]), read(f["line_wall"]) .== 1, read(f["line_y0"]), read(f["time"]))
    end
end

Base.show(io::IO, d::ProfileData) = print(io, "ProfileData($(d.name): $(length(d.xc)) lines of $(d.npoints) points, ",
    "D=$(d.D), $(length(d.times)) samples, fields $(d.fields))")

# Velocity components in the chord frame: along the chord, normal to it (towards
# the upper side), and w in 3D.
function chord_components(u::AbstractMatrix, α::Real)
    (tx, ty), (nx, ny) = chord_vectors(α)
    v = copy(u)
    v[1, :] .= tx .* u[1, :] .+ ty .* u[2, :]
    v[2, :] .= nx .* u[1, :] .+ ny .* u[2, :]
    return v
end

"""
    read_profile_field(d::ProfileData, name, k)

Field `name` at the sample `k`: the velocity in the chord frame (along the
chord, normal to it, w), D × N; or the pressure, a vector of N.
"""
function read_profile_field(d::ProfileData, name::AbstractString, k::Integer)
    name in d.fields || throw(ArgumentError("$(d.file) does not hold the field $name"))
    h5open(d.file) do f
        name == "uh" ? chord_components(f["uh"][:, :, k], d.α) : f["ph"][:, k]
    end
end

"""
    profile_statistics(d::ProfileData; from=-Inf, to=Inf)

Statistics over the samples with `from ≤ t ≤ to`, read one at a time
(Welford). Returns a named tuple:

- `mean`: mean velocity in the chord frame (u along the chord, v normal to
  it, w), D × N;
- `stress`: the Reynolds stresses (sample covariances), one row per component
  of `components`: uu, vv, uv in 2D; uu, vv, ww, uv, uw, vw in 3D;
- `p_mean`: the mean pressure (N), when the pressure is exported;
- `nsamples`, `times`: the samples used.

Points outside the mesh are NaN. Use [`line_profile`](@ref) to extract a line.
"""
function profile_statistics(d::ProfileData; from::Real=-Inf, to::Real=Inf)
    steps = findall(t -> from <= t <= to, d.times)
    isempty(steps) && throw(ArgumentError("no samples between t = $from and t = $to"))
    D, N = d.D, size(d.nodes, 2)
    components = D == 2 ? ("uu", "vv", "uv") : ("uu", "vv", "ww", "uv", "uw", "vw")
    pairs = D == 2 ? ((1, 1), (2, 2), (1, 2)) : ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))
    has_u, has_p = "uh" in d.fields, "ph" in d.fields
    mean = has_u ? zeros(D, N) : nothing
    m2 = has_u ? zeros(length(pairs), N) : nothing
    p_mean = has_p ? zeros(N) : nothing
    h5open(d.file) do f
        for (n, k) in enumerate(steps)
            if has_u
                u = chord_components(f["uh"][:, :, k], d.α)
                δ = u .- mean
                mean .+= δ ./ n
                for (r, (i, j)) in enumerate(pairs)
                    @views m2[r, :] .+= δ[i, :] .* (u[j, :] .- mean[j, :])
                end
            end
            has_p && (p_mean .+= (f["ph"][:, k] .- p_mean) ./ n)
        end
    end
    stress = has_u ? m2 ./ max(length(steps) - 1, 1) : nothing
    return (; mean, stress, p_mean, components, nsamples=length(steps), times=d.times[steps])
end

"""
    line_profile(d::ProfileData, values, xc; side=:top, z=nothing)

The `values` (one column per point, as `mean` and `stress` of
[`profile_statistics`](@ref), or a vector) on the line at the station nearest
to `xc` on `side` (`:top` or `:bottom`): at the spanwise position nearest to
`z`, or averaged over all the z of the station (`z = nothing`), leaving out
the points outside the mesh. Returns `(; xc, z, y, distance, values)`: the
station and spanwise positions used, y/c of the points, their distance from
the start of the line (in chords), and the values, one column per point.
"""
function line_profile(d::ProfileData, values::AbstractVecOrMat, xc::Real; side::Symbol=:top, z::Union{Nothing,Real}=nothing)
    side in (:top, :bottom) || throw(ArgumentError("side must be :top or :bottom, got $side"))
    lines = findall(==(side == :top ? 1 : -1), d.side)
    isempty(lines) && throw(ArgumentError("$(d.file) has no $side lines"))
    x0 = d.xc[lines[argmin(abs.(d.xc[lines] .- xc))]]
    lines = filter(l -> d.xc[l] == x0, lines)
    z === nothing || (lines = [lines[argmin(abs.(d.z[lines] .- z))]])

    n = d.npoints
    V = values isa AbstractVector ? reshape(values, 1, :) : values
    acc, count = zeros(size(V, 1), n), zeros(Int, n)
    y, distance = zeros(n), zeros(n)
    for l in lines, j in 1:n
        p = (l - 1) * n + j
        y[j] += d.y[p] / length(lines)
        distance[j] += d.distance[p] / length(lines)
        col = view(V, :, p)
        all(isfinite, col) || continue
        acc[:, j] .+= col
        count[j] += 1
    end
    v = acc ./ count' # NaN where no line has the point
    return (; xc=x0, z=d.z[lines], y, distance, values=values isa AbstractVector ? vec(v) : v)
end
