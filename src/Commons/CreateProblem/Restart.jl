# Restart from a CSV file: the velocity and the pressure of an earlier
# solution at scattered points (a ParaView export of a run, a 2D run, a RANS
# solution), evaluated at the nodes of the new mesh. The points are searched
# with a KD-tree: the exact nearest points, as an exhaustive search, faster.
# Two methods:
#
# - :nearest (default): the values of the nearest point of the file. Never
#   outside the range of the data; a staircase where the file is coarser than
#   the mesh.
# - :linear: a weighted least-squares plane through the k nearest points
#   (8 in 2D, 12 in 3D), exact for a linear field. Used only where it
#   interpolates: where the points are nearly on a line (on a plane in 3D)
#   and the node is off it, as between the lines of a boundary-layer mesh, or
#   the node is outside its points, the nearest point instead. The plane is
#   always clamped to the range of its points: no overshoot.

const RESTART_METHODS = (:nearest, :linear)

# :linear: the node is inside its points when it is within this many standard
# deviations of their centroid, in every direction (Mahalanobis distance).
const RESTART_MAX_EXTRAPOLATION = 2.0

# The column of `df` named `name`, case ignored, or nothing.
function restart_column(df::DataFrame, name::AbstractString)
  i = findfirst(c -> lowercase(c) == lowercase(name), names(df))
  return i === nothing ? nothing : names(df)[i]
end

# The components of the vector `name`: name_0, name_1 (name_2), or name:0,
# name:1 (name:2) as ParaView writes them; nothing without the first two.
function restart_vector_columns(df::DataFrame, name::AbstractString)
  for sep in ("_", ":")
    cs = [restart_column(df, "$name$sep$i") for i in 0:2]
    (cs[1] === nothing || cs[2] === nothing) && continue
    return String[c for c in cs if c !== nothing]
  end
  return nothing
end

# The coordinates: x, y (z), or Points_0, Points_1 (Points_2), Points:0, ...,
# Point_0, ...
function restart_coordinate_columns(df::DataFrame, file)
  cs = [restart_column(df, c) for c in ("x", "y", "z")]
  cs[1] === nothing || cs[2] === nothing || return String[c for c in cs if c !== nothing]
  for name in ("Points", "Point")
    cs = restart_vector_columns(df, name)
    cs === nothing || return cs
  end
  error("$file: no coordinates x, y (z) or Points_0, Points_1 (Points_2); columns: $(names(df))")
end

# The velocity columns and the name of the velocity. `velocity`: a name, "uh"
# for uh_0, uh_1, uh_2 or uh:0, ..., or the names of the components; "": uh,
# else uh_avg, else u (u_0, ... or U:0, ...), else the columns u, v (w).
function restart_velocity_columns(df::DataFrame, file, velocity)
  if velocity isa AbstractVector
    2 <= length(velocity) <= 3 || error("restart_velocity: 2 or 3 column names")
    cs = [restart_column(df, c) for c in velocity]
    any(isnothing, cs) && error("$file: no columns $(join(velocity, ", ")); columns: $(names(df))")
    return String.(cs), join(velocity, ", ")
  elseif !isempty(velocity)
    cs = restart_vector_columns(df, velocity)
    cs === nothing && error("$file: no columns $(velocity)_0, $(velocity)_1 or $velocity:0, $velocity:1; columns: $(names(df))")
    return cs, velocity
  end
  for name in ("uh", "uh_avg", "u")
    cs = restart_vector_columns(df, name)
    cs === nothing || return cs, name
  end
  cs = [restart_column(df, c) for c in ("u", "v", "w")]
  cs[1] === nothing || cs[2] === nothing || return String[c for c in cs if c !== nothing], "u"
  error("$file: no velocity uh_0, uh_1, uh_avg_0, uh_avg_1 or u, v; give the columns with " *
        "InitialParameters(restartfile; restart_velocity=...); columns: $(names(df))")
end

# The pressure column, or nothing (p = 0). `pressure` = "": ph_avg with the
# average velocity, ph otherwise, else the other one, else p or pressure.
function restart_pressure_column(df::DataFrame, file, pressure, velocity_name)
  if !isempty(pressure)
    c = restart_column(df, pressure)
    c === nothing && error("$file: no column $pressure; columns: $(names(df))")
    return c
  end
  paired = endswith(lowercase(velocity_name), "_avg") ? ("ph_avg", "ph") : ("ph", "ph_avg")
  for name in (paired..., "p", "pressure")
    c = restart_column(df, name)
    c === nothing || return c
  end
  return nothing
end

function restart_column_values(df::DataFrame, c, file)
  v = df[!, c]
  nonmissingtype(eltype(v)) <: Real || error("$file: the column $c is not numeric")
  return Float64[ismissing(a) ? NaN : a for a in v]
end

# The points of X to keep for :linear: a point repeated (an export cell by
# cell, the parts of a parallel run) once, the first.
function restart_distinct_points(X::Matrix{Float64})
  extent = maximum(maximum(view(X, m, :)) - minimum(view(X, m, :)) for m in axes(X, 1))
  tol = 1e-12 * max(extent, eps())
  tree = KDTree(X)
  keep = trues(size(X, 2))
  for i in axes(X, 2)
    keep[i] || continue
    for j in inrange(tree, X[:, i], tol)
      j > i && (keep[j] = false)
    end
  end
  return keep
end


"""
    RestartData(file, D; velocity="", pressure="", method=:nearest)
    RestartData(df::DataFrame, D; velocity="", pressure="", method=:nearest, file="DataFrame")

The points of a restart file for a case of dimension `D`, with their velocity
and pressure. The columns are found by name, case ignored:

- coordinates: `x, y (z)`, or `Points_0, Points_1 (Points_2)`, `Points:0, ...`
  (ParaView), `Point_0, ...`;
- `velocity`: a name, e.g. `"uh_avg"` for `uh_avg_0, uh_avg_1 (uh_avg_2)` or
  `uh_avg:0, ...`, or the names of the components, e.g. `["u", "v", "w"]`.
  Empty: `uh`, else `uh_avg`, else `u`, else the columns `u, v (w)`. Without
  a third component, w = 0;
- `pressure`: the name of the column. Empty: `ph_avg` with an average velocity
  (`..._avg`), `ph` otherwise, else the other of the two, else `p` or
  `pressure`. No pressure column: p = 0.

Rows with a value that is not finite or missing, and the points outside the
mesh in a ParaView "Plot Over Line" export (`vtkValidPointMask = 0`), are
dropped. A point is looked up with (x, y, z) if the file is 3D (z not
constant) and the case too, with (x, y) otherwise: a 2D solution starts a 3D
simulation, the same at every z.

`method`, the value at a node:

- `:nearest`: the values of the nearest point of the file;
- `:linear`: a weighted least-squares plane through the nearest points (8 in
  2D, 12 in 3D), exact for a linear field, clamped to the range of the
  points. Where the plane would extrapolate (the node more than
  $RESTART_MAX_EXTRAPOLATION standard deviations from the centroid of its
  points in some direction, as between the lines of points of a
  boundary-layer mesh), the nearest point instead. A point repeated in the
  file counts once. [`restart_summary`](@ref) gives how often each case
  happened.

The points are searched with a KD-tree, which finds the exact nearest points.
"""
struct RestartData{T}
  file::String
  used::String                       # the columns read
  method::Symbol                     # :nearest or :linear
  tree::T                            # KDTree of the points, s coordinates
  s::Int                             # 2: looked up with (x, y); 3: with (x, y, z)
  X::Matrix{Float64}                 # s × N, the points (:linear; s × 0 for :nearest)
  U::Matrix{Float64}                 # 3 × N: u, v, w
  p::Union{Nothing,Vector{Float64}}
  counts::Vector{Int}                # :linear evaluations: plane, nearest point, plane clamped
end

RestartData(file::AbstractString, D::Integer; velocity="", pressure="", method::Symbol=:nearest) =
  RestartData(DataFrame(CSV.File(file)), D; velocity, pressure, method, file)

function RestartData(df::DataFrame, D::Integer; velocity="", pressure="", method::Symbol=:nearest,
  file::AbstractString="DataFrame")
  method in RESTART_METHODS || throw(ArgumentError("restart method $method: one of $RESTART_METHODS"))
  cx = restart_coordinate_columns(df, file)
  cu, velocity_name = restart_velocity_columns(df, file, velocity)
  cp = restart_pressure_column(df, file, pressure, velocity_name)

  X = permutedims(reduce(hcat, [restart_column_values(df, c, file) for c in cx]))
  U = zeros(3, size(X, 2))
  for (m, c) in enumerate(cu)
    U[m, :] = restart_column_values(df, c, file)
  end
  p = cp === nothing ? nothing : restart_column_values(df, cp, file)

  keep = vec(all(isfinite, X; dims=1)) .& vec(all(isfinite, U; dims=1))
  p === nothing || (keep .&= isfinite.(p))
  cm = restart_column(df, "vtkValidPointMask")
  cm === nothing || (keep .&= coalesce.(df[!, cm] .== 1, false))
  dropped = count(!, keep)
  dropped > 0 && @warn "$file: $dropped of $(length(keep)) rows dropped (missing or not finite, or outside the mesh)"
  count(keep) >= 1 || error("$file: no valid point")
  X, U = X[:, keep], U[:, keep]
  p === nothing || (p = p[keep])

  # 3D lookup if z is not constant (relative to the size of the domain).
  extent(m) = maximum(view(X, m, :)) - minimum(view(X, m, :))
  s = 2
  if size(X, 1) == 3 && extent(3) > 1e-8 * max(extent(1), extent(2))
    if D == 3
      s = 3
    else
      @warn "$file: 3D points for a 2D case, looked up with (x, y) only"
    end
  end
  X = X[1:s, :]

  used = "$(join(cx, ", ")); velocity $(join(cu, ", "))" * (cp === nothing ? "; no pressure (p = 0)" : "; pressure $cp")
  length(cu) == 2 && D == 3 && (used *= "; w = 0")

  if method === :linear
    distinct = restart_distinct_points(X)
    X, U = X[:, distinct], U[:, distinct]
    p === nothing || (p = p[distinct])
    repeated = count(!, distinct)
    repeated > 0 && (used *= "; $repeated repeated points counted once")
  end
  points = method === :linear ? X : zeros(s, 0)
  return RestartData(String(file), used, method, KDTree(X), s, points, U, p, zeros(Int, 3))
end

restart_query(r::RestartData, x) = Float64[x[m] for m in 1:r.s]

# The index of the point of the file nearest to x.
restart_index(r::RestartData, x) = first(nn(r.tree, restart_query(r, x)))

"""
    restart_values(r::RestartData, x, field, Val(M))

The values at the point `x` of the `M` fields `field(m, i)` (field m at the
point i of the file), by the method of `r`.
"""
function restart_values(r::RestartData, x, field::F, ::Val{M}) where {F,M}
  q = restart_query(r, x)
  r.method === :linear && return restart_linear(r, q, field, Val(M))
  i = first(nn(r.tree, q))
  return ntuple(m -> field(m, i), Val(M))
end

# :linear at the point q.
function restart_linear(r::RestartData, q::Vector{Float64}, field::F, ::Val{M}) where {F,M}
  s, X, counts = r.s, r.X, r.counts
  k = min(4s, size(X, 2))
  idxs, dists = knn(r.tree, q, k)
  j = argmin(dists)
  nearest = ntuple(m -> field(m, idxs[j]), Val(M))
  if dists[j] == 0       # q is a point of the file: its values
    counts[1] += 1
    return nearest
  elseif k < s + 1       # too few points for a plane
    counts[2] += 1
    return nearest
  end

  # The shape of the points: centroid c, covariance C = V diag(λ) Vᵀ. The
  # plane is used where q is inside them, in every direction.
  c = zeros(s)
  for i in idxs, a in 1:s
    c[a] += X[a, i] / k
  end
  C = zeros(s, s)
  for i in idxs, a in 1:s, b in 1:s
    C[a, b] += (X[a, i] - c[a]) * (X[b, i] - c[b]) / k
  end
  λ, V = eigen(Symmetric(C))
  y = V' * (q .- c)
  inside = λ[1] > 1e-12 * λ[end] && sum(abs2.(y) ./ λ) <= RESTART_MAX_EXTRAPOLATION^2
  if !inside
    counts[2] += 1
    return nearest
  end

  # Weighted least squares, f ≈ a + g ⋅ (x - q) / L, weights towards the
  # nearest points: the value at q is a.
  L = maximum(dists)
  A = ones(k, s + 1)
  B = zeros(k, M)
  for (n, i) in enumerate(idxs)
    w = 1 / sqrt((dists[n] / L)^2 + 0.01)
    A[n, 1] = w
    for a in 1:s
      A[n, a + 1] = w * (X[a, i] - q[a]) / L
    end
    for m in 1:M
      B[n, m] = w * field(m, i)
    end
  end
  coef = A \ B
  plane = ntuple(m -> coef[1, m], Val(M))
  limits = ntuple(m -> extrema(field(m, i) for i in idxs), Val(M))
  clamped = ntuple(m -> clamp(plane[m], limits[m]...), Val(M))
  counts[1] += 1
  # Counted as clamped beyond roundoff: in a uniform field the plane is the
  # value ± 1e-16.
  moved(m) = abs(clamped[m] - plane[m]) > 1e-10 * max(1.0, abs(limits[m][1]), abs(limits[m][2]))
  any(moved, 1:M) && (counts[3] += 1)
  return clamped
end

"""
    restart_summary(r::RestartData)

With `method = :linear`, how the evaluations so far went: on the plane, on
the plane clamped to the range of its points, or on the nearest point.
"""
function restart_summary(r::RestartData)
  r.method === :linear || return "nearest point"
  plane, nearest, clamped = r.counts
  n = plane + nearest
  n == 0 && return "linear, no evaluation yet"
  pc(a) = round(100a / n; digits=1)
  return "linear: $n evaluations, $(pc(plane - clamped))% on the plane, $(pc(clamped))% on the plane clamped " *
         "to the range of its points, $(pc(nearest))% on the nearest point (points nearly aligned, or the node outside them)"
end

function Base.show(io::IO, r::RestartData)
  print(io, "RestartData: $(r.file), $(size(r.U, 2)) points, looked up with ",
    r.s == 3 ? "(x, y, z)" : "(x, y)", ", method $(r.method); columns $(r.used)")
end


"""
    restart_uh_field(r::RestartData, D)

The initial velocity from the restart data `r`, with `D` components: at a
point x, by the method of `r` (see [`RestartData`](@ref)).
"""
restart_uh_field(r::RestartData, D::Integer) = restart_uh_field(r, Val(Int(D)))

function restart_uh_field(r::RestartData, ::Val{D}) where {D}
  U = r.U
  field(m, i) = U[m, i]
  u0(x) = VectorValue(restart_values(r, x, field, Val(D)))
  return u0
end

"""
    restart_ph_field(r::RestartData)

The initial pressure from the restart data `r`: at a point x, by the method
of `r` (see [`RestartData`](@ref)); 0 without a pressure column.
"""
function restart_ph_field(r::RestartData)
  p = r.p
  p === nothing && return x -> 0.0
  field(_, i) = p[i]
  return x -> first(restart_values(r, x, field, Val(1)))
end
