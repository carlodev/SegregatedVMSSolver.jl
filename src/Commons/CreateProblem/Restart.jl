# Restart from a CSV file: the velocity and the pressure of an earlier
# solution at scattered points (a ParaView export of a run, a 2D run, a RANS
# solution), looked up at the nodes of the new mesh, nearest point.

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

function restart_values(df::DataFrame, c, file)
  v = df[!, c]
  nonmissingtype(eltype(v)) <: Real || error("$file: the column $c is not numeric")
  return Float64[ismissing(a) ? NaN : a for a in v]
end


"""
    RestartData(file, D; velocity="", pressure="")
    RestartData(df::DataFrame, D; velocity="", pressure="", file="DataFrame")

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
"""
struct RestartData{T}
  file::String
  used::String                       # the columns read
  tree::T                            # the points, s coordinates
  s::Int                             # 2: looked up with (x, y); 3: with (x, y, z)
  U::Matrix{Float64}                 # 3 × N: u, v, w
  p::Union{Nothing,Vector{Float64}}
end

RestartData(file::AbstractString, D::Integer; velocity="", pressure="") =
  RestartData(DataFrame(CSV.File(file)), D; velocity, pressure, file)

function RestartData(df::DataFrame, D::Integer; velocity="", pressure="", file::AbstractString="DataFrame")
  cx = restart_coordinate_columns(df, file)
  cu, velocity_name = restart_velocity_columns(df, file, velocity)
  cp = restart_pressure_column(df, file, pressure, velocity_name)

  X = permutedims(reduce(hcat, [restart_values(df, c, file) for c in cx]))
  U = zeros(3, size(X, 2))
  for (m, c) in enumerate(cu)
    U[m, :] = restart_values(df, c, file)
  end
  p = cp === nothing ? nothing : restart_values(df, cp, file)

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

  used = "$(join(cx, ", ")); velocity $(join(cu, ", "))" * (cp === nothing ? "; no pressure (p = 0)" : "; pressure $cp")
  length(cu) == 2 && D == 3 && (used *= "; w = 0")
  return RestartData(String(file), used, KDTree(X[1:s, :]), s, U, p)
end

# The index of the point of the file nearest to x.
restart_index(r::RestartData, x) = first(nn(r.tree, [x[m] for m in 1:r.s]))

function Base.show(io::IO, r::RestartData)
  print(io, "RestartData: $(r.file), $(size(r.U, 2)) points, looked up with ",
    r.s == 3 ? "(x, y, z)" : "(x, y)", "; columns $(r.used)")
end


"""
    restart_uh_field(r::RestartData, D)

The initial velocity from the restart data `r`: at a point x, the velocity of
the nearest point of the file, with `D` components.
"""
restart_uh_field(r::RestartData, D::Integer) = restart_uh_field(r, Val(Int(D)))

function restart_uh_field(r::RestartData, ::Val{D}) where {D}
  U = r.U
  u0(x) = (i = restart_index(r, x); VectorValue(ntuple(m -> U[m, i], Val(D))))
  return u0
end

"""
    restart_ph_field(r::RestartData)

The initial pressure from the restart data `r`: at a point x, the pressure of
the nearest point of the file; 0 without a pressure column.
"""
function restart_ph_field(r::RestartData)
  p = r.p
  p === nothing && return x -> 0.0
  return x -> p[restart_index(r, x)]
end
