# FrozenInflow.jl: the inflow of a simulation taken from a 2D run on a wider
# domain, as in Hosseini et al. (2016) with a RANS. Not part of the package:
# include it in the simulation script,
#
#     include(joinpath(@__DIR__, "FrozenInflow.jl"))
#     using .FrozenInflow
#
# - On the inlet and on the limits the velocity is the time average of the 2D
#   run, frozen: from the whole 2D field at the nodes (InflowField), or from
#   points along the boundary (InflowTable). Any shape of the inlet. With
#   synthetic eddies the inlet adds their fluctuation to the average.
# - The run starts from a snapshot of the same 2D run, read as a restart file
#   (nearest point, or linear with method=:linear), not from rest: keep
#   t_endramp = t0 (the default), or the inflow starts from zero against a
#   developed flow.
# - The 2D mesh has the airfoil at the same place and angle of attack as the
#   mesh of the simulation. In 3D the boundary values and the snapshot are the
#   same at every z.
#
# Workflow
#
#   1. 2D run on a wide domain (no synthetic eddies), with
#      TimeParameters(time_window=(t_a, t_b)): uh_avg, the average from t_a to
#      t_b, is in the .vtu files with uh and ph. Check that the average is
#      converged (two windows give the same) and how unsteady the boundary of
#      the small domain is (ParaView, Temporal Statistics: uh_stddev).
#   2. CSV, columns x, y, z (z is not used), the velocities and the pressure
#      (ParaView: File > Save Data, CSV, point data, Precision 10 or more; the
#      default 5 digits merge the small cells near the wall):
#      - one file of the whole 2D run, at t >= t_b: uh, uh_avg and ph;
#      - or the snapshot (uh, ph) and, separately, points along the inlet and
#        the limits with the average (InflowTable).
#   3. The simulation, in place of Airfoil(meshp, simparams, sprob):
#
#        inflow = InflowField("snapshot.csv"; velocity="uh_avg")   # method=:linear
#        # or inflow = InflowTable("inlet.csv", "top.csv", "bottom.csv")
#        simcase = FrozenInflowCase(meshp, simparams, sprob; inflow, snapshot="snapshot.csv", velocity="uh")
#        SegregatedVMSSolver.solve(simcase, backend)
#
#      The initial condition is the nearest point of the snapshot (method
#      =:nearest); method=:linear interpolates where the points allow it.
#      From a steady file (a RANS), the same columns and method in both give
#      the boundary value as initial condition on the boundary.
#
#      Print `inflow` once (REPL) to check the columns used. Tags of the mesh:
#      "inlet", "limits", "outlet" (p = 0) and the walls `wall_tags` (default
#      ["airfoil"]). Every process reads the files.
#      Example: Airfoil3D_FrozenInflow.jl.

module FrozenInflow

using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
# Through the package: the environment of the run need not have them.
using SegregatedVMSSolver.CreateProblem.Gridap: VectorValue, interpolate, BoundaryTriangulation, Measure, ∫
using SegregatedVMSSolver.CreateProblem.NearestNeighbors: KDTree, knn, nn, inrange
using SegregatedVMSSolver.CreateProblem.CSV
using SegregatedVMSSolver.CreateProblem.DataFrames: DataFrame
import SegregatedVMSSolver.CreateProblem: create_boundary_conditions, create_initial_conditions

const CP = SegregatedVMSSolver.CreateProblem

export InflowField, InflowTable, FrozenInflowCase


# ─────────────────────────────────────────────────────────────────────────────
# Reading the CSV files

# Columns that are never the velocity (lowercase).
const NOT_VELOCITY = ("x", "y", "z", "points:0", "points:1", "points:2", "points_0", "points_1", "points_2",
    "point:0", "point:1", "point:2", "point_0", "point_1", "point_2",
    "points_magnitude", "arc_length", "vtkvalidpointmask", "p", "ph", "pressure", "ph_avg")

# The column of `df` named `name`, case ignored, or nothing; the first of the
# candidates that is there.
function find_name(df, name)
    i = findfirst(c -> lowercase(c) == lowercase(name), names(df))
    return i === nothing ? nothing : names(df)[i]
end
first_name(df, candidates...) = something((find_name(df, c) for c in candidates)..., Some(nothing))

# The velocity columns: `velocity` if given (2 or 3 names, or a ParaView name
# such as "uh_avg" for uh_avg:0, uh_avg:1, uh_avg:2); else u, v (w); else the
# columns that are not coordinates or pressure, if they are 2 or 3.
function velocity_columns(df, file, velocity)
    if velocity isa AbstractString
        for sep in (":", "_")
            cs = [find_name(df, "$velocity$sep$c") for c in 0:2]
            cs[1] === nothing || cs[2] === nothing || return String[c for c in cs if c !== nothing]
        end
        error("$file: no columns $velocity:0, $velocity:1; columns: $(names(df))")
    elseif velocity !== nothing
        2 <= length(velocity) <= 3 || error("velocity: 2 or 3 column names")
        cs = [find_name(df, c) for c in velocity]
        any(isnothing, cs) && error("$file: no columns $velocity; columns: $(names(df))")
        return String.(cs)
    end
    cs = [find_name(df, c) for c in ("u", "v", "w")]
    cs[1] === nothing || cs[2] === nothing || return String[c for c in cs if c !== nothing]
    rest = [c for c in names(df) if !(lowercase(c) in NOT_VELOCITY)]
    2 <= length(rest) <= 3 && return rest
    error("$file: which columns are the velocity? Give velocity=[\"...\", \"...\"] " *
          "(or a ParaView name, velocity=\"uh_avg\"); columns: $(names(df))")
end

"""
    read_points(file; velocity=nothing, with_pressure=false, pressure=nothing)
        -> x, y, U, p, used

The points of the CSV `file` (columns x, y, or Points:0, Points:1 of
ParaView; z is not used), the velocity U, 3 × N (w = 0 if there are two
components) and, `with_pressure`, the column `pressure` (nothing: p, ph or
pressure if there, else no pressure). Rows not finite, or outside the mesh
for ParaView (vtkValidPointMask = 0), are dropped. `used`: the columns read.
"""
function read_points(file::AbstractString; velocity=nothing, with_pressure::Bool=false, pressure=nothing)
    isfile(file) || error("no file $file")
    df = DataFrame(CSV.File(file))
    cx = first_name(df, "x", "Points:0", "Points_0", "Point:0", "Point_0")
    cy = first_name(df, "y", "Points:1", "Points_1", "Point:1", "Point_1")
    (cx === nothing || cy === nothing) && error("$file: no columns x, y; columns: $(names(df))")
    cu = velocity_columns(df, file, velocity)
    cp = nothing
    if with_pressure
        cp = pressure === nothing ? first_name(df, "p", "ph", "pressure") : find_name(df, pressure)
        pressure !== nothing && cp === nothing && error("$file: no column $pressure; columns: $(names(df))")
    end
    col(c) = Float64[ismissing(a) ? NaN : a for a in df[!, c]]
    x, y = col(cx), col(cy)
    U = zeros(3, length(x))
    for (m, c) in enumerate(cu)
        U[m, :] = col(c)
    end
    p = cp === nothing ? nothing : col(cp)

    keep = isfinite.(x) .& isfinite.(y) .& vec(all(isfinite, U; dims=1))
    p === nothing || (keep .&= isfinite.(p))
    cm = find_name(df, "vtkValidPointMask")
    cm === nothing || (keep .&= df[!, cm] .== 1)
    dropped = count(!, keep)
    dropped > 0 && @warn "$file: $dropped of $(length(keep)) rows dropped (not finite, or outside the 2D mesh)"
    count(keep) >= 2 || error("$file: fewer than 2 valid points")
    used = "$cx, $cy; velocity $(join(cu, ", "))" * (cp === nothing ? "" : "; pressure $cp")
    return x[keep], y[keep], U[:, keep], p === nothing ? nothing : p[keep], used
end

# Points closer than `tol` are one point, the first. The indices kept, and how
# many of the points merged had a different velocity.
function distinct_points(X, U, tol)
    tree = KDTree(X)
    keep = trues(size(X, 2))
    conflicts = 0
    for i in axes(X, 2)
        keep[i] || continue
        for j in inrange(tree, X[:, i], tol)
            (j > i && keep[j]) || continue
            keep[j] = false
            scale = max(abs(U[1, i]), abs(U[2, i]), abs(U[3, i]), 1e-12)
            maximum(abs(U[m, j] - U[m, i]) for m in 1:3) > 1e-3 * scale && (conflicts += 1)
        end
    end
    return findall(keep), conflicts
end

diagonal(X) = hypot(maximum(view(X, 1, :)) - minimum(view(X, 1, :)), maximum(view(X, 2, :)) - minimum(view(X, 2, :)))


# ─────────────────────────────────────────────────────────────────────────────
# The boundary values: points on curves, linear along them

"""
    InflowTable(files...; velocity=nothing)

The velocity at points of the boundary of the small domain (the inlet,
straight or curved, and the limits), from one or more CSV files: columns x,
y (z is not used) and the velocity, u, v and w if given. Other velocity
names: `velocity=["ux", "uy"]`, or `velocity="uh_avg"` for the ParaView
columns uh_avg:0, uh_avg:1, uh_avg:2; with neither, the columns other than
x, y, z and p, if they are 2 or 3.

The rows may be in any order: the points are joined into curves, each point to
its nearest neighbour and to the nearest in another direction, so the spacing
along a curve should be fairly even (ratio of neighbouring spacings below
about 5), and much smaller than the distance between different curves. A point
repeated (in one file, or where two files meet) counts once.

At a point x the value is linear on the segment of the curves nearest to x
(its projection), constant beyond the ends of a curve.
"""
struct InflowTable{T}
    files::Vector{String}
    columns::Vector{String}  # per file: points and the columns read
    X::Matrix{Float64}       # 2 × N, distinct points
    U::Matrix{Float64}       # 3 × N: u, v, w (0 if not given)
    tree::T
    nb::Matrix{Int}          # 2 × N: the neighbours along the curve, 0 at an end
end

# The neighbours of each point along its curve: the nearest point, and the
# nearest in another direction (more than 60° from the first); 0 at the end of
# a curve. Then symmetric, where a point has room.
function curve_neighbours(X, tree)
    N = size(X, 2)
    nb = zeros(Int, 2, N)
    for i in 1:N
        idxs, _ = knn(tree, X[:, i], min(N, 12), true)
        for j in idxs
            j == i && continue
            if nb[1, i] == 0
                nb[1, i] = j
                continue
            end
            k = nb[1, i]
            ax, ay = X[1, k] - X[1, i], X[2, k] - X[2, i]
            bx, by = X[1, j] - X[1, i], X[2, j] - X[2, i]
            if ax * bx + ay * by < 0.5 * hypot(ax, ay) * hypot(bx, by)
                nb[2, i] = j
                break
            end
        end
    end
    for i in 1:N, j in (nb[1, i], nb[2, i])
        j == 0 || i == nb[1, j] || i == nb[2, j] || nb[2, j] != 0 || (nb[2, j] = i)
    end
    return nb
end

function InflowTable(files::AbstractString...; velocity=nothing)
    isempty(files) && error("InflowTable: give the CSV files")
    parts = [read_points(f; velocity) for f in files]
    X = reduce(hcat, [permutedims(hcat(x, y)) for (x, y) in parts])
    U = reduce(hcat, [P[3] for P in parts])
    ids, conflicts = distinct_points(X, U, 1e-6 * diagonal(X))
    conflicts > 0 && @warn "InflowTable: $conflicts points given twice with different velocities (the first is used)"
    X, U = X[:, ids], U[:, ids]
    tree = KDTree(X)
    columns = ["$(length(P[1])) points; $(P[5])" for P in parts]
    return InflowTable(String.(collect(files)), columns, X, U, tree, curve_neighbours(X, tree))
end

# Gridap evaluates the function of a tag at every node of every Dirichlet
# cell, also away from the side: the value is finite everywhere.
function (t::InflowTable)(px::Real, py::Real)
    X, U = t.X, t.U
    i, _ = nn(t.tree, [px, py])
    xi, yi = X[1, i], X[2, i]
    d_min, j_min, a_min = Inf, 0, 0.0
    for j in (t.nb[1, i], t.nb[2, i])
        j == 0 && continue
        ax, ay = X[1, j] - xi, X[2, j] - yi
        a = clamp(((px - xi) * ax + (py - yi) * ay) / (ax^2 + ay^2), 0.0, 1.0)
        d = (px - xi - a * ax)^2 + (py - yi - a * ay)^2
        d < d_min && ((d_min, j_min, a_min) = (d, j, a))
    end
    j_min == 0 && return U[1, i], U[2, i], U[3, i]
    j, a = j_min, a_min
    return muladd(a, U[1, j] - U[1, i], U[1, i]), muladd(a, U[2, j] - U[2, i], U[2, i]),
           muladd(a, U[3, j] - U[3, i], U[3, i])
end

curve_ends(t::InflowTable) = [i for i in axes(t.X, 2) if t.nb[1, i] != 0 && t.nb[2, i] == 0]

function Base.show(io::IO, t::InflowTable)
    r(a) = round(a; sigdigits=4)
    X, U = t.X, t.U
    println(io, "InflowTable: $(size(X, 2)) points, x from $(r(minimum(X[1, :]))) to $(r(maximum(X[1, :]))), ",
        "y from $(r(minimum(X[2, :]))) to $(r(maximum(X[2, :])))")
    for (f, c) in zip(t.files, t.columns)
        println(io, "  $f: $c")
    end
    ends = curve_ends(t)
    print(io, "  $(length(ends) ÷ 2) curve(s)")
    length(ends) <= 8 && print(io, ", ends at ", join(["($(r(X[1, i])), $(r(X[2, i])))" for i in ends], ", "))
    print(io, "\n  u in $(r.(extrema(U[1, :]))), v in $(r.(extrema(U[2, :])))")
    any(!=(0), view(U, 3, :)) && print(io, ", w in $(r.(extrema(U[3, :])))")
end


# ─────────────────────────────────────────────────────────────────────────────
# The boundary values from the whole 2D field

"""
    InflowField(file; velocity, method=:linear)

The boundary values from the whole 2D run: a CSV of all its points, with the
coordinates and the velocity columns `velocity`, always given, since the file
often has the snapshot too: `velocity="uh_avg"` for the ParaView columns
uh_avg:0, uh_avg:1, or `velocity=["u_avg", "v_avg"]`. Any shape of the
boundary, nothing to extract.

At a node of the inlet or of the limits, the value is that of a restart file
of the package (`RestartData`, looked up with x, y) by `method`: `:linear`, a
plane through the nearest points, clamped to their range, or the nearest
point where the plane would extrapolate; `:nearest`, the nearest point. With
the same file, columns and method for the initial condition
(`FrozenInflowCase(...; snapshot, velocity, method)`), the initial condition
on the boundary is the boundary value.

Each (x, y) is computed once and kept: Gridap evaluates the same nodes at
every step, and in 3D the nodes at the same (x, y) share the value. The points
of the file stay in memory for the run, on every process.
"""
struct InflowField{T}
    file::String
    data::T
    cache::Dict{NTuple{2,Float64},NTuple{2,Float64}}
end

InflowField(file::AbstractString; velocity, method::Symbol=:linear) =
    InflowField(String(file), CP.RestartData(file, 2; velocity, method), Dict{NTuple{2,Float64},NTuple{2,Float64}}())

function (f::InflowField)(px::Real, py::Real)
    key = (Float64(px), Float64(py))
    value = get(f.cache, key, nothing)
    value === nothing || return value
    U = f.data.U
    return f.cache[key] = CP.restart_values(f.data, key, (m, i) -> U[m, i], Val(2))
end

function Base.show(io::IO, f::InflowField)
    println(io, "InflowField: ", f.data)
    print(io, "  $(length(f.cache)) nodes computed")
    f.data.method === :linear && print(io, "; ", CP.restart_summary(f.data))
end


# ─────────────────────────────────────────────────────────────────────────────
# The case

"""
    FrozenInflowCase(meshp, simparams, sprob; inflow, snapshot="", velocity=nothing,
                     pressure=nothing, method=:nearest, wall_tags=["airfoil"], perturbation=0.0, span=NaN)

A case like `Airfoil` with the inflow of a 2D run:

- `inflow`: an [`InflowField`](@ref) or an [`InflowTable`](@ref), the
  velocity on "inlet" and "limits", times the ramp of `TimeParameters`, plus
  the synthetic eddies on the inlet if `TurbulenceParameters` has them.
- `snapshot`: the CSV of the initial condition, all the points of the 2D run,
  read and evaluated at the nodes as a restart file of the package
  (`RestartData`). Its columns: x, y (z) or Points_0, ..., the velocity
  `velocity` (a name, e.g. "uh" for uh_0, uh_1 or uh:0, uh:1, or the
  component names; nothing: uh, else uh_avg, else u) and the pressure
  `pressure` (nothing: ph, ph_avg with an average velocity, else p; none in
  the file: 0), shifted to mean 0 on the outlet, where p = 0. Empty: the
  initial condition of `InitialParameters`, as `Airfoil`.
- `method`: the value at a node, `:nearest`, the nearest point of the
  snapshot, or `:linear`, a plane through the nearest points, clamped to
  their range, the nearest point where it would extrapolate (as between the
  lines of points of a boundary layer). With an `InflowField` of the same
  file, columns and method, the initial condition on the boundary is the
  boundary value.
- `wall_tags`: the tags with zero velocity.
- `perturbation`, `span` (3D): a small spanwise velocity w, of amplitude
  `perturbation |u_in|`, periodic over the span `span`, added to the
  initial condition so that the flow leaves the 2D state sooner. Not needed
  with synthetic eddies.
"""
struct FrozenInflowCase <: VelocityBoundaryCase
    meshp::MeshParameters
    simulationp::SimulationParameters
    sprob::StabilizedProblem
    inflow::Union{InflowField,InflowTable}
    snapshot::String
    velocity::Union{Nothing,String,Vector{String}}
    pressure::Union{Nothing,String}
    method::Symbol
    wall_tags::Vector{String}
    perturbation::Float64
    span::Float64
end

function FrozenInflowCase(meshp::MeshParameters, simulationp::SimulationParameters, sprob::StabilizedProblem;
    inflow::Union{InflowField,InflowTable}, snapshot::AbstractString="", velocity=nothing, pressure=nothing,
    method::Symbol=:nearest, wall_tags=["airfoil"], perturbation::Real=0.0, span::Real=NaN)
    isempty(snapshot) || isfile(snapshot) || error("FrozenInflowCase: no snapshot file $snapshot")
    method in CP.RESTART_METHODS || error("FrozenInflowCase: method $method, one of $(CP.RESTART_METHODS)")
    perturbation > 0 && meshp.D == 3 && !(span > 0) && error("FrozenInflowCase: give the span for the perturbation")
    velocity = velocity === nothing || velocity isa AbstractString ? velocity : String.(collect(velocity))
    return FrozenInflowCase(meshp, simulationp, sprob, inflow, String(snapshot), velocity,
        pressure === nothing ? nothing : String(pressure), method, String.(wall_tags), perturbation, span)
end

# (u, v) or (u, v, w) as a vector of the dimension of the point x: w dropped
# in 2D, w = 0 in 3D if not given.
plane_velocity(x::VectorValue{D}, uvw::NTuple{N,Float64}) where {D,N} =
    VectorValue(ntuple(i -> i <= N ? uvw[i] : 0.0, Val(D)))

function create_boundary_conditions(simcase::FrozenInflowCase)
    (; t0, t_endramp, ramp_type) = time_params(simcase)
    (; u_in_mag) = physical_params(simcase)
    tp = turbulence_params(simcase)
    table = simcase.inflow
    ramp(t) = CP.ramp_factor(t, t0, t_endramp, ramp_type)
    u_frozen(x) = plane_velocity(x, table(x[1], x[2]))

    function u_inlet(x, t)
        tp.TurbulenceInlet || return ramp(t) * u_frozen(x)
        return ramp(t) * (u_frozen(x) + compute_fluctuation(x, t, tp, u_in_mag))
    end
    u_inlet(t::Real) = x -> u_inlet(x, t)

    u_limits(x, t) = ramp(t) * u_frozen(x)
    u_limits(t::Real) = x -> u_limits(x, t)

    u_wall(x, _) = zero(x)
    u_wall(::Real) = x -> zero(x)

    u_diri_tags = ["inlet"; "limits"; simcase.wall_tags]
    u_diri_values = Function[u_inlet; u_limits; fill(u_wall, length(simcase.wall_tags))]
    return u_diri_tags, u_diri_values, ["outlet"], [0.0]
end

# A spanwise velocity of amplitude A, periodic over the span Lz: three modes,
# with phases that change with x and y. The same function on every process.
function spanwise_perturbation(x::VectorValue{3}, A, Lz)
    A == 0 && return zero(x)
    z = 2π * x[3] / Lz
    w = (sin(z + 7.0 * x[1] + 3.0 * x[2]) + sin(2z + 5.0 * x[1] - 9.0 * x[2]) + sin(3z - 11.0 * x[1] + 2.0 * x[2])) / 3
    return VectorValue(0.0, 0.0, A * w)
end
spanwise_perturbation(x::VectorValue, _, _) = zero(x)

function create_initial_conditions(simcase::FrozenInflowCase, problem::FEProblem)
    isempty(simcase.snapshot) &&
        return invoke(create_initial_conditions, Tuple{VelocityBoundaryCase,FEProblem}, simcase, problem)
    (; Utn, Ptn) = problem
    (; t0, t_endramp, ramp_type) = time_params(simcase)
    (; u_in_mag) = physical_params(simcase)
    CP.ramp_factor(t0, t0, t_endramp, ramp_type) < 1 &&
        @warn "FrozenInflowCase: the inflow is ramped from t0 = $t0 to t_endramp = $t_endramp, " *
              "while the run starts from the snapshot: set t_endramp = t0"

    # The snapshot as a restart file, by `method`.
    D = space_dim(simcase)
    data = CP.RestartData(simcase.snapshot, D; velocity=something(simcase.velocity, ""),
        pressure=something(simcase.pressure, ""), method=simcase.method)
    @info "Initial condition from the snapshot: $data"
    A, Lz = simcase.perturbation * u_in_mag, simcase.span
    u_snap = CP.restart_uh_field(data, D)
    u0(x) = u_snap(x) + spanwise_perturbation(x, A, Lz)
    uh0 = interpolate(u0, Utn)

    ph0 = if data.p === nothing
        interpolate(0.0, Ptn)
    else
        p_snap = CP.restart_ph_field(data)
        # The 2D run has p = 0 on its own outlet, farther away.
        dΓ = Measure(BoundaryTriangulation(problem.model; tags=["outlet"]), problem.degree)
        p_ref = sum(∫(p_snap)dΓ) / sum(∫(1.0)dΓ)
        interpolate(x -> p_snap(x) - p_ref, Ptn)
    end
    data.method === :linear && @info "Initial condition, $(CP.restart_summary(data))"

    CP.print_initial_conditions((uh0, ph0, uh0, uh0, ph0), simcase, problem)
    return uh0, ph0
end

end # module
