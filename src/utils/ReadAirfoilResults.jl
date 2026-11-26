module ReadAirfoilResults

using CSV
using DataFrames
using HDF5
using NearestNeighbors
using Statistics

export SurfaceData
export field_names
export time_steps
export read_field
export time_average
export spanwise_lines
export span_average
export surface_to_csv

export AirfoilSurface
export airfoil_surface
export side_values
export pressure_coefficient
export friction_coefficient
export lift_drag
export separation_point
export airfoil_coefficients
export coefficient_history

export probe
export plane_tke
export interpolate_plane
export compute_PSD


# ─────────────────────────────────────────────────────────────────────────────
# Reading the surface export
# ─────────────────────────────────────────────────────────────────────────────

const SCALAR_FIELDS = ("ph", "friction")

struct HDF5Source
    file::String
end

struct CSVSource
    dir::String
    files::Dict{String,Vector{String}} # field => files, in the order of `times`
end

"""
    SurfaceData(path; tag="airfoil")

The surface export of one tag, written by the solver (see
`ExportParameters`). `path` is either an HDF5 file `<tag>.h5`, or a folder
holding `<tag>.h5` or the CSV files of the former format
(`<tag>_nodes_0.0.csv`, `<tag>_ph_<t>.csv`, ...).

The geometry is read at once; the fields are read on demand, one time step
at a time, so long runs fit in memory:

- `s.nodes`, `s.normals`, `s.tangents`: 3 × N (z = 0 in 2D);
- `s.times`: the exported times, `s.fields`: the exported fields;
- `read_field(s, name, k)`: field `name` at the time step `k`.
"""
struct SurfaceData
    tag::String
    D::Int
    nodes::Matrix{Float64}
    normals::Matrix{Float64}
    tangents::Matrix{Float64}
    times::Vector{Float64}
    fields::Vector{String}
    source::Union{HDF5Source,CSVSource}
end

function SurfaceData(path::AbstractString; tag::AbstractString="airfoil")
    isfile(path) && return read_hdf5_surface(path)
    isdir(path) || error("$path is neither a file nor a folder")
    h5 = joinpath(path, "$tag.h5")
    isfile(h5) && return read_hdf5_surface(h5)
    return read_csv_surface(path, tag)
end

Base.show(io::IO, s::SurfaceData) = print(io, "SurfaceData($(s.tag): $(size(s.nodes, 2)) nodes, D=$(s.D), ",
    "$(length(s.times)) time steps, fields $(s.fields), $(s.source isa HDF5Source ? "HDF5" : "CSV"))")

# Pad a D × N matrix to 3 × N.
pad3(m::AbstractMatrix) = size(m, 1) == 3 ? Matrix{Float64}(m) : vcat(m, zeros(3 - size(m, 1), size(m, 2)))

function read_hdf5_surface(file::AbstractString)
    h5open(file) do f
        a = HDF5.attributes(f)
        fields = filter(!isempty, split(read(a["fields"]), ","))
        SurfaceData(read(a["tag"]), read(a["dimension"]), pad3(read(f["nodes"])), pad3(read(f["normals"])),
            pad3(read(f["tangents"])), read(f["time"]), String.(fields), HDF5Source(abspath(file)))
    end
end

# Files of a field of the former CSV format, sorted by time.
function csv_field_files(dir, tag, field)
    pattern = Regex("^" * escape_string(tag, "\\^\$.|?*+()[]{}") * "_" * field * "_(.+)\\.csv\$")
    found = Pair{Float64,String}[]
    for f in readdir(dir)
        m = match(pattern, f)
        m === nothing && continue
        t = tryparse(Float64, m[1])
        t === nothing || push!(found, t => joinpath(dir, f))
    end
    return sort!(found)
end

read_csv_matrix(file) = Matrix{Float64}(DataFrame(CSV.File(file)))

function read_csv_surface(dir::AbstractString, tag::AbstractString)
    geometry(name) = (f = csv_field_files(dir, tag, name); isempty(f) ? nothing : read_csv_matrix(last(first(f)))')
    nodes = geometry("nodes")
    nodes === nothing && error("no surface export of tag $tag in $dir (neither $tag.h5 nor $(tag)_nodes_*.csv)")
    N = size(nodes, 2)
    normals = something(geometry("n_Γ"), zeros(3, N))
    tangents = something(geometry("t_Γ"), zeros(3, N))

    files = Dict{String,Vector{String}}()
    times = nothing
    for field in ("uh", "ph", "friction")
        f = csv_field_files(dir, tag, field)
        isempty(f) && continue
        if times === nothing
            times = first.(f)
        elseif first.(f) != times
            error("the $field files of $tag in $dir are not at the times of the other fields")
        end
        files[field] = last.(f)
    end
    D = all(iszero, @view nodes[3, :]) ? 2 : 3
    fields = [f for f in ("uh", "ph", "friction") if haskey(files, f)]
    return SurfaceData(tag, D, pad3(nodes), pad3(normals), pad3(tangents), something(times, Float64[]),
        fields, CSVSource(abspath(dir), files))
end

"Names of the fields of `s`."
field_names(s::SurfaceData) = s.fields

"""
    time_steps(s::SurfaceData; from=-Inf, to=Inf, every=1)

Indices of the time steps of `s` with `from ≤ t ≤ to`, one every `every`:
the `steps` argument of the functions that loop over time.
"""
function time_steps(s::SurfaceData; from::Real=-Inf, to::Real=Inf, every::Integer=1)
    k = findall(t -> from <= t <= to, s.times)
    return k[1:every:end]
end

"""
    read_field(s::SurfaceData, name, k)

Field `name` at the time step `k`: a vector of the N nodes for `"ph"` and
`"friction"`, a 3 × N matrix for `"uh"`.
"""
function read_field(s::SurfaceData, name::AbstractString, k::Integer)
    name in s.fields || throw(ArgumentError("field $name not exported for $(s.tag); fields: $(s.fields)"))
    return read_field(s.source, s, name, k)
end

function read_field(src::HDF5Source, s::SurfaceData, name, k)
    h5open(src.file) do f
        name in SCALAR_FIELDS ? f[name][:, k] : pad3(f[name][:, :, k])
    end
end

function read_field(src::CSVSource, s::SurfaceData, name, k)
    m = read_csv_matrix(src.files[name][k])
    return name in SCALAR_FIELDS ? vec(m[:, 1]) : pad3(Matrix(m'))
end

"""
    time_average(s::SurfaceData, name; steps=eachindex(s.times))

Average of field `name` over the time steps `steps`, read one step at a
time: Σₖ vₖ / n.
"""
function time_average(s::SurfaceData, name::AbstractString; steps=eachindex(s.times))
    isempty(steps) && throw(ArgumentError("no time steps to average"))
    n = length(steps)
    avg = read_field(s, name, first(steps)) ./ n
    for k in Iterators.drop(steps, 1)
        avg .+= read_field(s, name, k) ./ n
    end
    return avg
end

"""
    surface_to_csv(s::SurfaceData, dir)
    surface_to_csv(file::AbstractString; dir=dirname(file))

Write a surface export in the former CSV format: `<tag>_nodes_0.0.csv`,
`<tag>_n_Γ_0.0.csv`, `<tag>_t_Γ_0.0.csv`, and `<tag>_<field>_<t>.csv` for
every field and time step. Vectors have the columns `x, y, z`, scalars the
column `p`, as the former export.
"""
function surface_to_csv(s::SurfaceData, dir::AbstractString)
    mkpath(dir)
    vector_table(m) = DataFrame(x=m[1, :], y=m[2, :], z=m[3, :])
    CSV.write(joinpath(dir, "$(s.tag)_nodes_0.0.csv"), vector_table(s.nodes))
    CSV.write(joinpath(dir, "$(s.tag)_n_Γ_0.0.csv"), vector_table(s.normals))
    CSV.write(joinpath(dir, "$(s.tag)_t_Γ_0.0.csv"), vector_table(s.tangents))
    for name in s.fields, (k, t) in enumerate(s.times)
        v = read_field(s, name, k)
        table = v isa AbstractVector ? DataFrame(p=v) : vector_table(v)
        CSV.write(joinpath(dir, "$(s.tag)_$(name)_$(t).csv"), table)
    end
    return dir
end

surface_to_csv(file::AbstractString; dir::AbstractString=dirname(abspath(file))) = surface_to_csv(SurfaceData(file), dir)


# ─────────────────────────────────────────────────────────────────────────────
# Spanwise lines
# ─────────────────────────────────────────────────────────────────────────────

"""
    spanwise_lines(s::SurfaceData; tol=1e-9)
    spanwise_lines(nodes::AbstractMatrix; tol=1e-9)

Group the nodes with the same (x, y), within `tol`, into spanwise lines.
Returns a vector of lines, each the node indices in increasing order; the
lines are ordered by their first node in the plane of smallest z. In 2D
(all nodes at the same z) each node is a line. The grouping is a single pass
over the nodes; `tol` must be smaller than the distance between two nodes of
the same plane.
"""
spanwise_lines(s::SurfaceData; tol::Real=1e-9) = spanwise_lines(s.nodes; tol)

function spanwise_lines(nodes::AbstractMatrix; tol::Real=1e-9)
    z = @view nodes[3, :]
    all(==(first(z)), z) && return [[i] for i in axes(nodes, 2)] # 2D
    key(i) = (round(Int, nodes[1, i] / tol), round(Int, nodes[2, i] / tol))
    groups = Dict{Tuple{Int,Int},Vector{Int}}()
    for i in axes(nodes, 2)
        push!(get!(() -> Int[], groups, key(i)), i)
    end
    lines = collect(values(groups))
    representative(line) = line[argmin(@view nodes[3, line])]
    sort!(lines; by=representative)
    return lines
end

"""
    span_average(values, lines)

Average of `values` (a vector of the nodes, or a 3 × N matrix) over each
spanwise line: Σ v / n over the nodes of the line.
"""
span_average(values::AbstractVector, lines) = [sum(values[line]) / length(line) for line in lines]
span_average(values::AbstractMatrix, lines) = reduce(hcat, [vec(sum(values[:, line]; dims=2)) ./ length(line) for line in lines])


# ─────────────────────────────────────────────────────────────────────────────
# Airfoil: upper and lower sides
# ─────────────────────────────────────────────────────────────────────────────

"""
    AirfoilSurface

The airfoil section seen by the post-processing: the spanwise lines of the
wall nodes (one node per line in 2D), their (x, y) coordinates and normals,
and the lines of the upper (`top`) and lower (`bottom`) sides, each sorted by
x. Built by [`airfoil_surface`](@ref).
"""
struct AirfoilSurface
    lines::Vector{Vector{Int}}
    x::Vector{Float64}
    y::Vector{Float64}
    nx::Vector{Float64}
    ny::Vector{Float64}
    top::Vector{Int}
    bottom::Vector{Int}
    α::Float64
    chord::Float64
end

"""
    airfoil_surface(s::SurfaceData; α, chord=1.0, method=:normal, normal_tol=0.1, der_slope=-1.0, tol=1e-9)

Split the wall nodes of `s` into the upper and lower sides of the airfoil.
The airfoil has its leading edge at the origin and its trailing edge at
`chord .* (cosd(α), -sind(α))`, as in the meshes of the examples (the free
stream is along x). In 3D, the nodes are first grouped into spanwise lines,
and each line is classified with its first node.

- `method=:normal` (default): a node is on the upper side when its outward
  normal points to the upper side of the chord, `n ⋅ (sin α, cos α) > 0`.
  The upper and lower surfaces of an airfoil are graphs over the chord, so
  their normals point to opposite sides of it everywhere, also where the
  surface is concave and near the trailing edge, where the two surfaces are
  closer than any position-based rule can resolve. The rule hardly depends
  on α. The only ambiguous nodes are those where the normal is nearly
  parallel to the chord, `|n ⋅ (sin α, cos α)| < normal_tol` (the
  leading-edge point, a blunt trailing edge): they go to the side of the
  chord line where they are.
- `method=:threshold`: the former rule. A node is on the upper side when it
  is above a cubic line through the leading and trailing edges, whose slope
  at the trailing edge is set by `der_slope`; nodes whose normal has `n_y = 0`
  are left out. It misplaces the nodes near the trailing edge where the
  cubic crosses the surface, and depends on α. Kept to reproduce former
  results.
"""
function airfoil_surface(s::SurfaceData; α::Real, chord::Real=1.0, method::Symbol=:normal,
    der_slope::Real=-1.0, normal_tol::Real=0.1, tol::Real=1e-9)

    lines = spanwise_lines(s; tol)
    rep = first.(lines) # the nodes of a line share (x, y)
    x, y = s.nodes[1, rep], s.nodes[2, rep]
    nx, ny = s.normals[1, rep], s.normals[2, rep]

    if method == :normal
        up = (sind(α), cosd(α))
        side = nx .* up[1] .+ ny .* up[2]
        above_chord = x .* up[1] .+ y .* up[2] # signed distance from the chord line
        is_top = [abs(sd) < normal_tol ? ac > 0 : sd > 0 for (sd, ac) in zip(side, above_chord)]
        top, bottom = findall(is_top), findall(!, is_top)
    elseif method == :threshold
        p2 = (chord * cosd(α), -chord * sind(α))
        above = [is_above((xi, yi), p2, der_slope) for (xi, yi) in zip(x, y)]
        top = findall(i -> !iszero(ny[i]) && above[i], eachindex(x))
        bottom = findall(i -> !iszero(ny[i]) && !above[i], eachindex(x))
    else
        throw(ArgumentError("method must be :normal or :threshold, got $method"))
    end
    top = top[sortperm(x[top])]
    bottom = bottom[sortperm(x[bottom])]
    return AirfoilSurface(lines, x, y, nx, ny, top, bottom, α, chord)
end

# Former threshold: the cubic y = a x³ + b x² + c x through the leading edge
# (0, 0) and the trailing edge p2, with slope der at the trailing edge.
function is_above(p, p2, der_slope)
    der = p2[2] / p2[1] * -der_slope
    c = -der / 8 + der
    a = (2 * p2[2] - p2[1] * der - c * p2[1]) / (-p2[1]^3)
    b = (der - c - 3 * a * p2[1]^2) / (2 * p2[1])
    return p[2] - (a * p[1]^3 + b * p[1]^2 + c * p[1]) > 0
end

"""
    side_values(surf::AirfoilSurface, values)

Values of the section (one per spanwise line, e.g. from `span_average`) on
the upper and lower sides, sorted by x: `(top, bottom)`.
"""
side_values(surf::AirfoilSurface, values::AbstractVector) = (values[surf.top], values[surf.bottom])

"Span average over the lines of `surf` of nodal values (3D), or the values themselves (2D)."
section_values(surf::AirfoilSurface, values::AbstractVector) =
    all(==(1) ∘ length, surf.lines) ? values[first.(surf.lines)] : span_average(values, surf.lines)


# ─────────────────────────────────────────────────────────────────────────────
# Coefficients
# ─────────────────────────────────────────────────────────────────────────────

"Trapezoidal rule of y over the points x (in the given order)."
trapz(x::AbstractVector, y::AbstractVector) =
    sum((x[i+1] - x[i]) * (y[i+1] + y[i]) / 2 for i in 1:length(x)-1; init=0.0)

"""
    pressure_coefficient(p; u0=1.0, rho=1.0, p_inf=0.0)

Cp = (p - p∞) / (½ ρ u0²).
"""
pressure_coefficient(p; u0::Real=1.0, rho::Real=1.0, p_inf::Real=0.0) = (p .- p_inf) ./ (0.5 * u0^2 * rho)

"""
    friction_coefficient(friction, μ; u0=1.0, rho=1.0)

Cf = μ (∂u/∂n)·t / (½ ρ u0²), from the exported friction (∇uᵀ·n)·t, which is
not multiplied by the viscosity. Its sign is that of the tangent t, which
points downstream on the lower side and upstream on the upper side:
[`airfoil_coefficients`](@ref) changes the sign on the upper side.
"""
friction_coefficient(friction, μ::Real; u0::Real=1.0, rho::Real=1.0) = friction ./ (0.5 * u0^2 * rho) .* μ

"""
    lift_drag(surf::AirfoilSurface, cp_top, cp_bottom, cf_top, cf_bottom)

Lift and drag coefficients of the section, by the trapezoidal rule over the
nodes of each side (the free stream is along x, so the lift is the force
along y and the drag the force along x):

- CL = (∫ Cp_bottom dx - ∫ Cp_top dx) / c;
- CD_p = ∫ Cp_top dy - ∫ Cp_bottom dy, closed at the leading edge;
- CD_f = ∫ Cf_top dx + ∫ Cf_bottom dx, with Cf positive downstream.

Returns `(CL, CD, CD_p, CD_f)`, CD = (CD_p + CD_f) / c.
"""
function lift_drag(surf::AirfoilSurface, cp_top, cp_bottom, cf_top, cf_bottom)
    xt, yt = surf.x[surf.top], surf.y[surf.top]
    xb, yb = surf.x[surf.bottom], surf.y[surf.bottom]
    CL = (trapz(xb, cp_bottom) - trapz(xt, cp_top)) / surf.chord
    CD_p = trapz(yt, cp_top) - trapz(yb, cp_bottom) + trapz([yb[1], yt[1]], [cp_bottom[1], cp_top[1]])
    CD_f = trapz(xt, cf_top) + trapz(xb, cf_bottom)
    return (CL, (CD_p + CD_f) / surf.chord, CD_p / surf.chord, CD_f / surf.chord)
end

"""
    separation_point(x, cf; x_min=0.25)

First x ≥ `x_min` where Cf changes sign (x sorted), or 0.0 when there is none.
"""
function separation_point(x::AbstractVector, cf::AbstractVector; x_min::Real=0.25)
    for i in 1:length(cf)-1
        cf[i] * cf[i+1] < 0 && x[i] > x_min && return x[i]
    end
    return 0.0
end

"""
    airfoil_coefficients(s::SurfaceData, surf::AirfoilSurface; μ, u0=1.0, rho=1.0, steps=eachindex(s.times), x_sep_min=0.25)

Time- and span-averaged pressure and friction coefficients on both sides,
and the lift and drag coefficients and separation point of the averaged
fields. `μ` is the dynamic viscosity (ρ u0 c / Re). Returns a NamedTuple:
`x_top, x_bottom, cp_top, cp_bottom, cf_top, cf_bottom, CL, CD, CD_p, CD_f, x_sep`.
"""
function airfoil_coefficients(s::SurfaceData, surf::AirfoilSurface; μ::Real, u0::Real=1.0, rho::Real=1.0,
    steps=eachindex(s.times), x_sep_min::Real=0.25)

    p = section_values(surf, time_average(s, "ph"; steps))
    cp_top, cp_bottom = side_values(surf, pressure_coefficient(p; u0, rho))
    if "friction" in s.fields
        f = section_values(surf, time_average(s, "friction"; steps))
        cf_top, cf_bottom = side_values(surf, friction_coefficient(f, μ; u0, rho))
        cf_top = -cf_top # the tangent points upstream on the upper side
    else
        cf_top, cf_bottom = zeros(length(surf.top)), zeros(length(surf.bottom))
    end
    CL, CD, CD_p, CD_f = lift_drag(surf, cp_top, cp_bottom, cf_top, cf_bottom)
    x_top, x_bottom = surf.x[surf.top], surf.x[surf.bottom]
    return (; x_top, x_bottom, cp_top, cp_bottom, cf_top, cf_bottom, CL, CD, CD_p, CD_f,
        x_sep=separation_point(x_top, cf_top; x_min=x_sep_min))
end

"""
    coefficient_history(s::SurfaceData, surf::AirfoilSurface; μ, u0=1.0, rho=1.0, steps=eachindex(s.times), x_sep_min=0.25)

Lift and drag coefficients and separation point at each time step of
`steps` (span-averaged in 3D). Returns a NamedTuple of vectors:
`time, CL, CD, x_sep`.
"""
function coefficient_history(s::SurfaceData, surf::AirfoilSurface; μ::Real, u0::Real=1.0, rho::Real=1.0,
    steps=eachindex(s.times), x_sep_min::Real=0.25)

    n = length(steps)
    CL, CD, x_sep = zeros(n), zeros(n), zeros(n)
    for (i, k) in enumerate(steps)
        c = airfoil_coefficients(s, surf; μ, u0, rho, steps=k:k, x_sep_min)
        CL[i], CD[i], x_sep[i] = c.CL, c.CD, c.x_sep
    end
    return (; time=s.times[steps], CL, CD, x_sep)
end


# ─────────────────────────────────────────────────────────────────────────────
# Velocity in a volume tag: probes, turbulent kinetic energy, planes
# ─────────────────────────────────────────────────────────────────────────────

"""
    probe(s::SurfaceData, (x, y); steps=eachindex(s.times), tol=1e-9)

Velocity time series on the spanwise line nearest to (x, y). Returns
`(nodes, times, U)`: the node indices of the line sorted by z, the times, and
`U[k, j, c]`, component `c` of the velocity at the time step `steps[k]` and
node `nodes[j]`.
"""
function probe(s::SurfaceData, xy; steps=eachindex(s.times), tol::Real=1e-9)
    lines = spanwise_lines(s; tol)
    reps = [first(line) for line in lines]
    d2 = [(s.nodes[1, r] - xy[1])^2 + (s.nodes[2, r] - xy[2])^2 for r in reps]
    line = lines[argmin(d2)]
    line = line[sortperm(s.nodes[3, line])]
    U = zeros(length(steps), length(line), 3)
    for (k, step) in enumerate(steps)
        U[k, :, :] = read_field(s, "uh", step)[:, line]'
    end
    return line, s.times[steps], U
end

"""
    plane_tke(s::SurfaceData; z, steps=eachindex(s.times), tol=1e-9)

Turbulent kinetic energy ½ Σ_c var(u_c) over the time steps `steps`, at the
nodes of each plane z ∈ `z` (a number or a vector), averaged over the
planes. The variances are accumulated in one pass (Welford). Returns
`(nodes, tke)`: the node indices of the first plane, sorted by (x, y), and
the energy at each of them. The planes must have the same (x, y) nodes.
"""
function plane_tke(s::SurfaceData; z, steps=eachindex(s.times), tol::Real=1e-9)
    planes = map(collect(z)) do zp
        idx = findall(i -> abs(s.nodes[3, i] - zp) <= tol, axes(s.nodes, 2))
        isempty(idx) && error("no nodes in the plane z = $zp")
        idx[sortperm(collect(zip(s.nodes[1, idx], s.nodes[2, idx])))]
    end
    all(p -> length(p) == length(first(planes)), planes) || error("the planes $z do not have the same number of nodes")

    n = length(first(planes))
    mean_u = [zeros(3, n) for _ in planes]
    m2 = [zeros(3, n) for _ in planes]
    for (k, step) in enumerate(steps)
        u = read_field(s, "uh", step)
        for (p, idx) in enumerate(planes)
            δ = u[:, idx] .- mean_u[p]
            mean_u[p] .+= δ ./ k
            m2[p] .+= δ .* (u[:, idx] .- mean_u[p])
        end
    end
    nt = length(steps)
    tke = sum(0.5 .* vec(sum(m ./ (nt - 1); dims=1)) for m in m2) ./ length(planes)
    return first(planes), tke
end

"""
    interpolate_plane(s::SurfaceData, values, z; xlims, ylims, nx=200, ny=250, tol=1e-9)

Nearest-neighbour interpolation of nodal `values` from the plane z of `s` on
a regular `nx × ny` grid of `xlims × ylims`. Returns `(x, y, v)`, three
vectors of the grid points.
"""
function interpolate_plane(s::SurfaceData, values::AbstractVector, z::Real; xlims, ylims,
    nx::Integer=200, ny::Integer=250, tol::Real=1e-9)

    idx = findall(i -> abs(s.nodes[3, i] - z) <= tol, axes(s.nodes, 2))
    isempty(idx) && error("no nodes in the plane z = $z")
    tree = KDTree(s.nodes[1:2, idx])
    xg = repeat(range(xlims..., length=nx), outer=ny)
    yg = repeat(range(ylims..., length=ny), inner=nx)
    nearest, _ = nn(tree, permutedims(hcat(xg, yg)))
    return collect(xg), collect(yg), values[idx[nearest]]
end

"""
    compute_PSD(U, times)

Power spectral density of the turbulent kinetic energy of a probe (`U` from
[`probe`](@ref)), averaged over the nodes of the line. Returns
`(PSD, frequencies)`. Defined when FFTW is loaded: `using FFTW`.
"""
function compute_PSD end

end #end module
