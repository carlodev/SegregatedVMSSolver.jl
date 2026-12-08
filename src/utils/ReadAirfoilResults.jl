module ReadAirfoilResults

using CSV
using DataFrames
using HDF5
using NearestNeighbors
using Statistics
using ..ExportUtility: StepSeries, PackedSeries, is_step_series, geometry_file, read_step, read_steps, pack_steps

export SurfaceData
export field_names
export time_steps
export read_field
export time_average
export force_history
export spanwise_lines
export span_average
export surface_to_csv
export pack_steps

export AirfoilSurface
export airfoil_surface
export side_values
export pressure_coefficient
export friction_coefficient
export force_coefficients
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
    series::Union{StepSeries,PackedSeries}
end

struct CSVSource
    dir::String
    files::Dict{String,Vector{String}} # field => files, in the order of `times`
end

"""
    SurfaceData(path; tag="airfoil")

The surface export of one tag, written by the solver (see
`ExportParameters`). `path` is one of:

- the folder of the tag, `<surface_dir>/<tag>`, with one HDF5 file per time
  step, as the solver writes it;
- an HDF5 file `<tag>.h5`: the folder packed by [`pack_steps`](@ref SegregatedVMSSolver.ExportUtility.pack_steps), or the
  export of an earlier version;
- a folder holding one of them (the folder `<tag>` first), or the CSV files
  of the former format (`<tag>_nodes_0.0.csv`, `<tag>_ph_<t>.csv`, ...).

The geometry is read at once; the fields are read on demand, one time step
at a time, so long runs fit in memory. The steps are those written when
`SurfaceData` is built: during a run, build it again to read the steps
written since.


- `s.nodes`, `s.normals`, `s.tangents`: 3 × N (z = 0 in 2D);
- `s.times`: the exported times, `s.fields`: the exported fields;
- `s.span`: extent of the faces along z in 3D, 1 in 2D;
- `read_field(s, name, k)`: field `name` at the time step `k`;
- `force_history(s)`: the forces computed by the solver (field `"force"`,
  HDF5 only).
"""
struct SurfaceData
    tag::String
    D::Int
    nodes::Matrix{Float64}
    normals::Matrix{Float64}
    tangents::Matrix{Float64}
    times::Vector{Float64}
    fields::Vector{String}
    span::Float64
    source::Union{HDF5Source,CSVSource}
end

function SurfaceData(path::AbstractString; tag::AbstractString="airfoil")
    isfile(path) && return read_hdf5_surface(PackedSeries(path))
    isdir(path) || error("$path is neither a file nor a folder")
    is_step_series(path) && return read_hdf5_surface(StepSeries(path))
    folder = joinpath(path, tag)
    is_step_series(folder) && return read_hdf5_surface(StepSeries(folder))
    h5 = joinpath(path, "$tag.h5")
    isfile(h5) && return read_hdf5_surface(PackedSeries(h5))
    return read_csv_surface(path, tag)
end

Base.show(io::IO, s::SurfaceData) = print(io, "SurfaceData($(s.tag): $(size(s.nodes, 2)) nodes, D=$(s.D), ",
    "$(length(s.times)) time steps, fields $(s.fields), $(s.source isa HDF5Source ? "HDF5" : "CSV"))")

# Pad a D × N matrix to 3 × N.
pad3(m::AbstractMatrix) = size(m, 1) == 3 ? Matrix{Float64}(m) : vcat(m, zeros(3 - size(m, 1), size(m, 2)))

# Extent of the nodes along z in 3D, 1 in 2D. Used when the file does not
# store the span: on a mesh periodic along z, the nodes of one end may be
# missing, and the extent is then one spanwise spacing short.
nodes_span(nodes::AbstractMatrix, D::Int) = D == 2 ? 1.0 : -(reverse(extrema(@view nodes[3, :]))...)

function read_hdf5_surface(series::Union{StepSeries,PackedSeries})
    h5open(geometry_file(series)) do f
        a = HDF5.attributes(f)
        fields = filter(!isempty, split(read(a["fields"]), ","))
        D = read(a["dimension"])
        nodes = pad3(read(f["nodes"]))
        span = haskey(a, "span") ? read(a["span"]) : nodes_span(nodes, D)
        SurfaceData(read(a["tag"]), D, nodes, pad3(read(f["normals"])), pad3(read(f["tangents"])),
            series.times, String.(fields), span, HDF5Source(series))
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
        fields, nodes_span(nodes, D), CSVSource(abspath(dir), files))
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
`"friction"`, a 3 × N matrix for `"uh"`, and for `"force"` the 3 × 2 matrix
of the pressure and viscous forces on the tag (see [`force_history`](@ref)).
"""
function read_field(s::SurfaceData, name::AbstractString, k::Integer)
    name in s.fields || throw(ArgumentError("field $name not exported for $(s.tag); fields: $(s.fields)"))
    return read_field(s.source, s, name, k)
end

function read_field(src::HDF5Source, s::SurfaceData, name, k)
    name == "force" && return pad3(hcat(read_step(src.series, "force_pressure", k), read_step(src.series, "force_viscous", k)))
    v = read_step(src.series, name, k)
    return name in SCALAR_FIELDS ? v : pad3(v)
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
    force_history(s::SurfaceData; steps=eachindex(s.times))

Force of the fluid on the tag at the time steps `steps`, as integrated by the
solver over the faces (field `"force"` of `ExportParameters`, HDF5 export):

- `pressure` = ∫_Γ -p n dΓ;
- `viscous` = ∫_Γ ν (∇u + ∇uᵀ)·n dΓ;

with `n` the unit normal from the body into the fluid, per unit density (the
solver's density is 1). In 2D they are forces per unit depth; in 3D, forces
on the whole tag (divide by `s.span` for forces per unit span). Returns
`(; time, pressure, viscous)`, with `pressure` and `viscous` 3 × n matrices.
"""
function force_history(s::SurfaceData; steps=eachindex(s.times))
    "force" in s.fields || throw(ArgumentError("the force is not exported for $(s.tag): " *
                                               "export it with ExportParameters(fieldexport=[[..., \"force\"]])"))
    k = collect(steps)
    series = s.source.series
    pressure, viscous = pad3(read_steps(series, "force_pressure", k)), pad3(read_steps(series, "force_viscous", k))
    return (; time=s.times[k], pressure, viscous)
end

"""
    surface_to_csv(s::SurfaceData, dir)
    surface_to_csv(file::AbstractString; dir=dirname(file))

Write a surface export in the former CSV format: `<tag>_nodes_0.0.csv`,
`<tag>_n_Γ_0.0.csv`, `<tag>_t_Γ_0.0.csv`, and `<tag>_<field>_<t>.csv` for
every field and time step. Vectors have the columns `x, y, z`, scalars the
column `p`, as the former export. The former format has no forces: the field
`"force"` is not written.
"""
function surface_to_csv(s::SurfaceData, dir::AbstractString)
    mkpath(dir)
    vector_table(m) = DataFrame(x=m[1, :], y=m[2, :], z=m[3, :])
    CSV.write(joinpath(dir, "$(s.tag)_nodes_0.0.csv"), vector_table(s.nodes))
    CSV.write(joinpath(dir, "$(s.tag)_n_Γ_0.0.csv"), vector_table(s.normals))
    CSV.write(joinpath(dir, "$(s.tag)_t_Γ_0.0.csv"), vector_table(s.tangents))
    for name in filter(!=("force"), s.fields), (k, t) in enumerate(s.times)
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
and the lines of the upper (`top`) and lower (`bottom`) sides, each ordered
along the chord from the leading edge to the trailing edge. Built by
[`airfoil_surface`](@ref).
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
  cubic crosses the surface, and depends on α. Kept to reproduce the former
  split.

Each side is ordered from the leading edge to the trailing edge by the
chordwise coordinate ξ = x cos α - y sin α (the upper and lower surfaces are
graphs over the chord, not over x: near the leading edge of a pitched
airfoil, x is not monotonic along the surface). At equal ξ, the base of a
blunt trailing edge normal to the chord, the nodes go towards the chord line.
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
    ξ, η = chord_frame(x, y, α)
    # ξ rounded to 1e-12 c, so that the nodes of a base normal to the chord tie
    # whatever the round-off, and are then ordered by their distance to it.
    along_chord(side, towards_chord) =
        side[sortperm(side; by=i -> (round(ξ[i] / (1e-12 * chord)), towards_chord * η[i]))]
    return AirfoilSurface(lines, x, y, nx, ny, along_chord(top, -1), along_chord(bottom, 1), α, chord)
end

"""
    chord_frame(x, y, α) -> (ξ, η)

Coordinates in the frame of the chord of an airfoil with its leading edge at
the origin, rotated by α: ξ along the chord, from the leading edge to the
trailing edge, and η normal to it, towards the upper side.
"""
chord_frame(x, y, α::Real) = (x .* cosd(α) .- y .* sind(α), x .* sind(α) .+ y .* cosd(α))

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
the upper and lower sides, from the leading edge to the trailing edge:
`(top, bottom)`.
"""
side_values(surf::AirfoilSurface, values::AbstractVector) = (values[surf.top], values[surf.bottom])

"Span average over the lines of `surf` of nodal values (3D), or the values themselves (2D)."
section_values(surf::AirfoilSurface, values::AbstractVector) =
    all(==(1) ∘ length, surf.lines) ? values[first.(surf.lines)] : span_average(values, surf.lines)


# ─────────────────────────────────────────────────────────────────────────────
# Coefficients
# ─────────────────────────────────────────────────────────────────────────────
#
# The force of the fluid on the wall is the integral of the traction of the
# stress σ = -p I + μ (∇u + ∇uᵀ), F = ∫_Γ σ·n dΓ, with n the unit normal from
# the body into the fluid. With the free stream along x, the drag is F_x and
# the lift F_y. The solver integrates it on the faces with the quadrature of
# the FE fields (field "force"); without it, `lift_drag` integrates the
# traction of the nodal values along the section.

"""
    pressure_coefficient(p; u0=1.0, rho=1.0, p_inf=0.0)

Cp = (p - p∞) / (½ ρ u0²). The pressure of the solver is 0 at the outlet.
"""
pressure_coefficient(p; u0::Real=1.0, rho::Real=1.0, p_inf::Real=0.0) = (p .- p_inf) ./ (0.5 * u0^2 * rho)

"""
    friction_coefficient(friction, μ; u0=1.0, rho=1.0)

Cf = μ (∂u/∂n)·t / (½ ρ u0²), from the exported friction (∂u/∂n)·t =
(∇uᵀ·n)·t, which is not multiplied by the viscosity. On the no-slip wall it
is the tangential traction of the viscous stress, t·μ(∇u + ∇uᵀ)·n: the other
term, (∂u/∂t)·n, is a derivative along the wall, where u = 0. Its sign is
that of the tangent t, which points downstream on the lower side and upstream
on the upper side: [`airfoil_coefficients`](@ref) changes the sign on the
upper side.
"""
friction_coefficient(friction, μ::Real; u0::Real=1.0, rho::Real=1.0) = friction ./ (0.5 * u0^2 * rho) .* μ

"""
    force_coefficients(pressure, viscous; u0=1.0, rho=1.0, chord=1.0, span=1.0)

Lift and drag coefficients of the pressure and viscous forces on a wall
(vectors of 2 or 3 components, for example the columns of
[`force_history`](@ref)), with the free stream along x:

    CD = F_x / (½ ρ u0² c b),    CL = F_y / (½ ρ u0² c b),

with `c` the chord and `b` the span (1 in 2D, where the forces are per unit
depth). Returns `(; CL, CD, CD_p, CD_f, CL_p, CL_f)`: the totals, and their
pressure (`_p`) and viscous (`_f`) parts.
"""
function force_coefficients(pressure::AbstractVector, viscous::AbstractVector; u0::Real=1.0, rho::Real=1.0,
    chord::Real=1.0, span::Real=1.0)

    qS = 0.5 * rho * u0^2 * chord * span
    CD_p, CL_p = pressure[1] / qS, pressure[2] / qS
    CD_f, CL_f = viscous[1] / qS, viscous[2] / qS
    return (; CL=CL_p + CL_f, CD=CD_p + CD_f, CD_p, CD_f, CL_p, CL_f)
end

"""
    lift_drag(surf::AirfoilSurface, cp_top, cp_bottom, cf_top, cf_bottom)

Lift and drag coefficients of the section from nodal values of Cp and Cf
(Cf positive downstream on both sides) on the sides of `surf`, for the
exports without the force: the integral of the traction over the closed
polygon through the nodes, with the values linear between consecutive nodes.
The polygon goes counterclockwise, along the lower side from the leading edge
to the trailing edge and back along the upper side; the segments between the
ends of the two sides close it at the trailing and leading edges. A segment
of length L, direction of travel t and outward normal n adds

    L (-Cp̄ n + Cf̄ t) / c,

with Cp̄ and Cf̄ the means of the values at its ends (Cf̄ along t). The drag is
the x component, the lift the y component.

It approximates, to second order in the node spacing, the force that the
solver integrates on the faces (see [`force_coefficients`](@ref)): the values
are linear between the nodes, the friction at a node shared by two faces is
that of one of them, the normal viscous stress 2μ ∂u_n/∂n (zero for a
divergence-free velocity) is left out, and in 3D the values are averaged
along each spanwise line with equal weights.

Returns `(; CL, CD, CD_p, CD_f, CL_p, CL_f)`.
"""
function lift_drag(surf::AirfoilSurface, cp_top, cp_bottom, cf_top, cf_bottom)
    # Counterclockwise: lower side LE → TE, upper side TE → LE. Along the upper
    # side the travel is upstream, so its Cf (positive downstream) changes sign.
    idx = [surf.bottom; reverse(surf.top)]
    x, y = surf.x[idx], surf.y[idx]
    cp = [cp_bottom; reverse(cp_top)]
    cf = [cf_bottom; -reverse(cf_top)]
    CD_p = CL_p = CD_f = CL_f = 0.0
    n = length(idx)
    for i in 1:n
        j = mod1(i + 1, n) # the last segment closes the polygon at the leading edge
        dx, dy = x[j] - x[i], y[j] - y[i]
        p̄, f̄ = (cp[i] + cp[j]) / 2, (cf[i] + cf[j]) / 2
        # L n = (dy, -dx), L t = (dx, dy)
        CD_p -= p̄ * dy
        CL_p += p̄ * dx
        CD_f += f̄ * dx
        CL_f += f̄ * dy
    end
    c = surf.chord
    return (; CL=(CL_p + CL_f) / c, CD=(CD_p + CD_f) / c, CD_p=CD_p / c, CD_f=CD_f / c, CL_p=CL_p / c, CL_f=CL_f / c)
end

"""
    separation_point(x, cf; x_min=0.25)

First x ≥ `x_min` where Cf changes sign (x from the leading edge to the
trailing edge), or 0.0 when there is none.
"""
function separation_point(x::AbstractVector, cf::AbstractVector; x_min::Real=0.25)
    for i in 1:length(cf)-1
        cf[i] * cf[i+1] < 0 && x[i] > x_min && return x[i]
    end
    return 0.0
end

# The method of the lift and drag: :integral (forces of the solver) or :nodes.
function force_method(s::SurfaceData, forces::Symbol)
    forces == :auto && return "force" in s.fields ? :integral : :nodes
    forces in (:integral, :nodes) || throw(ArgumentError("forces must be :auto, :integral or :nodes, got $forces"))
    return forces
end

# Time- and span-averaged Cf on both sides, positive downstream; zeros
# without the friction.
function friction_sides(s::SurfaceData, surf::AirfoilSurface, steps; μ, u0, rho)
    "friction" in s.fields || return zeros(length(surf.top)), zeros(length(surf.bottom))
    f = section_values(surf, time_average(s, "friction"; steps))
    cf_top, cf_bottom = side_values(surf, friction_coefficient(f, μ; u0, rho))
    return -cf_top, cf_bottom # the tangent points upstream on the upper side
end

"""
    airfoil_coefficients(s::SurfaceData, surf::AirfoilSurface; μ, u0=1.0, rho=1.0, steps=eachindex(s.times), x_sep_min=0.25, forces=:auto)

Pressure and friction coefficients on both sides, lift and drag coefficients
and separation point, averaged over the time steps `steps` (and along the
span in 3D). `μ` is the dynamic viscosity (ρ u0 c / Re).

The lift and drag come from `forces`:
- `:integral`: the forces that the solver integrated on the faces (field
  `"force"`), averaged over `steps` (see [`force_coefficients`](@ref)): the
  traction integral of the FE solution;
- `:nodes`: the integral of the traction of the averaged nodal values along
  the section (see [`lift_drag`](@ref)), an approximation;
- `:auto` (default): `:integral` when the force is exported, `:nodes` otherwise.

Returns a NamedTuple: `x_top, x_bottom` (x of the nodes), `xc_top, xc_bottom`
(chordwise position ξ/c), `cp_top, cp_bottom, cf_top, cf_bottom` (from the
leading edge to the trailing edge, Cf positive downstream), `CL, CD, CD_p,
CD_f, CL_p, CL_f` (totals, pressure and viscous parts), `x_sep`, and `forces`
(the method used).
"""
function airfoil_coefficients(s::SurfaceData, surf::AirfoilSurface; μ::Real, u0::Real=1.0, rho::Real=1.0,
    steps=eachindex(s.times), x_sep_min::Real=0.25, forces::Symbol=:auto)

    forces = force_method(s, forces)
    p = section_values(surf, time_average(s, "ph"; steps))
    cp_top, cp_bottom = side_values(surf, pressure_coefficient(p; u0, rho))
    cf_top, cf_bottom = friction_sides(s, surf, steps; μ, u0, rho)
    coefficients = if forces == :integral
        h = force_history(s; steps)
        force_coefficients(vec(mean(h.pressure; dims=2)), vec(mean(h.viscous; dims=2));
            u0, rho, chord=surf.chord, span=s.span)
    else
        lift_drag(surf, cp_top, cp_bottom, cf_top, cf_bottom)
    end
    x_top, x_bottom = surf.x[surf.top], surf.x[surf.bottom]
    ξ, _ = chord_frame(surf.x, surf.y, surf.α)
    xc_top, xc_bottom = ξ[surf.top] ./ surf.chord, ξ[surf.bottom] ./ surf.chord
    return (; x_top, x_bottom, xc_top, xc_bottom, cp_top, cp_bottom, cf_top, cf_bottom, coefficients...,
        x_sep=separation_point(x_top, cf_top; x_min=x_sep_min), forces)
end

"""
    coefficient_history(s::SurfaceData, surf::AirfoilSurface; μ, u0=1.0, rho=1.0, steps=eachindex(s.times), x_sep_min=0.25, forces=:auto)

Lift and drag coefficients and separation point at each time step of
`steps` (span-averaged in 3D), with the forces of `forces` as in
[`airfoil_coefficients`](@ref). With the forces of the solver, the
coefficients of all the steps are read at once, and only the friction is read
step by step, for the separation point. Returns a NamedTuple of vectors:
`time, CL, CD, CD_p, CD_f, CL_p, CL_f, x_sep`.
"""
function coefficient_history(s::SurfaceData, surf::AirfoilSurface; μ::Real, u0::Real=1.0, rho::Real=1.0,
    steps=eachindex(s.times), x_sep_min::Real=0.25, forces::Symbol=:auto)

    forces = force_method(s, forces)
    if forces == :integral
        h = force_history(s; steps)
        c = [force_coefficients(h.pressure[:, i], h.viscous[:, i]; u0, rho, chord=surf.chord, span=s.span)
             for i in eachindex(h.time)]
        x_top = surf.x[surf.top]
        x_sep = [separation_point(x_top, first(friction_sides(s, surf, k:k; μ, u0, rho)); x_min=x_sep_min)
                 for k in steps]
    else
        c = [airfoil_coefficients(s, surf; μ, u0, rho, steps=k:k, x_sep_min, forces) for k in steps]
        x_sep = [ci.x_sep for ci in c]
    end
    history(name) = [getfield(ci, name) for ci in c]
    return (; time=s.times[collect(steps)], CL=history(:CL), CD=history(:CD), CD_p=history(:CD_p),
        CD_f=history(:CD_f), CL_p=history(:CL_p), CL_f=history(:CL_f), x_sep)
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
