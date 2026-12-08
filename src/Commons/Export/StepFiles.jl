# Time series of the HDF5 exports (surface export, profile lines) written as
# one file per step, so that they can be read while the run writes them.
#
# The series `name` in `dir` is the folder `<dir>/<name>/`:
#
#   geometry.h5         attributes, and the datasets that do not change in time
#   <name>_<t>.h5       the datasets of the step at time t (attribute `time`)
#
# Each file is written once, under a temporary name (`<file>.tmp`), then
# renamed: a reader sees only complete files, which never change afterwards.
# A single file extended at every step can be read in an inconsistent state
# while the run writes it ("File has been truncated"), and a run stopped while
# it writes can leave the whole file unreadable; here a stopped run leaves at
# most a `.tmp` file, removed by the next run.
#
# The time of a step is in its file name (`string(t)`, which parses back to
# the same Float64): a reader lists the steps without opening them.
#
# `pack_steps` writes a series as one file, with the datasets of the steps
# stacked along a last dimension and a dataset `time`: the layout of the
# single-file export of earlier versions, which the readers read as well
# (`PackedSeries`).

const GEOMETRY_FILE = "geometry.h5"
const TMP_SUFFIX = ".tmp"

"Folder of the series `name` in `dir`."
series_dir(dir::AbstractString, name::AbstractString) = joinpath(dir, name)

step_file(series::AbstractString, name::AbstractString, t::Float64) = joinpath(series, "$(name)_$(t).h5")

is_step_series(path::AbstractString) = isdir(path) && isfile(joinpath(path, GEOMETRY_FILE))

"""
    write_h5_atomic(fill!, file) -> file

Writes the HDF5 file `file`, filled by `fill!(f)`, under a temporary name,
then renames it to `file`.
"""
function write_h5_atomic(fill!::Function, file::AbstractString)
    tmp = file * TMP_SUFFIX
    h5open(fill!, tmp, "w")
    mv(tmp, file; force=true)
    return file
end

# Time of a step file `<name>_<t>.h5`, nothing for the other files.
function step_time(filename::AbstractString)
    (endswith(filename, ".h5") && filename != GEOMETRY_FILE) || return nothing
    i = findlast('_', filename)
    i === nothing && return nothing
    return tryparse(Float64, chop(SubString(filename, nextind(filename, i)); tail=3))
end

"""
    step_files(series) -> Vector{Pair{Float64,String}}

The step files of the folder `series`, `time => path`, sorted by time.
"""
function step_files(series::AbstractString)
    found = Pair{Float64,String}[]
    for f in readdir(series)
        t = step_time(f)
        t === nothing || push!(found, t => joinpath(series, f))
    end
    return sort!(found; by=first)
end

"""
    start_series(series, label, restart_time, check) -> Bool

Main part. Prepares the folder `series` of an export (`label` names it in the
log). Without `restart_time`, the steps of an earlier run in the folder are
removed. With it, the series in the folder is continued: `check(f)` must
throw when its geometry file `f` is not that of this run; the steps after
`restart_time` are removed. Returns true when the geometry must be written.
"""
function start_series(series::AbstractString, label::AbstractString, restart_time::Union{Nothing,Float64}, check::Function)
    mkpath(series)
    foreach(f -> endswith(f, TMP_SUFFIX) && rm(joinpath(series, f)), readdir(series))
    geometry = joinpath(series, GEOMETRY_FILE)
    steps = step_files(series)
    if restart_time !== nothing && isfile(geometry)
        h5open(check, geometry)
        tol = 1e-9 * max(1.0, abs(restart_time))
        later = [file for (t, file) in steps if t > restart_time + tol]
        foreach(rm, later)
        @info "$label: continuing $series after t = $restart_time ($(length(steps) - length(later)) steps kept, $(length(later)) removed)"
        return false
    end
    if restart_time !== nothing && isfile(series * ".h5")
        @warn "$label: $(series).h5 is a single-file export of an earlier version: it is kept as it is, " *
              "and this run writes its steps to $series"
    end
    isempty(steps) || @info "$label: removing the $(length(steps)) steps of an earlier run in $series"
    foreach(rm ∘ last, steps)
    isfile(geometry) && rm(geometry)
    return true
end

"""
    write_step_file(fill!, series, name, t)

Main part. Writes the file of the step at time `t` of the series `name` in
the folder `series`; `fill!(f)` writes its datasets.
"""
function write_step_file(fill!::Function, series::AbstractString, name::AbstractString, t::Float64)
    write_h5_atomic(step_file(series, name, t)) do f
        HDF5.attrs(f)["time"] = t
        fill!(f)
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# Reading

"""
    StepSeries(dir)

A series stored as one file per step in the folder `dir`. The steps are those
complete when it is built: build it again to see the steps written since.
"""
struct StepSeries
    dir::String
    times::Vector{Float64}
    files::Vector{String}
end

function StepSeries(dir::AbstractString)
    is_step_series(dir) || error("$dir is not a folder of steps (no $GEOMETRY_FILE)")
    steps = step_files(dir)
    return StepSeries(abspath(dir), first.(steps), last.(steps))
end

"""
    PackedSeries(file)

A series stored in one file: the datasets of the steps stacked along their
last dimension, and a dataset `time` (see [`pack_steps`](@ref)).
"""
struct PackedSeries
    file::String
    times::Vector{Float64}
end

PackedSeries(file::AbstractString) = PackedSeries(abspath(file), h5open(f -> read(f["time"]), file))

"""
    open_series(path)

The series stored at `path`: a file, or a folder of steps.
"""
function open_series(path::AbstractString)
    isfile(path) && return PackedSeries(path)
    is_step_series(path) && return StepSeries(path)
    error("$path is neither an HDF5 file nor a folder of steps (with $GEOMETRY_FILE)")
end

series_path(s::StepSeries) = s.dir
series_path(s::PackedSeries) = s.file

"File holding the attributes and the geometry of a series."
geometry_file(s::StepSeries) = joinpath(s.dir, GEOMETRY_FILE)
geometry_file(s::PackedSeries) = s.file

last_slice(ds, k) = ds[ntuple(_ -> Colon(), ndims(ds) - 1)..., k]

"""
    read_step(s, name, k)

Dataset `name` of the step `k` of the series `s`.
"""
read_step(s::StepSeries, name::AbstractString, k::Integer) = h5open(f -> read(f[name]), s.files[k])
read_step(s::PackedSeries, name::AbstractString, k::Integer) = h5open(f -> last_slice(f[name], k), s.file)

"""
    read_steps(s, name, steps)

Dataset `name` of the steps `steps` of the series `s`, stacked along a last
dimension.
"""
function read_steps(s::StepSeries, name::AbstractString, steps)
    values = [read_step(s, name, k) for k in steps]
    isempty(values) && return zeros(0, 0)
    return cat(values...; dims=ndims(first(values)) + 1)
end

function read_steps(s::PackedSeries, name::AbstractString, steps)
    return h5open(s.file) do f
        ds = f[name]
        read(ds)[ntuple(_ -> Colon(), ndims(ds) - 1)..., collect(steps)]
    end
end

"""
    pack_steps(dir; file=dir * ".h5") -> file

Writes the series of the folder `dir` (one file per step, as the solver
writes the surface export and the profile lines) to one HDF5 file: its
attributes and geometry, a dataset `time`, and the datasets of the steps
stacked along a last dimension. This is the layout of the single-file export
of earlier versions; [`SurfaceData`](@ref SegregatedVMSSolver.ReadAirfoilResults.SurfaceData)
and [`ProfileData`](@ref) read it as they read the folder.

Packing keeps the number of files small, for an archive or a file system
with a quota on the number of files. It can run while the solver writes the
folder: it packs the steps complete when it starts.
"""
function pack_steps(dir::AbstractString; file::AbstractString=rstrip(dir, ['/', '\\']) * ".h5")
    s = StepSeries(dir)
    T = length(s.files)
    return write_h5_atomic(file) do out
        h5open(geometry_file(s)) do g
            a = HDF5.attrs(g)
            for key in keys(a)
                HDF5.attrs(out)[key] = a[key]
            end
            for name in keys(g)
                out[name] = read(g[name])
            end
        end
        out["time"] = s.times
        T == 0 && return
        datasets = h5open(s.files[1]) do f
            Dict(name => create_dataset(out, name, eltype(f[name]), (size(f[name])..., T)) for name in keys(f))
        end
        for (k, step) in enumerate(s.files)
            h5open(step) do f
                for (name, ds) in datasets
                    v = read(f[name])
                    ds[ntuple(_ -> Colon(), ndims(v))..., k] = v
                end
            end
        end
    end
end
