module CreateVtu

export create_pvd_file
export create_vtu_file

# Name of the fields written by the solver at time t:
#   <case>_<t>_.vtu.pvtu  (+ the folder <case>_<t>_.vtu with one piece per part)
#   <case>_<t>_.vtu       (a single part)
const SOLUTION_FILE = r"^(?<case>.+)_(?<time>[^_]+)_\.vtu(?:\.pvtu)?$"

"""
    solution_files(results_dir) -> Dict{String,Vector{Pair{Float64,String}}}

The time series written by the solver in `results_dir`, by case: the
`time => file name` pairs of each case, sorted by time.
"""
function solution_files(results_dir::AbstractString)
    series = Dict{String,Vector{Pair{Float64,String}}}()
    for file in readdir(results_dir)
        isdir(joinpath(results_dir, file)) && continue # the pieces of a .pvtu
        m = match(SOLUTION_FILE, file)
        m === nothing && continue
        t = tryparse(Float64, m[:time])
        t === nothing && continue
        push!(get!(series, m[:case], Pair{Float64,String}[]), t => file)
    end
    foreach(sort!, values(series))
    return series
end

xml_escape(s::AbstractString) =
    replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")

# Path of `file` as written in a .pvd in `pvd_dir`: relative, with '/' (also
# read by ParaView on Windows); absolute when they are on different drives.
function pvd_path(file::AbstractString, pvd_dir::AbstractString)
    path = first(splitdrive(file)) == first(splitdrive(pvd_dir)) ? relpath(file, pvd_dir) : file
    return replace(path, '\\' => '/')
end

"""
    create_pvd_file(results_dir="Results_vtu"; case=nothing, step=1, pvd_file=nothing) -> String

Write a ParaView collection (`.pvd`) of the fields that the solver wrote to
`results_dir`, ordered by time, so that ParaView opens them as one time
series. Returns the path of the `.pvd` file.

- `case`: the case to collect (e.g. `"Airfoil"`), needed only when
  `results_dir` holds the results of several cases.
- `step`: keep one time step every `step`.
- `pvd_file`: where to write the collection; by default `<case>.pvd` in
  the folder that contains `results_dir`. The data files are referenced
  relative to it.

```julia
using SegregatedVMSSolver.CreateVtu
create_pvd_file("Results_vtu")             # writes ./Airfoil.pvd
create_pvd_file("Results_vtu"; step=10)    # one step every 10
```
"""
function create_pvd_file(results_dir::AbstractString="Results_vtu";
    case::Union{Nothing,AbstractString}=nothing, step::Integer=1,
    pvd_file::Union{Nothing,AbstractString}=nothing)

    step >= 1 || throw(ArgumentError("step must be >= 1, got $step"))
    series = solution_files(results_dir)
    isempty(series) && error("no solution files (<case>_<time>_.vtu[.pvtu]) in $results_dir")

    if case === nothing
        length(series) == 1 ||
            error("$results_dir holds several cases $(sort(collect(keys(series)))): choose one with `case`")
        case = only(keys(series))
    end
    haskey(series, case) || error("no files of case $case in $results_dir")

    pvd = something(pvd_file, joinpath(dirname(abspath(results_dir)), case * ".pvd"))
    pvd_dir = dirname(abspath(pvd))

    open(pvd, "w") do io
        println(io, """<?xml version="1.0"?>""")
        println(io, """<VTKFile type="Collection" version="1.0" byte_order="LittleEndian">""")
        println(io, "  <Collection>")
        for (t, file) in series[case][1:step:end]
            path = pvd_path(joinpath(abspath(results_dir), file), pvd_dir)
            println(io, """    <DataSet timestep="$t" part="0" file="$(xml_escape(path))"/>""")
        end
        println(io, "  </Collection>")
        println(io, "</VTKFile>")
    end
    return pvd
end

"""
    create_vtu_file(results_dir; step=1)

Former name of [`create_pvd_file`](@ref), kept for existing scripts.
"""
create_vtu_file(results_dir::AbstractString; kwargs...) = create_pvd_file(results_dir; kwargs...)

end
