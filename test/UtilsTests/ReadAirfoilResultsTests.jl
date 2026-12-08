module ReadAirfoilResultsTests

using Test
using HDF5
using SegregatedVMSSolver
using SegregatedVMSSolver.ReadAirfoilResults

const SCALARS = ("ph", "friction")

# Write `s` in the layout of the solver's HDF5 surface export.
function write_hdf5(s::SurfaceData, file)
    D, N = s.D, size(s.nodes, 2)
    h5open(file, "w") do f
        f["nodes"] = s.nodes[1:D, :]
        f["normals"] = s.normals[1:D, :]
        f["tangents"] = s.tangents[1:D, :]
        f["owner"] = ones(Int32, N)
        a = HDF5.attributes(f)
        a["tag"], a["dimension"], a["order"], a["fields"] = s.tag, D, 1, join(s.fields, ",")
        f["time"] = s.times
        for name in s.fields
            values = [read_field(s, name, k) for k in eachindex(s.times)]
            f[name] = name in SCALARS ? reduce(hcat, values) : cat((v[1:D, :] for v in values)...; dims=3)
        end
    end
    return file
end

# Write `s` in the layout of the solver's export: one file per step in the
# folder `dir`, and the geometry.
function write_steps(s::SurfaceData, dir; forces=nothing)
    D, N = s.D, size(s.nodes, 2)
    mkpath(dir)
    h5open(joinpath(dir, "geometry.h5"), "w") do f
        f["nodes"] = s.nodes[1:D, :]
        f["normals"] = s.normals[1:D, :]
        f["tangents"] = s.tangents[1:D, :]
        f["owner"] = ones(Int32, N)
        a = HDF5.attributes(f)
        a["tag"], a["dimension"], a["order"] = s.tag, D, 1
        a["fields"] = join(forces === nothing ? s.fields : [s.fields; "force"], ",")
    end
    for (k, t) in enumerate(s.times)
        h5open(joinpath(dir, "$(s.tag)_$(t).h5"), "w") do f
            HDF5.attributes(f)["time"] = t
            for name in s.fields
                v = read_field(s, name, k)
                f[name] = name in SCALARS ? v : v[1:D, :]
            end
            if forces !== nothing
                f["force_pressure"], f["force_viscous"] = forces.pressure[:, k], forces.viscous[:, k]
            end
        end
    end
    return dir
end

same_data(a::SurfaceData, b::SurfaceData) = a.nodes == b.nodes && a.normals == b.normals && a.times == b.times &&
    a.fields == b.fields && all(read_field(a, f, k) == read_field(b, f, k) for f in a.fields, k in eachindex(a.times))

# The stored results: a 2D airfoil at α = 1° and a 3D one at α = 5° (the
# trailing edge is at (cos α, -sin α)), exported in the former CSV format,
# without the force.
const STORED = Dict("Results2D" => (nodes=280, lines=280, α=1.0), "Results3D" => (nodes=4930, lines=290, α=5.0))

@testset "airfoil wall, $dir" for dir in ("Results2D", "Results3D")
    path = joinpath(@__DIR__, dir)
    Re, u0, c, rho = 500_000, 1.0, 1.0, 1.0
    α = STORED[dir].α
    μ = u0 * c * rho / Re

    s = SurfaceData(path)
    @test s.tag == "airfoil"
    @test size(s.nodes) == (3, STORED[dir].nodes)
    @test s.fields == ["uh", "ph", "friction"]
    @test s.span == (dir == "Results2D" ? 1.0 : 0.2)
    @test length(s.times) == 2
    @test time_steps(s; from=s.times[2]) == [2]
    @test size(read_field(s, "uh", 1)) == (3, STORED[dir].nodes)
    @test time_average(s, "ph") ≈ (read_field(s, "ph", 1) .+ read_field(s, "ph", 2)) ./ 2

    lines = spanwise_lines(s)
    @test length(lines) == STORED[dir].lines
    @test sort(reduce(vcat, lines)) == 1:STORED[dir].nodes

    surf = airfoil_surface(s; α, chord=c) # normals
    @test length(surf.top) + length(surf.bottom) == length(lines)
    # Every node of the upper side has a normal pointing up, and vice versa,
    # except the nodes where the normal is nearly along the chord.
    up = surf.nx .* sind(α) .+ surf.ny .* cosd(α)
    @test all(i -> up[i] > -0.1, surf.top)
    @test all(i -> up[i] < 0.1, surf.bottom)

    r = airfoil_coefficients(s, surf; μ, u0, rho)
    @test r.forces == :nodes # no force in the export
    @test issorted(r.xc_top) && issorted(r.xc_bottom)
    @test r.CL ≈ r.CL_p + r.CL_f && r.CD ≈ r.CD_p + r.CD_f
    @test r.CD_f > 0 # the friction drags the airfoil downstream
    @test lift_drag(surf, r.cp_top, r.cp_bottom, r.cf_top, r.cf_bottom).CL == r.CL
    # The polygon is closed: a uniform pressure exerts no force.
    shifted = lift_drag(surf, r.cp_top .+ 1, r.cp_bottom .+ 1, r.cf_top, r.cf_bottom)
    @test shifted.CL ≈ r.CL atol = 1e-12
    @test shifted.CD ≈ r.CD atol = 1e-12
    @test_throws ArgumentError airfoil_coefficients(s, surf; μ, forces=:integral)

    h = coefficient_history(s, surf; μ, u0, rho)
    @test h.time == s.times
    @test (h.CL[1] + h.CL[2]) / 2 ≈ r.CL # linear in the fields
    @test (h.CD_f[1] + h.CD_f[2]) / 2 ≈ r.CD_f

    former = airfoil_surface(s; α, chord=c, method=:threshold)
    @test isfinite(airfoil_coefficients(s, former; μ, u0, rho).CL)

    mktempdir() do tmp
        # The same data from an HDF5 file of the solver's layout ...
        h5 = SurfaceData(write_hdf5(s, joinpath(tmp, "airfoil.h5")))
        @test same_data(h5, s)
        @test SurfaceData(tmp).source isa ReadAirfoilResults.HDF5Source
        @test airfoil_coefficients(h5, airfoil_surface(h5; α); μ).CL == r.CL
        # ... and written back to CSV.
        csv = joinpath(tmp, "csv")
        surface_to_csv(h5, csv)
        @test same_data(SurfaceData(csv), s)

        # One file per step, as the solver writes it: read from the folder of
        # the tag, or from the folder that holds it (before airfoil.h5).
        steps = write_steps(s, joinpath(tmp, "airfoil"))
        @test same_data(SurfaceData(steps), s)
        @test SurfaceData(tmp).source.series isa ReadAirfoilResults.StepSeries
        @test same_data(SurfaceData(tmp), s)
        # A step written since is read by a new SurfaceData.
        cp(joinpath(steps, "airfoil_$(s.times[2]).h5"), joinpath(steps, "airfoil_9.5.h5"))
        @test SurfaceData(steps).times == [s.times; 9.5]
        rm(joinpath(steps, "airfoil_9.5.h5"))
        # Files that are not steps are left out.
        touch(joinpath(steps, "airfoil_0.3.h5.tmp"))
        @test SurfaceData(steps).times == s.times
        # Packed into one file.
        packed = pack_steps(steps; file=joinpath(tmp, "packed.h5"))
        @test same_data(SurfaceData(packed), s)
    end
end

# The integral of lift_drag on a polygon: for Cp = x (or y), linear between
# the nodes, -∮ Cp n ds = -∫ ∇Cp dA = (-A, 0) (or (0, -A)), with A the area
# of the polygon, whatever the nodes.
@testset "lift_drag on an ellipse" begin
    θ = (0.5:59.5) .* (2π / 60) # no node on the chord line: the polygon is symmetric
    x, y = 0.5 .- 0.5 .* cos.(θ), 0.1 .* sin.(θ) # leading edge at the origin, chord 1
    order(i) = i[sortperm(x[i])]
    top, bottom = order(findall(>(0), y)), order(findall(<(0), y))
    surf = AirfoilSurface([[i] for i in eachindex(x)], x, y, zeros(60), zeros(60), top, bottom, 0.0, 1.0)
    xs, ys = [x; x[1]], [y; y[1]]
    A = abs(sum(xs[i] * ys[i+1] - xs[i+1] * ys[i] for i in 1:60)) / 2
    zt, zb = zeros(length(top)), zeros(length(bottom))
    r = lift_drag(surf, x[top], x[bottom], zt, zb)
    @test r.CD ≈ -A && abs(r.CL) < 1e-14
    r = lift_drag(surf, y[top], y[bottom], zt, zb)
    @test r.CL ≈ -A && abs(r.CD) < 1e-14
    # A uniform Cf, positive downstream: no lift on the symmetric section, and
    # a drag equal to the chordwise extent of the two sides (the closing
    # segments are normal to the chord, where Cf changes direction).
    r = lift_drag(surf, zt, zb, ones(length(top)), ones(length(bottom)))
    @test abs(r.CL) < 1e-14
    @test r.CD_f ≈ (x[top[end]] - x[top[1]]) + (x[bottom[end]] - x[bottom[1]])
end

# The forces of the solver: the coefficients come from them.
@testset "forces of the solver" begin
    s = SurfaceData(joinpath(@__DIR__, "Results2D"))
    α, μ = 1.0, 1 / 500_000
    mktempdir() do tmp
        file = write_hdf5(s, joinpath(tmp, "airfoil.h5"))
        pressure, viscous = [0.3 0.5; 0.2 0.6], [0.01 0.03; -0.002 0.004] # D × T
        h5open(file, "r+") do f
            f["force_pressure"], f["force_viscous"] = pressure, viscous
            HDF5.delete_attribute(f, "fields")
            a = HDF5.attributes(f)
            a["fields"], a["span"], a["nu"] = "uh,ph,friction,force", 1.0, μ
        end
        h5 = SurfaceData(file)
        @test h5.fields == ["uh", "ph", "friction", "force"]
        surf = airfoil_surface(h5; α)
        u0, rho = 2.0, 1.5
        q = 0.5 * rho * u0^2
        r = airfoil_coefficients(h5, surf; μ, u0, rho)
        @test r.forces == :integral
        @test r.CD ≈ (0.4 + 0.02) / q && r.CL ≈ (0.4 + 0.001) / q
        @test r.CD_p ≈ 0.4 / q && r.CD_f ≈ 0.02 / q && r.CL_p ≈ 0.4 / q && r.CL_f ≈ 0.001 / q
        @test airfoil_coefficients(h5, surf; μ, u0, rho, forces=:nodes).CL ==
              airfoil_coefficients(s, surf; μ, u0, rho).CL
        h = coefficient_history(h5, surf; μ, u0, rho)
        @test h.CD ≈ [0.31, 0.53] ./ q && h.CL ≈ [0.198, 0.604] ./ q
        @test h.x_sep == coefficient_history(s, surf; μ, u0, rho).x_sep
        @test force_coefficients(pressure[:, 1], viscous[:, 1]; u0, rho, chord=2.0, span=3.0).CD ≈ 0.31 / (6q)
        # The former CSV format has no forces.
        surface_to_csv(h5, joinpath(tmp, "csv"))
        @test SurfaceData(joinpath(tmp, "csv")).fields == ["uh", "ph", "friction"]
        # The same forces from one file per step.
        steps = SurfaceData(write_steps(s, joinpath(tmp, "steps"); forces=(; pressure, viscous)))
        @test steps.fields == ["uh", "ph", "friction", "force"]
        @test force_history(steps) == force_history(h5)
        @test force_history(steps; steps=2:2).pressure == force_history(h5; steps=2:2).pressure
        @test read_field(steps, "force", 2) == read_field(h5, "force", 2)
    end
end

@testset "volume tag" begin
    s = SurfaceData(joinpath(@__DIR__, "Results3D"); tag="topairfoil")
    @test s.fields == ["uh"]

    nodes, times, U = probe(s, (0.5, 0.1))
    @test size(U) == (length(times), length(nodes), 3)
    @test issorted(s.nodes[3, nodes])

    plane, tke = plane_tke(s; z=0.1)
    @test length(tke) == length(plane)
    @test all(>=(0), tke)

    ux = time_average(s, "uh")[1, :]
    x, y, v = interpolate_plane(s, ux, 0.1; xlims=(0.5, 1.0), ylims=(-0.018, 0.15), nx=20, ny=25)
    @test length(x) == length(y) == length(v) == 500

    if Base.find_package("FFTW") !== nothing
        @eval using FFTW
        psd, freqs = Base.invokelatest(compute_PSD, U, collect(0.0:0.001:0.001*(length(times)-1)))
        @test length(psd) == length(freqs) == length(times)
    end
end

end #end module
