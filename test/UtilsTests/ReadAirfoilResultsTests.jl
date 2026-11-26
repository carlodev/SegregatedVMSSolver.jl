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

same_data(a::SurfaceData, b::SurfaceData) = a.nodes == b.nodes && a.normals == b.normals && a.times == b.times &&
    a.fields == b.fields && all(read_field(a, f, k) == read_field(b, f, k) for f in a.fields, k in eachindex(a.times))

# Coefficients of the stored results with the former side rule; the values
# are those of the former post-processing (ReadAirfoilResults before the
# rewrite).
const FORMER = Dict("Results2D" => (nodes=280, lines=280, CL=12.382041424903669, CD=8.361075539782544),
                    "Results3D" => (nodes=4930, lines=290, CL=0.699030348901402, CD=0.031485584072255))

@testset "airfoil wall, $dir" for dir in ("Results2D", "Results3D")
    path = joinpath(@__DIR__, dir)
    Re, u0, c, rho, α = 500_000, 1.0, 1.0, 1.0, 1.0
    μ = u0 * c * rho / Re

    s = SurfaceData(path)
    @test s.tag == "airfoil"
    @test size(s.nodes) == (3, FORMER[dir].nodes)
    @test s.fields == ["uh", "ph", "friction"]
    @test length(s.times) == 2
    @test time_steps(s; from=s.times[2]) == [2]
    @test size(read_field(s, "uh", 1)) == (3, FORMER[dir].nodes)
    @test time_average(s, "ph") ≈ (read_field(s, "ph", 1) .+ read_field(s, "ph", 2)) ./ 2

    lines = spanwise_lines(s)
    @test length(lines) == FORMER[dir].lines
    @test sort(reduce(vcat, lines)) == 1:FORMER[dir].nodes

    former = airfoil_surface(s; α, chord=c, method=:threshold)
    r = airfoil_coefficients(s, former; μ, u0, rho)
    @test r.CL ≈ FORMER[dir].CL rtol = 1e-12
    @test r.CD ≈ FORMER[dir].CD rtol = 1e-12
    @test issorted(r.x_top) && issorted(r.x_bottom)
    h = coefficient_history(s, former; μ, u0, rho)
    @test h.time == s.times
    @test length(h.CL) == 2

    surf = airfoil_surface(s; α, chord=c) # normals
    @test length(surf.top) + length(surf.bottom) == length(lines)
    # Every node of the upper side has a normal pointing up, and vice versa,
    # except the nodes where the normal is nearly along the chord.
    up = surf.nx .* sind(α) .+ surf.ny .* cosd(α)
    @test all(i -> up[i] > -0.1, surf.top)
    @test all(i -> up[i] < 0.1, surf.bottom)
    rn = airfoil_coefficients(s, surf; μ, u0, rho)
    @test isfinite(rn.CL) && isfinite(rn.CD)

    mktempdir() do tmp
        # The same data from an HDF5 file of the solver's layout ...
        h5 = SurfaceData(write_hdf5(s, joinpath(tmp, "airfoil.h5")))
        @test same_data(h5, s)
        @test SurfaceData(tmp).source isa ReadAirfoilResults.HDF5Source
        @test airfoil_coefficients(h5, airfoil_surface(h5; α, method=:threshold); μ).CL == r.CL
        # ... and written back to CSV.
        csv = joinpath(tmp, "csv")
        surface_to_csv(h5, csv)
        @test same_data(SurfaceData(csv), s)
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
