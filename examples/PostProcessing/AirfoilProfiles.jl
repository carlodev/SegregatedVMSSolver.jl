# Post-processing of the profile lines of an airfoil simulation: mean velocity
# and Reynolds stresses on lines normal to the chord, boundary-layer
# thicknesses and reverse flow, the wake deficit, and the time series of a
# point for its spectrum.
#
# Run it in the folder where the simulation ran: examples/2D/Airfoil2D.jl and
# examples/3D/Airfoil3D.jl write the folders Results/body and Results/wake (one
# file per sample: this script also runs during the simulation). In 3D the
# profiles are averaged over the spanwise positions of the lines. See "Profile
# lines" in the documentation of ExportParameters.

using SegregatedVMSSolver
using Printf

body = ProfileData("Results/body")
wake = ProfileData("Results/wake")
println(body)
println(wake)

# Statistics over the second half of the run, in the chord frame: mean velocity
# (u along the chord, v normal to it, w) and Reynolds stresses (uu, vv, uv in
# 2D; uu, vv, ww, uv, uw, vw in 3D), one column per point.
t_start = body.times[end] / 2
st = profile_statistics(body; from=t_start)
println("$(st.nsamples) samples from t = $t_start, stresses $(st.components)")

trapz(x, f) = sum((x[2:end] .- x[1:end-1]) .* (f[2:end] .+ f[1:end-1]) ./ 2)

# Boundary layer on each side: the edge is the point of maximum mean velocity
# along the chord, ue; displacement and momentum thicknesses up to it. A
# negative velocity off the wall (the first point, where u = 0) is reverse
# flow (separation).
for side in (:top, :bottom)
    println("\n$side side:   x/c      δ*/c       θ/c       H    min u/ue   max uu/ue²")
    for xc in unique(body.xc)
        p = line_profile(body, st.mean, xc; side)       # averaged over z in 3D
        r = line_profile(body, st.stress, xc; side)
        u, s = p.values[1, :], p.distance                # s: distance from the wall, in chords
        e = argmax(u)
        ue = u[e]
        δ = trapz(s[1:e], 1 .- u[1:e] ./ ue)
        θ = trapz(s[1:e], u[1:e] ./ ue .* (1 .- u[1:e] ./ ue))
        @printf("%18.3f %10.5f %10.5f %7.3f %9.4f %11.5f\n", p.xc, δ, θ, δ / θ, minimum(u[2:e]) / ue, maximum(r.values[1, :]) / ue^2)
    end
end

# Wake: the top and bottom lines both start on the chord line; joined, they
# cross the wake. Deficit from the free stream (|u_in| = 1), along the chord.
stw = profile_statistics(wake; from=t_start)
println("\nwake:  x/c   max deficit   at y/c")
for xc in unique(wake.xc)
    top = line_profile(wake, stw.mean, xc; side=:top)
    bottom = line_profile(wake, stw.mean, xc; side=:bottom)
    y = [reverse(bottom.y); top.y[2:end]]
    deficit = 1 .- [reverse(bottom.values[1, :]); top.values[1, 2:end]]
    i = argmax(deficit)
    @printf("%10.2f %12.4f %10.4f\n", xc, deficit[i], y[i])
end

# Time series of the 10th point of the top line at x/c = 0.7, at every z of the
# station (one point in 2D): uh[c, point, sample], components in the chord frame.
lines = findall(l -> body.side[l] == 1 && isapprox(body.xc[l], 0.7; atol=1e-9), eachindex(body.xc))
points = [(l - 1) * body.npoints + 10 for l in lines]
U = stack([read_profile_field(body, "uh", k)[:, points] for k in eachindex(body.times)]) # D × length(points) × samples
println("\nx/c = 0.7, y/c = $(round(body.y[points[1]]; digits=5)): $(size(U, 3)) samples at $(length(points)) spanwise positions")

# Spectrum of the turbulent kinetic energy at that point, averaged over z
# (needs FFTW in the active environment; the samples are equally spaced when
# `every` did not change):
# using FFTW
# using SegregatedVMSSolver.ReadAirfoilResults: compute_PSD
# PSD, freq = compute_PSD(permutedims(U, (3, 2, 1)), body.times)

# Plots (needs Plots.jl in the active environment):
# using Plots
# p = line_profile(body, st.mean, 0.7; side=:top)
# plot(p.values[1, :], p.distance; xlabel="u / U∞", ylabel="distance from the wall / c", label="x/c = 0.7")
# r = line_profile(body, st.stress, 0.7; side=:top)
# plot(r.values[1, :], r.distance; xlabel="u'u' / U∞²", ylabel="distance from the wall / c", label="x/c = 0.7")
