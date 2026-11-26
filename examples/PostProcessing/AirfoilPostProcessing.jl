# Post-processing of an airfoil simulation: pressure and friction coefficients,
# lift and drag, separation point.
#
# Run it in the folder where the simulation ran (examples/2D/Airfoil2D.jl
# writes Results/airfoil.h5). Results folders of the former CSV export are
# read the same way. See the "Post Processing" page of the documentation.

using SegregatedVMSSolver
using SegregatedVMSSolver.ReadAirfoilResults

# Parameters of the simulation
Re = 1000
α = 1.0                 # angle of attack of the mesh, degrees
u0, c, rho = 1.0, 1.0, 1.0
μ = u0 * c * rho / Re   # dynamic viscosity

s = SurfaceData("Results"; tag="airfoil")
println(s)

# Upper and lower sides, from the normals of the wall (see `airfoil_surface`).
surf = airfoil_surface(s; α, chord=c)
println("upper side: $(length(surf.top)) points, lower side: $(length(surf.bottom)) points")

# Average over the second half of the simulation.
steps = time_steps(s; from=s.times[end] / 2)
r = airfoil_coefficients(s, surf; μ, u0, rho, steps)
println("CL = $(r.CL), CD = $(r.CD) (pressure $(r.CD_p), friction $(r.CD_f)), separation at x = $(r.x_sep)")

# Lift and drag at every exported step, to check the convergence of the averages.
h = coefficient_history(s, surf; μ, u0, rho)

# Plots (needs Plots.jl in the active environment):
# using Plots
# plot(r.x_top ./ cosd(α), r.cp_top; label="upper side", yflip=true, xlabel="x/c", ylabel="Cp")
# plot!(r.x_bottom ./ cosd(α), r.cp_bottom; label="lower side")
# plot(h.time, h.CL; xlabel="t", ylabel="CL", label=false)
