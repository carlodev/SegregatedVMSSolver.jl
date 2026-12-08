# Post-processing of an airfoil simulation: pressure and friction coefficients,
# lift and drag, separation point.
#
# Run it in the folder where the simulation ran (examples/2D/Airfoil2D.jl
# writes the folder Results/airfoil, one file per time step), also during the
# simulation. Results/airfoil.h5 of pack_steps or of earlier versions, and
# Results folders of the former CSV export, are read the same way. See the
# "Post Processing" page of the documentation.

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

# Average over the second half of the simulation. With the field "force" in
# the export, CL and CD come from the forces that the solver integrated on the
# wall (r.forces == :integral); otherwise from the nodal values (:nodes).
steps = time_steps(s; from=s.times[end] / 2)
r = airfoil_coefficients(s, surf; μ, u0, rho, steps)
println("CL = $(r.CL) (pressure $(r.CL_p), viscous $(r.CL_f)), CD = $(r.CD) (pressure $(r.CD_p), viscous $(r.CD_f)), ",
    "from the $(r.forces == :integral ? "forces of the solver" : "nodal values"); separation at x = $(r.x_sep)")

# Lift and drag at every exported step, to check the convergence of the averages.
h = coefficient_history(s, surf; μ, u0, rho)

# Plots (needs Plots.jl in the active environment):
# using Plots
# plot(r.xc_top, r.cp_top; label="upper side", yflip=true, xlabel="x/c", ylabel="Cp")
# plot!(r.xc_bottom, r.cp_bottom; label="lower side")
# plot(h.time, h.CL; xlabel="t", ylabel="CL", label=false)
