# Post Processing

The module `ReadAirfoilResults` reads the surface export of a simulation (see the surface export in [User Parameters](@ref "ExportParameters")) and computes the usual quantities of an airfoil: pressure and friction coefficients on both sides, lift and drag coefficients, separation point, and, in a volume tag, velocity probes, turbulent kinetic energy and spectra.

```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.ReadAirfoilResults
```

## Reading the results

[`SurfaceData`](@ref) reads the export of one tag. Give it the HDF5 file, or the folder that holds it; a folder of the former CSV export (`airfoil_nodes_0.0.csv`, `airfoil_ph_<t>.csv`, ...) is read the same way, so older runs stay usable.

```julia
s = SurfaceData("Results"; tag="airfoil")   # Results/airfoil.h5, or the CSV files
s.nodes       # 3 × N coordinates (z = 0 in 2D)
s.normals     # 3 × N unit normals, from the body into the fluid
s.times       # exported times
s.fields      # e.g. ["ph", "friction"]
```

The geometry is read at once, the fields one time step at a time, so long simulations fit in memory:

```julia
p = read_field(s, "ph", 10)           # pressure at the 10th exported time step
u = read_field(s, "uh", 10)           # 3 × N velocity
steps = time_steps(s; from=5.0)       # the steps with t ≥ 5, to skip the initial transient
p_avg = time_average(s, "ph"; steps)  # single pass over the steps
```

`surface_to_csv(s, "Results_csv")` writes an HDF5 export in the former CSV format.

## Airfoil coefficients

```julia
Re = 500_000
u0, c, rho = 1.0, 1.0, 1.0
μ = u0 * c * rho / Re   # dynamic viscosity
α = 4.0                 # angle of attack, degrees

s = SurfaceData("Results"; tag="airfoil")
surf = airfoil_surface(s; α, chord=c)
steps = time_steps(s; from=5.0)
r = airfoil_coefficients(s, surf; μ, u0, rho, steps)

r.CL, r.CD          # lift and drag coefficients of the averaged fields
r.x_sep             # separation point on the upper side (first change of sign of Cf after x = 0.25)
```

`r` also holds the coefficients along the chord: `r.x_top, r.cp_top, r.cf_top` and `r.x_bottom, r.cp_bottom, r.cf_bottom`, sorted by x. In 3D they are averaged in time and along the span. For example, with Plots:

```julia
using Plots
plot(r.x_top ./ cosd(α), r.cp_top; label="upper side", yflip=true, xlabel="x/c", ylabel="Cp")
plot!(r.x_bottom ./ cosd(α), r.cp_bottom; label="lower side")
```

`coefficient_history(s, surf; μ, steps)` gives CL, CD and the separation point at every time step (`time, CL, CD, x_sep`), to check the convergence of the averages.

The coefficients are computed as follows, with the free stream along x:
- Cp = p / (½ ρ u0²) and Cf = μ (∂u/∂n)·t / (½ ρ u0²), with Cf positive downstream on both sides;
- CL = (∫ Cp_lower dx − ∫ Cp_upper dx) / c;
- CD = (∫ Cp_upper dy − ∫ Cp_lower dy + ∫ Cf_upper dx + ∫ Cf_lower dx) / c, with the trapezoidal rule over the nodes of each side.

The functions behind it work on plain arrays and can be used on their own: [`pressure_coefficient`](@ref), [`friction_coefficient`](@ref), [`lift_drag`](@ref), [`separation_point`](@ref), [`side_values`](@ref), [`span_average`](@ref).

## Splitting the upper and lower sides

The meshes of the examples have the leading edge at the origin and the trailing edge at `c (cos α, −sin α)`: the airfoil is rotated by α and the free stream is along x. [`airfoil_surface`](@ref) splits the wall nodes into the two sides as follows.

1. **Spanwise lines (3D).** The nodes with the same (x, y) are grouped into lines along the span, in one pass over the nodes ([`spanwise_lines`](@ref)). Each line is one point of the section, and its values are averaged along the span. In 2D every node is a line.
2. **Side of each line, from its normal (`method=:normal`, the default).** The unit vector normal to the chord and pointing to the upper side is `e = (sin α, cos α)`. A line is on the upper side when the outward normal of its node points to that side, `n ⋅ e > 0`, and on the lower side otherwise.

   This works because the upper and lower surfaces of an airfoil are graphs over the chord: the outward normal of the upper surface always has a positive component along `e`, and that of the lower surface a negative one. This is true also where the surface is concave and near the trailing edge, where the two surfaces are so close that the position of a node does not tell its side. It hardly depends on α, which enters only through `e`.

   The normal is ambiguous only where it is nearly parallel to the chord: the leading-edge point and the base of a blunt trailing edge. When `|n ⋅ e| < normal_tol` (0.1, about 6°), the node goes to the side of the chord line where it lies.
3. **Order.** Each side is sorted by x, from the leading edge to the trailing edge.

The former rule is available as `method=:threshold`: a node is on the upper side when it lies above a cubic line through the leading and trailing edges, whose slope at the trailing edge is set by `der_slope`. It reproduces former results exactly, but it depends on α and on `der_slope`, and it misplaces the nodes where the cubic crosses the surface. On the stored results of the tests, it puts six nodes of the upper surface at x = 0.97–0.995, whose normals point straight up, on the lower side.

```julia
surf = airfoil_surface(s; α, method=:threshold, der_slope=-1.0)   # former rule
```

To check a split, plot the two sides:

```julia
scatter(surf.x[surf.top], surf.y[surf.top]; label="upper", aspect_ratio=:equal, markersize=2)
scatter!(surf.x[surf.bottom], surf.y[surf.bottom]; label="lower", markersize=2)
```

## Velocity in a volume tag

To study the boundary layer, add a physical group of volume cells to the mesh (for example `topairfoil`, above the upper side) and export its velocity: `ExportParameters(name_tags=["airfoil", "topairfoil"], fieldexport=[["ph", "friction"], ["uh"]])`.

```julia
v = SurfaceData("Results"; tag="topairfoil")
steps = time_steps(v; from=5.0)
```

**Time and span average.**

```julia
u_avg = time_average(v, "uh"; steps)              # 3 × N
lines = spanwise_lines(v)
u_section = span_average(u_avg, lines)            # 3 × (number of lines)
```

**Values on a plane**, interpolated on a regular grid (nearest node), for example to plot the average streamwise velocity in the plane z = 0.1:

```julia
x, y, ux = interpolate_plane(v, u_avg[1, :], 0.1; xlims=(0.5, 1.0), ylims=(-0.02, 0.15))
scatter(x, y; zcolor=ux, markerstrokewidth=0, label="u_x average")
```

**Probe.** The velocity history along the spanwise line nearest to a point:

```julia
nodes, times, U = probe(v, (0.5, 0.1); steps)     # U[time, node, component]
```

**Turbulent kinetic energy** at the nodes of one or more planes, averaged over the planes (one pass over the time steps):

```julia
plane, tke = plane_tke(v; z=[0.1, 0.2], steps)
```

**Spectrum.** The power spectral density of the turbulent kinetic energy of a probe needs FFTW, which is loaded on demand (a package extension):

```julia
using FFTW
psd, freqs = compute_PSD(U, times)
```

!!! info "Memory"
    The functions that loop over time read one time step at a time. Reading a whole field for all the steps of a long 3D simulation at once, for example with `HDF5.jl`, can still fill the memory.
