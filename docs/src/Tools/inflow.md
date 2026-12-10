# Turbulent Inflow

A uniform free stream at the inlet is a laminar inflow. When the flow depends on the turbulence that comes with it, as the transition of a boundary layer does, the inflow has to carry that turbulence. The package has two tools for the inflow, which can be used together:

- **Synthetic eddies** at the inlet: random eddies, convected through the inlet, give the inflow velocity fluctuations of a chosen turbulence intensity [Jarrin2006](@cite). They come from [SyntheticEddyMethod.jl](https://github.com/carlodev/SyntheticEddyMethod.jl).
- **A frozen inflow from a 2D run**: a 3D simulation on a small domain takes, on its inlet and far-field boundaries, the time-averaged velocity of a 2D run on a wider domain, as Hosseini et al. did with a RANS solution [Hosseini2016](@cite).

This page explains how to set them up. All the options of the synthetic eddies are listed in [TurbulenceParameters](@ref).

## Synthetic eddies

```julia
using SyntheticEddyMethod

TI = 0.01   # turbulence intensity
σ = 0.05    # size of the eddies
Vboxinfo = VirtualBox((-1.0, 1.0), (0.0, 0.2); σ=σ)
turbulencep = TurbulenceParameters(TI, Vboxinfo, physicalp, PlaneInlet(x_inlet=-6.0))
simparams = SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)
```

They work on the inlet of the `Airfoil`, `WindTunnel` and `Cylinder` cases.

### Shape of the inlet

The last argument of `TurbulenceParameters` tells the solver which inlet nodes receive the eddies:

| Domain | Shape | Nodes with eddies |
|:-------|:------|:------------------|
| C-mesh around an airfoil | `ArcInlet(R=6.0)`, the default | the upstream half (x < 0) of the arc of radius `R` centred at the origin |
| box | `PlaneInlet(x_inlet=..., tol=1e-6)` | the nodes closer than `tol` to the plane x = `x_inlet` |

The eddies are generated on a plane normal to x and convected along x at `|u_in|`. A plane inlet is therefore the exact setting of the method. On an arc, nodes at different x with the same y and z get the same fluctuation at the same time. In both cases keep the free stream along x: for an angle of attack, rotate the airfoil in the mesh.

### The virtual box

`VirtualBox(ylims, zlims; σ)` is the band of the inlet where the eddies enter: y in `ylims` and z in `zlims`. Outside it the inflow is the uniform free stream. The eddy centres go up to σ beyond the band, so the fluctuations reach up to 2σ beyond it: keep the band away from the boundaries where the free stream is imposed (the `limits`).

Every inlet node in the band sums the eddies that reach it, at every time step. A wide band with small eddies is therefore expensive: the log line `SEM inflow at t = ...` gives the time spent on the inflow at every step ([TurbulenceParameters](@ref)).

### Meshes periodic in z

When the mesh is periodic over the span, make the eddies periodic too:

```julia
Vboxinfo = VirtualBox((-1.0, 1.0), (0.0, Hz); σ=σ, periodic=true)
```

with `zlims` the z span of the mesh, at least 2σ. The inflow is then the same at `z = 0` and `z = Hz`. With `periodic=false`, the default, the eddy centres go σ beyond `zlims` and the inflow is not periodic.

### 2D cases

The eddies are three-dimensional. In 2D the inflow is their u and v on the line z = 0, so use a thin band in z, `VirtualBox(ylims, (0.0, σ/2); σ=σ)`, which puts every eddy within reach of z = 0. The rms of the fluctuations is then `TI |u_in|`, as in 3D.

### Classical SEM or divergence-free SEM

- The **classical SEM** [Jarrin2006](@cite), the default, is not divergence-free: its flux through the inlet fluctuates. When the inlet and the far field both have a Dirichlet velocity, this flux can only leave through the outlet, and the whole domain pulses.
- The **divergence-free SEM** [Poletto2013](@cite), `TurbulenceParameters(...; DFSEM=true)`, has no net flux through the inlet. It needs spherical eddies, one σ for x, y and z. Its integral scale of the streamwise velocity is about 0.55σ, against 0.75σ for the classical SEM: to compare the two at the same integral scale, change σ.

### Things to check

- **Matrix updates.** The inflow reaches the solution at the matrix updates only. `matrix_freq_update=1` brings the eddies in at every step, at the cost of an assembly per step.
- **Mesh.** The mesh must resolve eddies of size σ from the inlet to the region of interest, or they are damped on the way.
- **Ramp.** The eddies grow with the inflow ramp, from 0 at `t0` to their full intensity at `t_endramp` ([TimeParameters](@ref)).
- **Reproducibility.** `seed` (default 1234) fixes the random eddies: the same seed gives the same inflow. A checkpoint saves the eddies, so a restarted run continues with the same inflow ([Checkpoint and Restart](@ref)).

## Frozen inflow from a 2D run

A small 3D domain around an airfoil saves cells, but its far-field boundaries are then close to the airfoil, where the flow is not yet the uniform free stream. The frozen inflow imposes instead, on the inlet and on the limits, the time-averaged velocity of a 2D run on a wider domain. The 3D run starts from a snapshot of the same 2D run, so it starts from a developed flow and not from rest. With synthetic eddies, the inlet adds their fluctuation to the average.

The tool is the script [`examples/3D/FrozenInflow.jl`](https://github.com/carlodev/SegregatedVMSSolver.jl/blob/master/examples/3D/FrozenInflow.jl). It is not part of the package: include it in the simulation script.

1. **2D run** on a wide domain, without synthetic eddies, averaging the velocity over a time window: `TimeParameters(time_window=(t_a, t_b))` and `ExportParameters(vtu_export=["uh", "ph", "uh_avg"])`. Check that the average has converged (two windows give the same average).
2. **CSV file** of a `.vtu` written after `t_b`, from ParaView: *File > Save Data*, CSV, point data, *Precision* 10 or more. The default 5 digits merge the small cells near the wall. The file holds the snapshot (`uh`, `ph`) and the average (`uh_avg`) at every point.
3. **3D run**, in place of `Airfoil(meshp, simparams, sprob)`:

```julia
include(joinpath(@__DIR__, "FrozenInflow.jl"))
using .FrozenInflow

inflow = InflowField("snapshot.csv"; velocity="uh_avg")
simcase = FrozenInflowCase(meshp, simparams, sprob; inflow, snapshot="snapshot.csv", velocity="uh")
SegregatedVMSSolver.solve(simcase, with_mpi)
```

- The 2D mesh must have the airfoil at the same place and angle of attack as the 3D mesh. In 3D the boundary values and the initial condition are the same at every z.
- Keep `t_endramp = t0`, the default: with a ramp, the inflow would start from zero against a developed flow.
- The 3D mesh has the tags `inlet` (straight or curved), `limits`, `outlet` (p = 0) and the walls, `wall_tags` (default `["airfoil"]`).
- The columns of the CSV file are found by name, as for a restart file ([InitialParameters](@ref)). With other names, pass them: `InflowField(file; velocity=["u_avg", "v_avg"])`, `FrozenInflowCase(...; velocity=["u", "v"], pressure="p")`. `method=:linear` interpolates instead of taking the nearest point.
- Instead of the whole 2D field, `InflowTable("inlet.csv", "top.csv", "bottom.csv")` reads the average on points along the boundaries.

## Examples

| Script | Inflow |
|:-------|:-------|
| [`examples/2D/Rectangle2D_SEM.jl`](https://github.com/carlodev/SegregatedVMSSolver.jl/blob/master/examples/2D/Rectangle2D_SEM.jl) | synthetic eddies on a plane inlet, 2D |
| [`examples/3D/Airfoil3D_PlaneInlet.jl`](https://github.com/carlodev/SegregatedVMSSolver.jl/blob/master/examples/3D/Airfoil3D_PlaneInlet.jl) | synthetic eddies on a plane inlet, 3D airfoil in a box |
| [`examples/3D/Airfoil3D_FrozenInflow.jl`](https://github.com/carlodev/SegregatedVMSSolver.jl/blob/master/examples/3D/Airfoil3D_FrozenInflow.jl) | frozen inflow of a 2D run, with synthetic eddies on the inlet |
