# Visualization
This section explains how to look at the fields with [ParaView](https://www.paraview.org/).

## Fields written during the simulation
The solver writes the fields listed in `vtu_export` (see `ExportParameters` in [User Parameters](@ref "ExportParameters")) to the folder `save_sim_dir`, `Results_vtu` by default:
- every `vtu_interval` time steps, 100 by default (`0`: never on a fixed interval);
- at every time step while the file `Log/PrintSim.txt` exists (the folder is `log_dir`). Create the file to watch a running simulation, and delete or rename it to stop. It is useful at the beginning of a simulation, to check the boundary conditions and the convergence.

Each output is a `.pvtu` file, `<case>_<time>_.vtu.pvtu`, plus a folder `<case>_<time>_.vtu` with one piece per process. ParaView opens the `.pvtu` file.

!!! info "Disk space"
    Writing the fields at every time step fills the disk quickly, above all in 3D.

## Time series
To open all the time steps in ParaView as one time series, collect them in a ParaView collection (`.pvd`):

```julia
using SegregatedVMSSolver.CreateVtu

create_pvd_file("Results_vtu")           # writes ./<case>.pvd
create_pvd_file("Results_vtu"; step=10)  # one time step every 10
```

The files are ordered by the time in their name. If the folder holds the results of several cases, choose one with `case="Airfoil"`. Use `pvd_file` to write the collection somewhere else: the data files are always referenced relative to the `.pvd`, so the folder can be moved as a whole.

`create_vtu_file`, the former name of `create_pvd_file`, still works.
