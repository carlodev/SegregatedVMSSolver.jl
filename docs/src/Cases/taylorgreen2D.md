# Taylor–Green Vortex 2D
![Taylor–Green vortex](../assets/TGx.png)

It solves the Taylor–Green vortex case.


For the 2D case there is an analytical solution for velocity and pressure:


``u_x= U_{a}-V_{s} \cos \bigg (\frac{\pi}{D}(x-U_{a} t)\bigg ) \sin \bigg (\frac{\pi}{D}(y-V_{a} t)\bigg ) e^{-\frac{2 \nu \pi^{2}}{D^{2}} t}``

``u_y= V_{a}+V_{s} \sin \bigg (\frac{\pi}{D}(x-U_{a} t)\bigg ) \cos \bigg (\frac{\pi}{D}(y-V_{a} t)\bigg ) e^{-\frac{2 \nu \pi^{2}}{D^{2}} t}``

``p=-\frac{V_{s}^{2}}{4}\bigg (\cos(2 \frac{\pi}{D}(x-U_{a} t) )+\cos (2 \frac{\pi}{D}(y-V_{a} t))\bigg ) e^{-\frac{4 \nu \pi^{2}}{D^{2}} t}``

``\omega=\frac{2 V_{s} \pi}{D} \cos \bigg (\frac{\pi}{D}(x-U_{a} t)\bigg ) \cos \bigg (\frac{\pi}{D}(y-V_{a} t)\bigg ) e^{-\frac{4 \nu \pi^{2}}{D^{2}} t}``

As it has an analytical solution, it is used as a benchmark case for verifying mesh convergence, CFL stability and processor scalability. The domain is a square of ``2D \times 2D`` with periodic boundaries over the 4 sides. The initial solution is obtained from the analytical solution. The pressure is fixed in the centre of the domain equal to the analytical solution.
The case uses the following values:
- ``V_s = 1``, the swirling velocity;
- ``U_a = 0.3``, the translational velocity in the ``x`` direction (0 with natural boundary conditions);
- ``V_a = 0.2``, the translational velocity in the ``y`` direction (0 with natural boundary conditions);
- ``D = c/2``, the size of the vortex, with ``c`` from `PhysicalParameters`: 0.5 with the default ``c = 1``;
- ``\nu = c\,|u_{in}|/Re``, as in the other cases: 0.001 for `Re = 1000` and the default `c` and `u_in`.

```julia
using SegregatedVMSSolver
using PartitionedArrays: with_mpi

t0 = 0.0
dt = 0.1
tF = 0.5

Re = 1000
D = 2
rank_partition = (2, 2)

sprob = StabilizedProblem(VMS(1))
timep = TimeParameters(t0=t0, dt=dt, tF=tF)
physicalp = PhysicalParameters(Re=Re)
solverp = SolverParameters()
exportp = ExportParameters(printinitial=true, printmodel=true,
                           vtu_export=["uh", "ph", "uh_analytic", "ph_analytic"],
                           extra_export=["VelocityError", "PressureError"])
```

At each time step, a line with the time and the velocity and pressure errors is added to three `.csv` files, `TGV_*.csv`: the relative and the absolute L2 norms of the errors, and their largest absolute values. Use them to study how the error decreases when the mesh is refined or the order raised.

The mesh has 32 × 32 elements:

```julia
meshp = MeshParameters(rank_partition, D; N=32, L=0.5)
simparams = SimulationParameters(timep, physicalp, solverp, exportp)

bc_tgv = Periodic(meshp, physicalp)
mcase = TaylorGreen(bc_tgv, meshp, simparams, sprob)
SegregatedVMSSolver.solve(mcase, with_mpi)
```

Run the script on 4 processes, the parts of `rank_partition`: `mpiexecjl --project=. -n 4 julia tgv2d.jl` (see [MPI Run](../mpi.md)).

To use natural boundary conditions instead, replace the last three lines with:

```julia
bc_tgv = Natural(meshp, physicalp)
mcase = TaylorGreen(bc_tgv, meshp, simparams, sprob)
SegregatedVMSSolver.solve(mcase, with_mpi)
```

