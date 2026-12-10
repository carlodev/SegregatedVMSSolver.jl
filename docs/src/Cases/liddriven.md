# Lid-Driven Cavity Flow

![Lid-driven cavity](../assets/Ldx.png)

The lid-driven cavity flow is another standard case. It is a box of 1x1 dimension with the top side that can slide. The Reynolds number can be changed.


```julia
using SegregatedVMSSolver
using PartitionedArrays: with_mpi

t0 = 0.0
dt = 0.1
tF = 30.0
t_endramp = 2.0

Re = 1000
D = 2
rank_partition = (2, 2)

sprob = StabilizedProblem(method=VMS(2), coeff_method=ScalarFormulation())
timep = TimeParameters(t0=t0, dt=dt, tF=tF, t_endramp=t_endramp)
physicalp = PhysicalParameters(Re=Re)
solverp = SolverParameters()
exportp = ExportParameters(printinitial=false, printmodel=false)

meshp = MeshParameters(rank_partition, D; N=32, L=0.5)
simparams = SimulationParameters(timep, physicalp, solverp, exportp)

mcase = LidDriven(meshp, simparams, sprob)
SegregatedVMSSolver.solve(mcase, with_mpi)
```

Run the script on 4 processes, the parts of `rank_partition`: `mpiexecjl --project=. -n 4 julia lid_driven.jl` (see [MPI Run](../mpi.md)).

## Results
The reference values are from [botella_peyret1998](@cite).

![Lid-driven cavity at Re = 1000, compared with the reference values](../assets/LS-VMS-LD-1000.png)
