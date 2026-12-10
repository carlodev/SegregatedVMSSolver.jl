# Error Assessment
This section shows how the error decreases with the element order and with the mesh refinement, with the VMS stabilization.
The benchmark is the 2D Taylor–Green vortex. The domain is the square [-0.5,0.5]×[-0.5,0.5], at Reynolds number 1600. The CFL number is the same for every simulation, CFL = 0.32. The time step is computed as ``dt = CFL / (order\cdot N)``.


![Velocity error of the Taylor–Green vortex](../assets/verr.png)

![Pressure error of the Taylor–Green vortex](../assets/perr.png)


## Parallelization
This section shows the strong and weak scalability of the code. The benchmark case is the 2D Taylor–Green vortex, and the times are per time step. The elements are always of order 2, and the CFL number is 0.32.

|           | Preconditioner   | Linear Solver   |
|-----------|------------------|-----------------|
| Velocity  | `gamg`           |       `gmres`   |
| Pressure  | `gamg`           |          `cg`   |

The parallelization uses `MPI`, and `PETSc` solves the distributed sparse systems.

### Strong scaling
Strong scalability evaluates how efficiently a parallel code reduces execution time when the problem size remains fixed, but the number of processing units increases. There are `400` elements on each side, `160,000` elements and `1,920,000` DOFs in total.

![Strong scaling on the Taylor–Green vortex](../assets/STRONG_TGV.png)


### Weak scaling
Weak scalability measures how well a parallel code maintains performance when the problem size is kept constant per process, and the number of processes increases. Each process has `50×50` elements, about 30,000 DOFs.

![Weak scaling on the Taylor–Green vortex](../assets/WEAK_TGV.png)
