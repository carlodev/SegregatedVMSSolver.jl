# API Reference

The docstrings of the package, one page per topic. Most scripts only need the parameters ([Parameters](parameters.md)), a case and `SegregatedVMSSolver.solve`. The other pages are for custom cases, post-processing and development.

| Page | Modules | Contents |
|:-----|:--------|:---------|
| [Parameters](parameters.md) | `ParametersDef` | user parameters, cases, stabilization methods |
| [Problem Setup](setup.md) | `SegregatedVMSSolver`, `CreateProblem`, `InputChecks`, `Interfaces` | mesh, FE spaces, boundary and initial conditions, restart, input checks |
| [Equations and Matrices](equations.md) | `Equations`, `MatrixCreation`, `VectorsOperations` | stabilized forms, matrix assembly, vector updates, time averages |
| [Linear Solvers and Time Loop](solve.md) | `SolverOptions`, `SolveProblem` | PETSc options, time stepping, checkpoints, divergence stop |
| [Output](output.md) | `ExportUtility`, `CreateVtu` | VTU files, surface export, profile lines, ParaView collections |
| [Profiling](profiling.md) | `Profiling` | timers, step and memory logs |
| [Post-Processing](postprocessing.md) | `ReadAirfoilResults` | surface data, pressure and friction coefficients, forces, profiles |
| [Wall Distance](walldistance.md) | `WallDistance` | wall distance for the boundary-layer initialization |

## Index

```@index
Pages = ["parameters.md", "setup.md", "equations.md", "solve.md", "output.md", "profiling.md", "postprocessing.md", "walldistance.md"]
```
