# Examples

The pages of this section explain the ready-made cases. The folder [`examples`](https://github.com/carlodev/SegregatedVMSSolver.jl/tree/master/examples) of the repository has scripts ready to run:

| Script | Case | Backend |
|:-------|:-----|:--------|
| `2D/TaylorGreen2D.jl` | [Taylor–Green vortex](taylorgreen2D.md), 2D | MPI, 4 processes |
| `2D/LidDriven2D.jl` | [lid-driven cavity](liddriven.md) | debug |
| `2D/Cylinder2D.jl` | [cylinder](cylinder.md) | debug |
| `2D/Airfoil2D.jl` | [airfoil](airfoil.md), 2D | debug |
| `2D/Rectangle2D_SEM.jl` | rectangle with synthetic eddies on the inlet ([Turbulent Inflow](../Tools/inflow.md)) | MPI, 4 processes |
| `3D/TaylorGreen3D.jl` | [Taylor–Green vortex](taylorgreen3D.md), 3D | debug |
| `3D/Airfoil3D.jl` | [airfoil](airfoil.md), 3D | debug |
| `3D/Airfoil3D_PlaneInlet.jl` | 3D airfoil in a box, synthetic eddies on a straight inlet ([Turbulent Inflow](../Tools/inflow.md)) | MPI, 80 processes |
| `3D/Airfoil3D_FrozenInflow.jl` | 3D airfoil with the inflow of a 2D run ([Turbulent Inflow](../Tools/inflow.md)) | MPI, 80 processes |
| `PostProcessing/AirfoilPostProcessing.jl` | pressure and friction coefficients, lift and drag, separation point ([Post-Processing](../Tools/post_proc.md)) | |
| `PostProcessing/AirfoilProfiles.jl` | velocity profiles on lines normal to the chord ([Post-Processing](../Tools/post_proc.md)) | |

The scripts with the debug backend (`with_debug`) run in the REPL: all the parts are in one process, which is convenient to check a setup but much slower. For real runs, set `backend = with_mpi` and launch the script with MPI, as explained in [MPI run](../mpi.md). The meshes of the 2D airfoil and cylinder examples are in the folder `models` of the repository; those of the 3D airfoil examples are not.
