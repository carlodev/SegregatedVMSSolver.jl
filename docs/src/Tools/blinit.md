# Boundary Layer Initialization
To avoid instabilities and help the convergence of the first time steps, the velocity near the airfoil can be initialized with a boundary layer. The technique is based on the solution of the p-Poisson equation [Bakker2018](@cite):

```math
\nabla \cdot (|\nabla u_p|^{p-2} \nabla u_p) = -1 \quad \text{in } \Omega, \qquad u_p = 0 \quad \text{on the walls } \Gamma_D
```

The non-linear equation is solved with an algorithm that resembles the Picard method. The idea is to compute the wall-normal distance from the airfoil for each point of the domain. Then, below a threshold based on the Reynolds number, the velocity close to the airfoil follows a cubic function.


## How to use it
It is possible to initialize the airfoil simulation using the `WallDistance` module. It works only in serial and for 2D meshes, but a 2D result can initialize a 3D simulation (see [InitialParameters](@ref)).

```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.WallDistance


mesh_file = joinpath(@__DIR__, "../../models", "DU89_2D_A1_M.msh")

D = 2
u_in = 1.0
Re = 500e3
chord = 1.0
walltag = ["airfoil"]

df_start = get_initial_conditions(mesh_file, u_in, Re, walltag; D=D, chord=chord)
```
This creates `Inital_Condition.vtu`, which can be opened in ParaView, and `BoundaryLayerInit.csv`, which can be used as the restart file of the simulation. Only the velocity is initialized, not the pressure.
