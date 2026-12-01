# Simulation Parameters

The simualtion parameters are used to solve the incompressible Navier-Stokes problem.

The Simulation Parameters are defined in `src/Commons/ParametersDef/StabilizationStruct.jl`, where the default values are also provided.

```julia
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef

sprob = StabilizedProblem()
```

The user is creating a `StabilizedProblem` using the default options.
It is possible to specify:
-   method: `VMS()` or `SUPG()` where also the order of elements can be specified
-   coeff_method: `TensorFormulation()`, `ScalarFormulation()`. Stabilization coefficients `r` and `Ci` can be provided.
-   skew: enable a skew-symmetric formulation

```julia
sprob = StabilizedProblem(method=SUPG(1), coeff_method=TensorFormulation(Ci=[2,16], r=2), skew=true)
```
In this example the `StabilizedProblem` is using a `SUPG` resolution, using first order elements, a method to compute the coeffients based on the tensor formulation, with the supplied coefficients and a skew symmetric formulation of the conservation equations.

### Second VMS term

By default, the VMS formulation neglects its second term, the Reynolds stress of the fine scales,

```math
B^{VMS2} = -\int_\Omega \nabla v \odot (\tau_m R_m \otimes \tau_m R_m)\, d\Omega,
```

as in the LS-VMS formulation. With `reynolds_stress=true` it is added to the right-hand side of the momentum equation, computed explicitly at each time step from the solution of the previous one: the velocity ``u^n``, the pressure ``p^n``, and ``\partial u/\partial t \approx (u^n - u^{n-1})/\Delta t`` in ``R_m``. As in the matrices, ``R_m`` has no viscous term. The term has test functions ``v`` only, so it changes the right-hand side of the velocity system, and the pressure through the velocity, but no matrix. It starts at the fifth time step: before, ``R_m`` is the residual of the initial condition, or of the first steps of the transient from it.

```julia
sprob = StabilizedProblem(VMS(2; reynolds_stress=true))
```

It costs the assembly of one vector at every time step, also between matrix updates. The vector has an expensive integrand: on a 2D Taylor-Green case with Q2 elements, it takes about half the time of a full matrix update.

