# SUPG and VMS Stabilization

## Stabilized Equations
Recalling the Galerkin formulation of the Navier–Stokes equations:

``B^G  =   \int_\Omega \left ( R_m \cdot v \right )\;d\Omega + \int_\Omega \left ( R_c \cdot q \right )\;d\Omega``


With the same interpolation order for velocity and pressure (e.g. Q1/Q1), this formulation is unstable (see [FEM](FEMTheory.md)), and stabilization terms are added.

The SUPG (Streamline-Upwind Petrov–Galerkin) stabilization terms are:

``B^{SUPG}  =     \int_\Omega\bigg (\tau_m(u \cdot\nabla v +\nabla q)\cdot R_m \bigg )d\Omega+ \int_\Omega \tau_c (\nabla \cdot v)R_c \;d\Omega``

The extra terms added by the VMS:

``B^{VMS1}  = \int_\Omega (u\cdot\nabla v')\cdot(\tau_m R_m) \;d\Omega``

``B^{VMS2}  = -\int_\Omega \bigg (\nabla v\cdot(\tau_m R_m \otimes \tau_m R_m) \bigg )\;d\Omega``


## Stabilization Parameters
The stabilization parameters ``\tau_m`` and ``\tau_c`` can be computed according to a `ScalarFormulation()` or a `TensorFormulation()`, chosen in `StabilizedProblem` (see [Simulation Parameters](../sim_params.md)).

### ScalarFormulation
Typically used with the SUPG. 

``\tau_m = \bigg(\dfrac{2|u|}{h_e} +\dfrac{4\nu}{h_e^2} +\dfrac{2}{dt} \bigg)^{-1}``


``\tau_c = (u\cdot u)\tau_m``

where ``h_e`` is the element size: the square root of the area in 2D, and the cube root of the volume in 3D.

### TensorFormulation
Typically used with the VMS. 

``\tau_m =\bigg( C_1 \dfrac{4}{\Delta t^2} + u\cdot G u + C_2 \nu^2 G:G \bigg)^{-1/2}``

``\tau_c = (\tau_m \, g\cdot g)^{-1}``

where ``G = d\,d^T``, with ``d`` the inverse of the gradient of the cell map, ``g_i = \sum_j d_{ij}``, and ``C_1``, ``C_2`` are the coefficients `Ci` of `TensorFormulation` (4 and 36 by default) [Bazilevs2007](@cite).