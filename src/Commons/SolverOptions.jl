module SolverOptions
using Gridap
using GridapDistributed
using GridapPETSc
using GridapPETSc.PETSC
using PartitionedArrays

using Gridap.Algebra
using MPI
import GridapPETSc:PETScLinearSolverNS

using SegregatedVMSSolver.Profiling


export vel_kspsetup
export pres_kspsetup
export petsc_options_default
export petsc_options
export create_PETSc_setup
export petsc_options_airfoil
export krylov_iterations
export ksp_converged_reason
export destroy_petsc_objects
export set_constant_null_space!
export copy_to_petsc!

include(joinpath("SolverOptions", "CheckedCopy.jl"))

function vel_kspsetup(ksp)
  pc = Ref{GridapPETSc.PETSC.PC}()
  @check_error_code GridapPETSc.PETSC.KSPSetOptionsPrefix(ksp[],"vel_")
  @check_error_code GridapPETSc.PETSC.KSPSetFromOptions(ksp[])

end

function pres_kspsetup(ksp)
  pc = Ref{GridapPETSc.PETSC.PC}()
  @check_error_code GridapPETSc.PETSC.KSPSetOptionsPrefix(ksp[],"pres_")
  @check_error_code GridapPETSc.PETSC.KSPSetFromOptions(ksp[])
end

function petsc_options_default()
  return petsc_options()
end

"""
    petsc_options(; vel_ksp="gmres", vel_pc="gamg", pres_ksp = "cg", pres_pc = "gamg")
It provides the command-line for `GridapPETSc` to solve the segregated linear systems
"""
function petsc_options(; vel_ksp="gmres", vel_pc="gamg", pres_ksp = "cg", pres_pc = "gamg")
  return " -vel_ksp_type $(vel_ksp) -vel_pc_type $(vel_pc) -vel_ksp_rtol 1.e-10 -vel_ksp_converged_reason \
  -pres_ksp_type $(pres_ksp) -pres_pc_type $(pres_pc)  -pres_ksp_rtol 1.e-6 -pres_ksp_converged_reason \
  -ksp_atol 0.0"
end

"""
    petsc_options_airfoil()

PETSc options for the airfoil cases. They need a PETSc built with hypre.

- Velocity: GMRES(50), right-preconditioned, with additive Schwarz (overlap 1)
  and ILU(0) on each block, rtol 1e-6.
- Pressure: CG with hypre BoomerAMG (HMIS coarsening, ext+i interpolation,
  strong threshold 0.5 for 3D), rtol 1e-4 on the unpreconditioned residual.
- A solve that does not converge stops the run.
"""
function petsc_options_airfoil()
  return " -vel_ksp_type gmres -vel_ksp_gmres_restart 50 -vel_ksp_pc_side right -vel_ksp_rtol 1.e-6 \
  -vel_pc_type asm -vel_pc_asm_overlap 1 -vel_sub_pc_type ilu -vel_sub_pc_factor_levels 0 \
  -vel_ksp_converged_reason -vel_ksp_error_if_not_converged true \
  -pres_ksp_type cg -pres_ksp_norm_type unpreconditioned -pres_ksp_rtol 1.e-4 \
  -pres_pc_type hypre -pres_pc_hypre_type boomeramg -pres_pc_hypre_boomeramg_strong_threshold 0.5 \
  -pres_pc_hypre_boomeramg_coarsen_type HMIS -pres_pc_hypre_boomeramg_interp_type ext+i \
  -pres_pc_hypre_boomeramg_P_max 4 -pres_pc_hypre_boomeramg_relax_type_all l1scaled-SOR/Jacobi \
  -pres_ksp_converged_reason -pres_ksp_error_if_not_converged true"
end


# Wrap the VMS NumericalSetup to allow specialized methods that omit
# garbage collection at every time step.
struct VMSPETScNS{T} <: NumericalSetup
  ns::PETScLinearSolverNS{T}
end


"""
    create_PETSc_setup(M::AbstractMatrix,ksp_setup::Function)

Wrapper for creating PETSc symbolic and numeric setup for `GridapPETSc`  
"""
function create_PETSc_setup(M::AbstractMatrix,ksp_setup::Function)
      solver = PETScLinearSolver(ksp_setup)
      ss = symbolic_setup(solver, M)
      ns = numerical_setup(ss, M)
      # @check_error_code GridapPETSc.PETSC.KSPView(ns.ksp[],C_NULL)
      return VMSPETScNS(ns)
end

function Algebra.numerical_setup!(vmsns::VMSPETScNS,A::AbstractMatrix)
  ns = vmsns.ns
  ns.A = A
  # The sparsity pattern of A never changes: overwrite the values of the
  # existing PETSc matrix instead of creating a new one while the old one and
  # its preconditioner are still alive. PETSc sees a new matrix state, so
  # KSPSetUp rebuilds the preconditioner as before. copy_to_petsc! throws if
  # PETSc refuses an entry (see CheckedCopy.jl).
  @timeit TIMER "copy to PETSc" @time copy_to_petsc!(ns.B, A)
  @check_error_code PETSC.KSPSetOperators(ns.ksp[],ns.B.mat[],ns.B.mat[])

  # Set up the preconditioner here, as GridapPETSc's numerical_setup does,
  # so that its cost is not hidden inside the next KSPSolve.
  @timeit TIMER "KSPSetUp" @check_error_code PETSC.KSPSetUp(ns.ksp[])
  return ns
end

"""
    set_constant_null_space!(vmsns::VMSPETScNS)

Tell PETSc that the constants are the null space of the matrix of `vmsns`.
This is the pressure matrix S when the pressure space has no Dirichlet DOF
(the periodic TaylorGreen3D): then S·1 = 0. KSP removes the constants from
the right-hand side and from every preconditioned residual, so CG stays in
the range of S.

Without it, the preconditioner can amplify the constant component: an LU of
S, the coarse LU of GAMG, or an ASM. pᵀSp of a search direction is then
round-off, and CG stops with DIVERGED_INDEFINITE_MAT or
DIVERGED_INDEFINITE_PC whatever the preconditioner.

The null space stays on the PETSc matrix: `numerical_setup!` overwrites its
values in place.
"""
function set_constant_null_space!(vmsns::VMSPETScNS)
  B = vmsns.ns.B
  nsp = Ref{PETSC.MatNullSpace}()
  @check_error_code PETSC.MatNullSpaceCreate(B.comm, PETSC.PETSC_TRUE, PetscInt(0), C_NULL, nsp)
  @check_error_code PETSC.MatSetNullSpace(B.mat[], nsp[])
  @check_error_code mat_set_transpose_null_space(B.mat[], nsp[])
  # The matrix keeps its own reference.
  @check_error_code PETSC.MatNullSpaceDestroy(nsp)
  return vmsns
end

# MatSetTransposeNullSpace, which GridapPETSc 0.5.3 does not wrap. KSPSolve
# removes the transpose null space from the right-hand side.
function mat_set_transpose_null_space(mat::PETSC.Mat, nsp::PETSC.MatNullSpace)
  f = Base.Libc.Libdl.dlsym(GridapPETSc.libpetsc_handle[], :MatSetTransposeNullSpace)
  return ccall(f, PETSC.PetscErrorCode, (PETSC.Mat, PETSC.MatNullSpace), mat, nsp)
end

"""
    krylov_iterations(vmsns::VMSPETScNS)

Number of Krylov iterations performed by the last solve.
"""
function krylov_iterations(vmsns::VMSPETScNS)
  its = Ref{PetscInt}()
  @check_error_code PETSC.KSPGetIterationNumber(vmsns.ns.ksp[],its)
  return Int(its[])
end

"""
    ksp_converged_reason(vmsns::VMSPETScNS) -> Int

PETSc's `KSPConvergedReason` of the last solve: positive if it converged,
negative if it diverged (e.g. -9, `KSP_DIVERGED_NANORINF`). The same on every
rank.
"""
function ksp_converged_reason(vmsns::VMSPETScNS)
  reason = Ref{Cint}()
  # KSPGetConvergedReason, which GridapPETSc 0.5.3 does not wrap. The reason
  # is a C enum.
  f = Base.Libc.Libdl.dlsym(GridapPETSc.libpetsc_handle[], :KSPGetConvergedReason)
  @check_error_code ccall(f, PETSC.PetscErrorCode, (PETSC.KSP, Ptr{Cint}), vmsns.ns.ksp[], reason)
  return Int(reason[])
end

function Algebra.solve!(x::PartitionedArrays.PVector,vmsns::VMSPETScNS,b::PartitionedArrays.PVector)
  ns = vmsns.ns
  X = similar(b,(axes(ns.A)[2],))
  B = similar(b,(axes(ns.A)[2],))
  copy!(X,x)
  copy!(B,b)
  Y = convert(PETScVector,X)
  solve!(Y,vmsns,B)
  copy!(x,Y)
  GridapPETSc.Finalize(Y)
  # PETSc holds at most 256 registered objects: destroy them at every solve.
  destroy_petsc_objects()
  x
end

function Algebra.solve!(x::PETScVector,vmsns::VMSPETScNS,b::AbstractVector)
  ns = vmsns.ns

  B = convert(PETScVector,b)
  @timeit TIMER "KSPSolve" solve!(x,ns,B)
  B === b || GridapPETSc.Finalize(B)
  x
  return x
end

"""
    destroy_petsc_objects()

Destroy the PETSc objects registered for destruction (collective).

Unlike `GridapPETSc.gridap_petsc_gc()` it runs no full garbage collection:
`numerical_setup!` and `solve!` finalize the PETSc objects they create
explicitly, at the same point on every rank.
"""
destroy_petsc_objects() = @check_error_code PETSC.PetscObjectRegisterDestroyAll()

end