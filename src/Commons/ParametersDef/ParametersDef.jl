module ParametersDef

using Parameters
using Gridap
using SyntheticEddyMethod
using LinearAlgebra
using Random

using SegregatedVMSSolver.Interfaces
using SegregatedVMSSolver.SolverOptions

export SimulationCase
export SimulationParameters
export Airfoil
export WindTunnel
export Cylinder
export TaylorGreen
export LidDriven
export VelocityBoundaryCase

export TGVBoundaryConditionsType
export TaylorGreen_Periodic_Parameters
export TaylorGreen_Natural_Parameters
export Natural
export Periodic



export create_new_case
export printstructure
export compute_fluctuation
export convect_inflow_eddies!
export SEMCounters

export time_params
export physical_params
export turbulence_params
export solver_params
export export_params
export initial_params
export mesh_params
export space_dim
export fe_order

export UserParameters
export FEProblem

export TimeParameters
export PhysicalParameters
export TurbulenceParameters
export SolverParameters
export MeshInfo
export MeshParameters
export TurbulenceDomain
export ArcInlet
export PlaneInlet
export on_sem_boundary
export GmshMeshParams
export CartesianMeshParams
export ExportParameters
export InitialParameters


export StabilizationMethod
export StabilizationFormulation
export StabilizationParameters
export StabilizedProblem
export ScalarStabilization
export TensorStabilization
export ScalarFormulation
export TensorFormulation
export VMS
export SUPG

export TimestepLimiter
export NoLimiter
export AdvectiveLimiter
export DiffusiveLimiter
export CombinedLimiter
export CustomLimiter

include("AnalyticalSolution.jl")
include("Params.jl")
include("StabilizationStruct.jl")
include("Cases.jl")
include("Problem.jl")

end