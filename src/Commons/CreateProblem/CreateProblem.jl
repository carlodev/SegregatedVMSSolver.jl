module CreateProblem

using Gridap
using GridapDistributed
using GridapGmsh
using Gridap.Arrays
using Gridap.CellData

using Gridap.Geometry: get_grid, get_grid_topology, get_face_labeling
using MPI

using Parameters
using PartitionedArrays
using CSV
using DataFrames
using NearestNeighbors
using LinearAlgebra: Symmetric, eigen
using Statistics

using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.ExportUtility

export create_model
export create_boundary_conditions
export creation_fe_spaces
export create_initial_conditions

include("AddNewTags.jl")
include("Restart.jl")


include("ModelCreation.jl")
include("BoundaryConditions.jl")
include("SpaceConditions.jl")
include("InitialConditions.jl")

end #end module