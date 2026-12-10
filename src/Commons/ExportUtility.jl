module ExportUtility

using Gridap
using Gridap.Arrays: Reindex, lazy_map, array_cache, getindex!
using Gridap.CellData: CellPoint, ReferenceDomain, DomainStyle, change_domain, get_data
using Gridap.Geometry: get_reffes, get_cell_type, get_grid
using Gridap.ReferenceFEs: LagrangianRefFE, get_polytope, get_dof_to_node, get_node_coordinates, is_n_cube, is_simplex
using Gridap.TensorValues: outer
using GridapDistributed
using CSV, DelimitedFiles
using DataFrames
using HDF5
using LinearAlgebra: det, inv, norm
using Logging: Logging, AbstractLogger, current_logger, with_logger
using NearestNeighbors: KDTree, inrange
using Parameters
using PartitionedArrays

export conv_to_df
export writesolution
export initialize_export_nodes
export export_fields
export SurfaceExporter
export ProfileLines, ProfileData, profile_statistics, line_profile, read_profile_field
export initialize_profiles, export_profiles
export pack_steps

using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Interfaces

include(joinpath("Export", "StepFiles.jl"))
include(joinpath("Export", "SurfaceExport.jl"))
include(joinpath("Export", "SurfaceExportCSV.jl"))
include(joinpath("Export", "ProfileLines.jl"))
include(joinpath("Export", "VTKOutput.jl"))
include(joinpath("Export", "Diagnostics.jl"))

end # end module
