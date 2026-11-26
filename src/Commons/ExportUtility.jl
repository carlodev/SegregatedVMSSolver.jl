module ExportUtility

using Gridap
using Gridap.Arrays: Reindex, lazy_map
using Gridap.CellData: CellPoint, ReferenceDomain
using Gridap.Geometry: get_reffes, get_cell_type
using Gridap.ReferenceFEs: LagrangianRefFE, get_polytope, get_dof_to_node, get_node_coordinates
using GridapDistributed
using CSV, DelimitedFiles
using DataFrames
using HDF5
using Parameters
using PartitionedArrays

export conv_to_df
export writesolution
export initialize_export_nodes
export export_fields
export SurfaceExporter

using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Interfaces

include(joinpath("Export", "SurfaceExport.jl"))
include(joinpath("Export", "SurfaceExportCSV.jl"))
include(joinpath("Export", "VTKOutput.jl"))
include(joinpath("Export", "Diagnostics.jl"))

end # end module
