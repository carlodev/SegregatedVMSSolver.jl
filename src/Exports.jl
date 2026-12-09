macro publish(mod,name)
    quote
      using SegregatedVMSSolver.$mod: $name; export $name
    end
end

@publish ParametersDef StabilizedProblem
@publish ParametersDef ScalarFormulation
@publish ParametersDef TensorFormulation
@publish ParametersDef VMS
@publish ParametersDef SUPG


@publish ParametersDef SimulationParameters
@publish ParametersDef TaylorGreenParameters
@publish ParametersDef Periodic
@publish ParametersDef Natural
@publish ParametersDef TaylorGreen

@publish ParametersDef Airfoil
@publish ParametersDef WindTunnel
@publish ParametersDef Cylinder
@publish ParametersDef TaylorGreen
@publish ParametersDef LidDriven


@publish ParametersDef TimeParameters
@publish ParametersDef PhysicalParameters
@publish ParametersDef TurbulenceParameters
@publish ParametersDef SolverParameters
@publish ParametersDef MeshParameters
@publish ParametersDef CartesianMeshParams
@publish ParametersDef GmshMeshParams
@publish ParametersDef ExportParameters
@publish ExportUtility ProfileLines
@publish ExportUtility ProfileData
@publish ExportUtility profile_statistics
@publish ExportUtility line_profile
@publish ExportUtility read_profile_field
@publish ExportUtility pack_steps
@publish ParametersDef InitialParameters

@publish SolveProblem SimulationDiverged
@publish InputChecks check_inputs
@publish InputChecks InvalidInputs
