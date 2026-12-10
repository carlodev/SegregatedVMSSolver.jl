module ExportUtilityTests

using Test
using LinearAlgebra
using Gridap
using SegregatedVMSSolver
using SegregatedVMSSolver.ExportUtility: rotation, VTKExtensionFilter
using Logging: with_logger

# The friction tangent must be a unit vector orthogonal to the normal.
function test_rotation()
    # 2D and extruded 3D surfaces: the normal rotated by π/2 in the xy plane.
    @test rotation(VectorValue(0.6, 0.8)) == VectorValue(-0.8, 0.6)
    @test rotation(VectorValue(0.6, 0.8, 0.0)) == VectorValue(-0.8, 0.6, 0.0)

    # General 3D normals.
    for n in (VectorValue(0.6, 0.0, 0.8), VectorValue(1.0, 2.0, 3.0) / norm(VectorValue(1.0, 2.0, 3.0)),
              VectorValue(-0.3, 0.4, -sqrt(1 - 0.25)))
        t = rotation(n)
        @test abs(t ⋅ n) < 1e-14
        @test norm(t) ≈ 1
        @test t[3] == 0 # chordwise: in the xy plane
    end

    # Normal along z: any unit tangent, here e_x.
    @test rotation(VectorValue(0.0, 0.0, 1.0)) == VectorValue(1.0, 0.0, 0.0)
end

# A module with the name of the package that warns.
module WriteVTK end

# The filter around writevtk drops WriteVTK's warning on the extension of the
# part files only: other messages, and the same text from another module, pass.
function test_vtk_extension_filter()
    logger = Test.TestLogger()
    with_logger(VTKExtensionFilter(logger)) do
        Core.eval(WriteVTK, :(@warn "detected extension '.vtu_1' does not correspond to dataset type.\nAppending '.vtu' to filename."))
        Core.eval(WriteVTK, :(@warn "another WriteVTK warning"))
        @warn "detected extension '.x' from another module"
        @info "an info message"
    end
    @test [r.message for r in logger.logs] ==
          ["another WriteVTK warning", "detected extension '.x' from another module", "an info message"]
end

function main()
    test_rotation()
    test_vtk_extension_filter()
end

end
