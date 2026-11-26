module ExportUtilityTests

using Test
using LinearAlgebra
using Gridap
using SegregatedVMSSolver
using SegregatedVMSSolver.ExportUtility: rotation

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

main() = test_rotation()

end
