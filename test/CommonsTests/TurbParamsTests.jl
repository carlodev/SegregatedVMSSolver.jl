module TurbParametersTests

using Test
using SegregatedVMSSolver
using PartitionedArrays
using SyntheticEddyMethod
using Gridap: VectorValue
using LinearAlgebra: norm

using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.CreateProblem: boundary_velocities, create_boundary_conditions

const meshfile = joinpath(@__DIR__, "..", "..", "models", "sd7003s_3D_simple.msh")

# Airfoil case; with `domain`, a synthetic-eddy inflow entering there. The
# mesh is not read.
function airfoil_case(domain=nothing; D=3)
    physicalp = PhysicalParameters(Re=1000)
    timep = TimeParameters(0.0, 0.1, 1.0)
    solverp = SolverParameters(M=2)
    exportp = ExportParameters(printmodel=false)
    simparams = if domain === nothing
        SimulationParameters(timep, physicalp, solverp, exportp)
    else
        # Eddy centres for y in (-0.55, 0.55), z in (-0.05, 0.25).
        Vboxinfo = VirtualBox((-0.5, 0.5), (0.0, 0.2); σ=0.05)
        turbulencep = TurbulenceParameters(0.05, Vboxinfo, physicalp, domain)
        SimulationParameters(timep, physicalp, turbulencep, solverp, exportp)
    end
    return Airfoil(MeshParameters(1, D, meshfile), simparams, StabilizedProblem())
end

# The SEM fluctuation on the plane x = 0 of the virtual box, without the
# convective velocity.
sem(tp, t, y, z) = compute_fluct([0.0, y, z], t, tp.Eddies, 1.0, tp.Vboxinfo, tp.Re_stress) .- [1.0, 0.0, 0.0]

const zero3 = zero(VectorValue{3,Float64})

function main(distribute)
    t = 0.1
    ys = range(-0.4, 0.4; length=5)

    @testset "ArcInlet" begin
        tcase = airfoil_case(ArcInlet()) # R = 6
        @test tcase isa SimulationCase
        tp = turbulence_params(tcase)
        @test tp.Domain.R == 6.0

        u = [compute_fluctuation(VectorValue(-sqrt(36 - y^2), y, 0.1), t, tp, 1.0) for y in ys]
        @test all(u[i] == VectorValue(sem(tp, t, ys[i], 0.1)...) for i in eachindex(ys))
        @test any(norm(ui) > 0 for ui in u)
        @test compute_fluctuation(VectorValue(sqrt(36 - 0.01), 0.1, 0.1), t, tp, 1.0) == zero3 # downstream half
        @test compute_fluctuation(VectorValue(-3.0, 0.1, 0.1), t, tp, 1.0) == zero3 # inside the arc

        @test on_sem_boundary(VectorValue(-2.0, 0.0, 0.0), ArcInlet(R=2.0))
        @test !on_sem_boundary(VectorValue(-6.0, 0.0, 0.0), ArcInlet(R=2.0))
    end

    @testset "PlaneInlet" begin
        tp = turbulence_params(airfoil_case(PlaneInlet(x_inlet=-4.0)))

        u = [compute_fluctuation(VectorValue(-4.0, y, 0.1), t, tp, 1.0) for y in ys]
        @test all(u[i] == VectorValue(sem(tp, t, ys[i], 0.1)...) for i in eachindex(ys))
        @test any(norm(ui) > 0 for ui in u)
        @test compute_fluctuation(VectorValue(-3.9, 0.1, 0.1), t, tp, 1.0) == zero3 # off the plane
        @test on_sem_boundary(VectorValue(-4.0 + 1e-3, 0.0, 0.0), PlaneInlet(x_inlet=-4.0, tol=1e-2))

        # Points out of reach of the eddies are skipped: the result is the SEM one,
        # just within σ of the eddy centres and just beyond.
        σ = 0.05
        for (y, z) in ((0.55 + 0.9σ, 0.1), (0.55 + 1.1σ, 0.1), (-0.55 - 0.9σ, 0.1), (-0.55 - 1.1σ, 0.1),
                       (0.0, 0.25 + 0.9σ), (0.0, 0.25 + 1.1σ), (0.0, -0.05 - 0.9σ), (0.0, -0.05 - 1.1σ))
            @test compute_fluctuation(VectorValue(-4.0, y, z), t, tp, 1.0) == VectorValue(sem(tp, t, y, z)...)
        end
        @test sem(tp, t, 3.0, 0.1) == [0.0, 0.0, 0.0]
        @test compute_fluctuation(VectorValue(-4.0, 3.0, 0.1), t, tp, 1.0) == zero3

        # 2D: the plane point is (0, y, 0).
        tp2 = turbulence_params(airfoil_case(PlaneInlet(x_inlet=-4.0); D=2))
        u2 = compute_fluctuation(VectorValue(-4.0, 0.1), t, tp2, 1.0)
        @test u2 isa VectorValue{2,Float64}
        @test u2 == VectorValue(sem(tp2, t, 0.1, 0.0)[1:2]...)
    end

    @testset "Inflow boundary conditions" begin
        tcase = airfoil_case(PlaneInlet(x_inlet=-4.0))
        u_free, u_SEM, u_wall = boundary_velocities(tcase)
        x_in = VectorValue(-4.0, 0.1, 0.1)
        x_out = VectorValue(-3.0, 0.1, 0.1)
        @test u_free(t)(x_out) == VectorValue(1.0, 0.0, 0.0)
        @test u_SEM(t)(x_out) == u_free(t)(x_out)
        @test u_SEM(t)(x_in) == u_free(t)(x_in) + compute_fluctuation(x_in, t, turbulence_params(tcase), 1.0)
        @test u_wall(t)(x_in) == zero3

        u_tags, u_values, p_tags, _ = create_boundary_conditions(tcase, u_free, u_SEM, u_wall)
        @test u_tags == ["inlet", "limits", "airfoil"]
        @test u_values[1] === u_SEM
        @test p_tags == ["outlet"]

        # The default domain is ArcInlet.
        tp = TurbulenceParameters(0.05, VirtualBox((-0.5, 0.5), (0.0, 0.2); σ=0.05), PhysicalParameters(Re=1000))
        @test tp.Domain == ArcInlet()

        # Without eddies, u_SEM is the free stream, also on the inlet arc.
        u_free, u_SEM, _ = boundary_velocities(airfoil_case())
        @test u_SEM(t)(VectorValue(-6.0, 0.0, 0.1)) == u_free(t)(VectorValue(-6.0, 0.0, 0.1))
    end
end


end #end module
