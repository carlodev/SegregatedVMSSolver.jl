module TurbParametersTests

using Test
using SegregatedVMSSolver
using PartitionedArrays
using SyntheticEddyMethod
using Gridap: VectorValue
using LinearAlgebra: norm
using Random

using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.CreateProblem: boundary_velocities, create_boundary_conditions

const meshfile = joinpath(@__DIR__, "..", "..", "models", "sd7003s_3D_simple.msh")

# Airfoil case; with `domain`, a synthetic-eddy inflow entering there. The
# mesh is not read.
function airfoil_case(domain=nothing; D=3, timep=TimeParameters(0.0, 0.1, 1.0))
    physicalp = PhysicalParameters(Re=1000)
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

    @testset "DFSEM" begin
        physicalp = PhysicalParameters(Re=1000)
        vbox() = VirtualBox((-0.5, 0.5), (0.0, 0.2); σ=0.05)
        tp_sem = TurbulenceParameters(0.05, vbox(), physicalp, PlaneInlet(x_inlet=-4.0))
        tp_df = TurbulenceParameters(0.05, vbox(), physicalp, PlaneInlet(x_inlet=-4.0); DFSEM=true)
        @test !tp_sem.DFSEM && tp_df.DFSEM
        @test [e.xᵢ for e in tp_df.Eddies] == [e.xᵢ for e in tp_sem.Eddies] # same seed, same eddies

        dfsem(tp, t, y, z) = compute_fluct([0.0, y, z], t, tp.Eddies, 1.0, tp.Vboxinfo, tp.Re_stress; DFSEM=true) .- [1.0, 0.0, 0.0]
        u = [compute_fluctuation(VectorValue(-4.0, y, 0.1), t, tp_df, 1.0) for y in ys]
        @test all(u[i] == VectorValue(dfsem(tp_df, t, ys[i], 0.1)...) for i in eachindex(ys))
        @test any(norm(ui) > 0 for ui in u)
        @test u != [compute_fluctuation(VectorValue(-4.0, y, 0.1), t, tp_sem, 1.0) for y in ys]
        @test compute_fluctuation(VectorValue(-4.0, 3.0, 0.1), t, tp_df, 1.0) == zero3 # out of reach

        # Spherical eddies only.
        vb_aniso = VirtualBox([-0.5, 0.5], [0.0, 0.2], [0.1, 0.05, 0.05])
        @test_throws ArgumentError TurbulenceParameters(0.05, vb_aniso, physicalp, PlaneInlet(x_inlet=-4.0); DFSEM=true)
        @test TurbulenceParameters(0.05, vb_aniso, physicalp, PlaneInlet(x_inlet=-4.0)).DFSEM == false
    end

    @testset "Eddy convection and counters" begin
        # The explicit convection moves the eddies as the lazy one of
        # compute_fluct: the same draws for the re-entering eddies (from the
        # box RNG, or the global one before SyntheticEddyMethod 0.5).
        tp = turbulence_params(airfoil_case(PlaneInlet(x_inlet=-4.0)))
        tp_lazy = deepcopy(tp)
        x_before = [e.xᵢ[1] for e in tp.Eddies]
        t1 = 0.5 # dt U₀ = 0.5, a third of the box length 31σ

        Random.seed!(7)
        n_reentered = convect_inflow_eddies!(tp, t1, 1.0)
        Random.seed!(7)
        compute_fluct([0.0, 0.1, 0.1], t1, tp_lazy.Eddies, 1.0, tp_lazy.Vboxinfo, tp_lazy.Re_stress)
        @test [e.xᵢ for e in tp.Eddies] == [e.xᵢ for e in tp_lazy.Eddies]
        @test [e.ϵᵢ for e in tp.Eddies] == [e.ϵᵢ for e in tp_lazy.Eddies]
        @test tp.Vboxinfo.T == t1
        # The others moved by dt U₀.
        @test 0 < n_reentered < length(tp.Eddies)
        @test length(tp.Eddies) - n_reentered == count(i -> tp.Eddies[i].xᵢ[1] == x_before[i] + t1 * 1.0, eachindex(x_before))
        # Nothing moves at the same time or earlier.
        @test convect_inflow_eddies!(tp, t1, 1.0) == 0
        @test convect_inflow_eddies!(tp, 0.1, 1.0) == 0
        @test [e.xᵢ for e in tp.Eddies] == [e.xᵢ for e in tp_lazy.Eddies]

        # The counters: two inlet points, one within reach of the eddies.
        tp.counters = SEMCounters()
        compute_fluctuation(VectorValue(-4.0, 0.1, 0.1), t1, tp, 1.0)
        compute_fluctuation(VectorValue(-4.0, 3.0, 0.1), t1, tp, 1.0) # out of reach
        compute_fluctuation(VectorValue(-3.0, 0.1, 0.1), t1, tp, 1.0) # off the inlet
        @test tp.counters.inlet_points == 2
        @test tp.counters.reached_points == 1
        @test tp.counters.fluct_ns > 0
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

    @testset "Inflow ramp" begin
        # The ramp goes from 0 at t0 = 1 to 1 at t_endramp = 3, at s = (t - 1)/2.
        x_in = VectorValue(-4.0, 0.1, 0.1)
        for (ramp_type, shape) in ((:linear, s -> s), (:sin, s -> (1 - cospi(s)) / 2))
            timep = TimeParameters(t0=1.0, dt=0.1, tF=5.0, t_endramp=3.0, ramp_type=ramp_type)
            u_free, u_SEM, _ = boundary_velocities(airfoil_case(PlaneInlet(x_inlet=-4.0); timep))
            @test u_free(1.0)(x_in) == zero3
            @test u_SEM(1.0)(x_in) == zero3
            @test u_free(1.5)(x_in) ≈ VectorValue(shape(0.25), 0.0, 0.0)
            @test u_free(2.0)(x_in) ≈ VectorValue(0.5, 0.0, 0.0)
            @test u_free(3.0)(x_in) == VectorValue(1.0, 0.0, 0.0)
            @test u_free(4.0)(x_in) == VectorValue(1.0, 0.0, 0.0)
        end

        # The sin ramp has zero slope at both ends.
        r(t) = SegregatedVMSSolver.CreateProblem.ramp_factor(t, 1.0, 3.0, :sin)
        δ = 1e-4
        @test r(1.0 + δ) < 1e-7
        @test 1 - r(3.0 - δ) < 1e-7
        @test r(2.0) ≈ 0.5

        # Without t_endramp the inflow is u_in from t0 on.
        timep = TimeParameters(t0=1.0, dt=0.1, tF=5.0)
        u_free, _, _ = boundary_velocities(airfoil_case(; timep))
        @test u_free(1.0)(VectorValue(-6.0, 0.0, 0.1)) == VectorValue(1.0, 0.0, 0.0)

        @test_throws AssertionError TimeParameters(t0=0.0, dt=0.1, tF=1.0, ramp_type=:cubic)
    end
end


end #end module
