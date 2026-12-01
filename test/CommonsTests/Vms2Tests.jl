module Vms2Tests

using Test
using Gridap
using GridapDistributed
using PartitionedArrays
using LinearAlgebra: norm
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Equations: vms2_rhs, has_reynolds_stress
using SegregatedVMSSolver.MatrixCreation: update_vms2_vector!
using SegregatedVMSSolver.SolveProblem: solve_case

# Parameters only: dt, ν and the coefficients of τm. The mesh is not used.
function parameters_case(reynolds_stress)
    timep = TimeParameters(t0=0.0, dt=0.1, tF=1.0)
    physicalp = PhysicalParameters(Re=1000)
    simparams = SimulationParameters(timep, physicalp, SolverParameters(), ExportParameters(printmodel=false))
    meshp = MeshParameters((2, 2), 2; N=6, L=0.5)
    return TaylorGreen(Periodic(meshp, physicalp), meshp, simparams, StabilizedProblem(VMS(2; reynolds_stress)))
end

own(a) = reduce(vcat, collect(own_values(a)))

"""
The second VMS term against an analytic reference, on Q2 elements, with
fields in the FE spaces: the integrands of the two are the same at every
quadrature point. The velocity u = (1+t)(y², x) has (u⋅∇)u = (1+t)²(2xy, y²),
while (∇u)u would give (1+t)²(x, 2xy²): the test fixes the orientation of the
convective term, the sign of the time derivative and the metric G of τm.
"""
function exactness(distribute)
    simcase = parameters_case(true)
    (; dt) = time_params(simcase)
    (; ν) = physical_params(simcase)
    C₁, C₂ = Float64.(simcase.sprob.coeff_method.Ci)

    n = 6
    h = 1 / n
    ranks = distribute(LinearIndices((4,)))
    model = CartesianDiscreteModel(ranks, (2, 2), (0, 1, 0, 1), (n, n))
    # No Dirichlet boundary: interpolate_everywhere of GridapDistributed writes
    # the Dirichlet values into the trial space, so uh_prev would overwrite
    # those of uh.
    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, 2)
    reffe_p = ReferenceFE(lagrangian, Float64, 2)
    V = TestFESpace(model, reffe_u)
    U = TrialFESpace(V)
    Q = TestFESpace(model, reffe_p)
    P = TrialFESpace(Q)
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 6)
    problem = FEProblem(ranks, model, U, V, P, Q, Ω, dΩ, 6)
    problem.Utn1 = U

    t1 = 0.3
    u(t) = x -> (1 + t) * VectorValue(x[2]^2, x[1])
    p(x) = (x[1]^2 + 2 * x[2]^2) / 2
    uh = interpolate_everywhere(u(t1), U)
    uh_prev = interpolate_everywhere(u(t1 - dt), U)
    ph = interpolate_everywhere(p, P)

    # Reference: Rm and τm written out. On the reference cell [0,1]², the
    # metric of a square of side h is G = I/h².
    Rm(x) = VectorValue(x[2]^2, x[1]) + (1 + t1)^2 * VectorValue(2 * x[1] * x[2], x[2]^2) + VectorValue(x[1], 2 * x[2])
    G = TensorValue(1 / h^2, 0.0, 0.0, 1 / h^2)
    GG = 2 / h^4
    τ(w) = (C₁ * (2 / dt)^2 + w ⋅ G ⋅ w + C₂ * ν^2 * GG)^(-1 / 2)
    u′(x) = τ(u(t1)(x)) * Rm(x)
    σ(x) = outer(u′(x), u′(x))

    F = assemble_vector(vms2_rhs(uh, uh_prev, ph, problem, simcase), V)
    F_ref = assemble_vector(v -> ∫(∇(v) ⊙ σ)dΩ, V)
    @test PartitionedArrays.matching_own_indices(axes(F, 1), axes(F_ref, 1))
    @test maximum(abs, own(F_ref)) > 0
    @test maximum(abs, own(F) - own(F_ref)) <= 1e-12 * maximum(abs, own(F_ref))

    # In place, into a vector with the layout of b1 (the Dirichlet vector of
    # an AffineFEOperator), over values that must be overwritten.
    b = get_vector(AffineFEOperator((u, v) -> ∫(∇(u) ⊙ ∇(v))dΩ, v -> 0.0, U, V))
    fill!(b, 1.0)
    update_vms2_vector!(b, uh, uh_prev, ph, problem, simcase)
    @test PartitionedArrays.matching_own_indices(axes(b, 1), axes(F_ref, 1))
    @test maximum(abs, own(b) - own(F_ref)) <= 1e-12 * maximum(abs, own(F_ref))

    # Zero residual, zero term: a constant velocity, steady, and no pressure.
    # The gradient of the interpolated constant is round-off, ~1e-14.
    uc = interpolate_everywhere(VectorValue(1.0, 0.5), U)
    pc = interpolate_everywhere(0.0, P)
    @test maximum(abs, own(assemble_vector(vms2_rhs(uc, uc, pc, problem, simcase), V))) <= 1e-20 * maximum(abs, own(F_ref))
end

function tgv_case(nsteps, reynolds_stress)
    dt = 0.01
    timep = TimeParameters(t0=0.0, dt=dt, tF=nsteps * dt)
    physicalp = PhysicalParameters(Re=1000, c=1.0)
    solverp = SolverParameters(M=5, matrix_freq_update=1, Number_Skip_Expansion=5)
    exportp = ExportParameters(printmodel=false, printinitial=false, benchmark=true)
    meshp = MeshParameters((2, 2), 2; N=8, L=0.5)
    simparams = SimulationParameters(timep, physicalp, solverp, exportp)
    return TaylorGreen(Periodic(meshp, physicalp), meshp, simparams, StabilizedProblem(VMS(1; reynolds_stress)))
end

function final_velocity(distribute, simcase)
    problem = SegregatedVMSSolver.setup_case(simcase, distribute)
    _, vectors = solve_case(problem, simcase)
    return own(vectors.um)
end

"""
In the solver: no change during the first 4 steps, a small one after.
"""
function solver(distribute)
    mktempdir() do dir
        cd(dir) do
            @test final_velocity(distribute, tgv_case(4, true)) == final_velocity(distribute, tgv_case(4, false))
            on = final_velocity(distribute, tgv_case(6, true))
            off = final_velocity(distribute, tgv_case(6, false))
            δ = maximum(abs, on - off) / maximum(abs, off)
            @info "second VMS term, TGV 2D, Q1 8×8, 6 steps: relative change of the velocity $δ"
            @test 0 < δ < 1e-2
        end
    end
end

function main(distribute)
    @testset "Second VMS term" begin
        @test has_reynolds_stress(parameters_case(true))
        @test !has_reynolds_stress(parameters_case(false))
        @test !has_reynolds_stress(StabilizedProblem(SUPG(1)).method)
        @test VMS(2) == VMS(order=2, reynolds_stress=false)
        @test VMS(2; reynolds_stress=true).reynolds_stress
        @test_throws AssertionError SolverParameters(Number_Skip_Expansion=4)

        @testset "exactness" exactness(distribute)
        @testset "solver" solver(distribute)
    end
end

end
