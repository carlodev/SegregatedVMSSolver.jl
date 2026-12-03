module GroupedFormsTests

using Test
using Gridap
using GridapDistributed
using PartitionedArrays
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Equations: segregated_equations, cconv, is_VMS, compute_stab_coeff,
    momentum_stabilization, continuity_stabilization

"""
The forms of `segregated_equations` before the terms were grouped by trial
factor (2026-12-02), one integral per term, as the reference.
"""
function reference_equations(u_adv, problem::FEProblem, simcase::SimulationCase)
    (; ν) = physical_params(simcase)
    (; dt) = time_params(simcase)
    (; θ) = solver_params(simcase)
    sprob = simcase.sprob
    (; dΩ) = problem
    skewcoeff = sprob.skew * 0.5
    vms_activation = is_VMS(sprob.method)
    stab_coeff = compute_stab_coeff(simcase, problem)
    Tm = momentum_stabilization(u_adv, stab_coeff, simcase)
    Tc = continuity_stabilization(u_adv, stab_coeff, simcase)

    Auu_vms1(u, v) = ∫(vms_activation .* u_adv ⋅ (∇(v))' * Tm ⊙ (cconv ∘ (u_adv, ∇(u))))dΩ +
                     ∫((vms_activation * skewcoeff) .* u_adv ⋅ (∇(v))' * Tm ⊙ (u_adv ⋅ (∇ ⋅ u)))dΩ
    Tuu_vms1(u, v) = ∫(vms_activation .* u_adv ⋅ (∇(v))' * Tm ⊙ u)dΩ
    Aup_vms1(p, v) = ∫(vms_activation .* u_adv ⋅ (∇(v))' * Tm ⊙ (∇(p)))dΩ
    Tuu(u, v) = ∫((v + Tm * (cconv ∘ (u_adv, ∇(v)))) ⊙ u)dΩ + Tuu_vms1(u, v)
    Tpu(u, q) = ∫(Tm * (∇(q)) ⊙ u)dΩ
    Auu1(u, v) = ∫(ν * ∇(v) ⊙ ∇(u) + (cconv ∘ (u_adv, ∇(u))) ⋅ v + (Tm * (cconv ∘ (u_adv, ∇(v)))) ⊙ (cconv ∘ (u_adv, ∇(u))))dΩ
    Auu2(u, v) = ∫((Tc * (∇ ⋅ v)) ⊙ (∇ ⋅ u) + skewcoeff .* u_adv ⋅ (v + Tm * (cconv ∘ (u_adv, ∇(v)))) ⋅ (∇ ⋅ u))dΩ
    Auu(u, v) = Auu1(u, v) + Auu2(u, v) + Auu_vms1(u, v)
    Aup(p, v) = ∫(v ⋅ (∇(p)) + (Tm * (cconv ∘ (u_adv, ∇(v)))) ⊙ ∇(p))dΩ + Aup_vms1(p, v)
    Apu(u, q) = ∫(q * (∇ ⋅ u) + skewcoeff .* Tm ⋅ (∇(q)) ⋅ u_adv ⋅ (∇ ⋅ u) + Tm * (∇(q)) ⊙ (cconv ∘ (u_adv, ∇(u))))dΩ
    App(p, q) = ∫((Tm * ∇(q)) ⊙ (∇(p)))dΩ
    ML(u, v) = Tuu(u, v) + (θ * dt) * Auu(u, v)
    S(p, q) = -θ * ∫((dt .+ Tm) ⋅ ((∇(q))' ⊙ (∇(p))))dΩ
    return Tuu, Tpu, Auu, Aup, Apu, App, ML, S
end

function parameters_case(D, method; skew=false, coeff_method=TensorFormulation())
    timep = TimeParameters(t0=0.0, dt=0.05, tF=1.0)
    physicalp = PhysicalParameters(Re=500)
    simparams = SimulationParameters(timep, physicalp, SolverParameters(), ExportParameters(printmodel=false))
    meshp = MeshParameters(D == 2 ? (2, 2) : (2, 1, 1), D; N=4, L=0.5)
    sprob = StabilizedProblem(method=method, coeff_method=coeff_method, skew=skew)
    return TaylorGreen(Periodic(meshp, physicalp), meshp, simparams, sprob)
end

own(a) = reduce(vcat, collect(own_values(a)))
relerr(a, b) = maximum(abs, a - b) / maximum(abs, b)

"""
Q2 spaces on a small mesh: 2D with a Dirichlet boundary (so the Dirichlet
vectors of the forms are not zero), or 3D periodic as TaylorGreen3D.
"""
function problem_and_velocity(distribute, D)
    if D == 2
        ranks = distribute(LinearIndices((4,)))
        model = CartesianDiscreteModel(ranks, (2, 2), (0, 1, 0, 1), (5, 4))
        V = TestFESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, 2); dirichlet_tags="boundary")
        U = TrialFESpace(V, x -> VectorValue(x[2] * (1 - x[2]), 0.3 * x[1]))
        u = x -> VectorValue(sin(2x[1]) * x[2] + 0.2, cos(3x[2]) * x[1] - 0.1)
    else
        ranks = distribute(LinearIndices((2,)))
        model = CartesianDiscreteModel(ranks, (2, 1, 1), (0, 1, 0, 1, 0, 1), (4, 3, 3); isperiodic=(true, true, true))
        V = TestFESpace(model, ReferenceFE(lagrangian, VectorValue{3,Float64}, 2))
        U = TrialFESpace(V)
        # Anonymous: two local methods u(x) in the branches would be one function.
        u = x -> VectorValue(sin(2π * x[1]) * cos(2π * x[2]), -cos(2π * x[1]) * sin(2π * x[2]) + 0.1, 0.3 * sin(2π * x[3]))
    end
    Q = TestFESpace(model, ReferenceFE(lagrangian, Float64, 2))
    P = TrialFESpace(Q)
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 4)
    problem = FEProblem(ranks, model, U, V, P, Q, Ω, dΩ, 4)
    # u is in the velocity space without its Dirichlet values: U(t) is not used.
    u_adv = interpolate_everywhere(u, U)
    return problem, u_adv
end

"""
Every matrix of `segregated_equations`, and the Dirichlet vectors of the four
blocks, against the reference forms.
"""
function compare_forms(distribute, D, simcase)
    problem, u_adv = problem_and_velocity(distribute, D)
    (; U, V, P, Q) = problem
    new = segregated_equations(u_adv, problem, simcase)
    ref = reference_equations(u_adv, problem, simcase)
    spaces = (Tuu=(U, V), Tpu=(U, Q), Auu=(U, V), Aup=(P, V), Apu=(U, Q), App=(P, Q), ML=(U, V), S=(P, Q))
    zero_rhs(v) = 0.0
    for (k, name) in enumerate(keys(spaces))
        trial, test = spaces[name]
        op_new = AffineFEOperator(new[k], zero_rhs, trial, test)
        op_ref = AffineFEOperator(ref[k], zero_rhs, trial, test)
        A_new, A_ref = get_matrix(op_new), get_matrix(op_ref)
        @test PartitionedArrays.matching_own_indices(axes(A_new, 1), axes(A_ref, 1))
        vals(A) = reduce(vcat, collect(map(a -> a.nzval, partition(A))))
        @test maximum(abs, vals(A_ref)) > 0
        err = relerr(vals(A_new), vals(A_ref))
        err <= 1e-12 || @info "$(name): relative difference $err"
        @test err <= 1e-12
        b_new, b_ref = own(get_vector(op_new)), own(get_vector(op_ref))
        if maximum(abs, b_ref) > 0
            @test relerr(b_new, b_ref) <= 1e-12
        else
            @test maximum(abs, b_new) == 0
        end
    end
end

# Every branch of the forms (VMS or SUPG, skew or not, 2D or 3D), without all
# their combinations: each one compiles its own forms.
function main(distribute)
    @testset "Forms grouped by trial factor" begin
        for (D, method, skew) in ((3, VMS(2), false), (2, VMS(2), false), (2, VMS(2), true), (2, SUPG(2), true))
            @testset "D = $D, $(nameof(typeof(method))), skew = $skew" begin
                compare_forms(distribute, D, parameters_case(D, method; skew))
            end
        end
        @testset "SUPG, scalar τ" compare_forms(distribute, 2, parameters_case(2, SUPG(2); coeff_method=ScalarFormulation()))
    end
end

end
