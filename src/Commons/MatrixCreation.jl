module MatrixCreation
using Gridap
using Gridap.FESpaces
using GridapDistributed
using SparseArrays
using PartitionedArrays
using LinearAlgebra
using Parameters

using Gridap.Arrays

using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Equations
using SegregatedVMSSolver.VectorsOperations
using SegregatedVMSSolver.Profiling

export initialize_vectors
export initialize_matrices
export compute_matrices
export update_all_matrices_vectors!
export SegregatedMatrices
export SegregatedVectors


"""
    SegregatedMatrices

Matrices of the segregated scheme and the Dirichlet contributions of their
forms (the right-hand sides of the affine operators that assemble them):

- `Auu`, `Aup`, `Apu`, `App`: the blocks of the stabilized operator;
- `Tpu`: the time-derivative block of the continuity equation;
- `ML = Tuu + θ dt Auu`, and `inv_ML`, the inverse of its row sums;
- `S`: the pressure matrix;
- `Vec_Auu`, `Vec_Aup`, `Vec_Apu`, `Vec_App`: Dirichlet contributions of the
  four blocks, `Vec_Au = Vec_Auu + Vec_Aup` and `Vec_Ap = Vec_Apu + Vec_App`.

Tuu has no matrix of its own: it is assembled into the storage of `ML`.
"""
struct SegregatedMatrices{TTpu,TAuu,TAup,TApu,TApp,TML,TinvML,TS,TVuu,TVup,TVpu,TVpp,TVu,TVp}
    Tpu::TTpu
    Auu::TAuu
    Aup::TAup
    Apu::TApu
    App::TApp
    ML::TML
    inv_ML::TinvML
    S::TS
    Vec_Auu::TVuu
    Vec_Aup::TVup
    Vec_Apu::TVpu
    Vec_App::TVpp
    Vec_Au::TVu
    Vec_Ap::TVp
end

SegregatedMatrices(; Tpu, Auu, Aup, Apu, App, ML, inv_ML, S, Vec_Auu, Vec_Aup, Vec_Apu, Vec_App, Vec_Au, Vec_Ap) =
    SegregatedMatrices(Tpu, Auu, Aup, Apu, App, ML, inv_ML, S, Vec_Auu, Vec_Aup, Vec_Apu, Vec_App, Vec_Au, Vec_Ap)

"""
    SegregatedVectors

Vectors of the segregated scheme, with the ghost layout of the matrices they
multiply:

- `um`, `pm`, `am`: velocity, pressure and acceleration of the current inner
  iteration;
- `sum_pm`: sum of the pressure increments of the time step;
- `Δa_star`, `Δpm1`, `Δa`: increments of the inner iteration;
- `b1`, `b2`: right-hand sides of the velocity and pressure systems;
- `ũ_vector`: the velocity at the last four time steps, newest first, for
  the Taylor extrapolation of the advection velocity.
"""
struct SegregatedVectors{Tp,Tu,Ta,Tsp,Tdas,Tdp,Tda,Tb1,Tb2,Th}
    pm::Tp
    um::Tu
    am::Ta
    sum_pm::Tsp
    Δa_star::Tdas
    Δpm1::Tdp
    Δa::Tda
    b1::Tb1
    b2::Tb2
    ũ_vector::Th
end

SegregatedVectors(; pm, um, am, sum_pm, Δa_star, Δpm1, Δa, b1, b2, ũ_vector) =
    SegregatedVectors(pm, um, am, sum_pm, Δa_star, Δpm1, Δa, b1, b2, ũ_vector)


"""
    allocate_Mat_inv_ML(Mat_ML::PSparseMatrix)

Allocate a zero PVector where the inverse of the lumped mass matrix is stored.
"""
function allocate_Mat_inv_ML(Mat_ML::PSparseMatrix)
    return pzeros(Mat_ML.row_partition)
end


"""
    inv_lump_vel_mass!(Mat_inv_ML::PVector, Mat_ML::PSparseMatrix)

Compute the row-sum (lumped) approximation of `Mat_ML`, then store its
reciprocal in `Mat_inv_ML`. Operates locally on each rank.
"""
function inv_lump_vel_mass!(Mat_inv_ML::PVector, Mat_ML::PSparseMatrix)
    values = map(Mat_ML.matrix_partition) do val
        N    = maximum(rowvals(val))
        V    = zeros(N)
        vals = nonzeros(val)
        j    = 1
        for i in rowvals(val)
            V[i] += vals[j]
            j   += 1
        end
        @. V = 1 / V
        V
    end
    Mat_inv_ML .= PVector(values, Mat_ML.row_partition)
end


"""
    initialize_vectors(matrices::SegregatedMatrices, uh0, ph0) -> SegregatedVectors

Allocate the persistent vectors used by the segregated solver: velocity,
pressure, acceleration, their increments, and the RHS buffers `b1` and `b2`.
"""
function initialize_vectors(matrices::SegregatedMatrices, uh0, ph0)
    (; Tpu, Auu, Aup, Apu, ML, S, Vec_Au, Vec_Ap) = matrices

    um = GridapDistributed.change_ghost(get_free_dof_values(uh0), Auu)

    return SegregatedVectors(;
        pm = GridapDistributed.change_ghost(get_free_dof_values(ph0), Aup),
        um,
        am = pazeros(ML),
        sum_pm = pazeros(Aup),
        Δa_star = pazeros(Apu),
        Δpm1 = pazeros(S),
        Δa = pazeros(Tpu),
        b1 = pazeros(Vec_Au),
        b2 = pazeros(Vec_Ap),
        ũ_vector = create_ũ_vector(um))
end


function initialize_matrices(u_adv, problem, simcase)
    @info "allocating matrices and vectors"
    matrices = allocate_all_matrices_vectors(u_adv, problem, simcase)
    @info "matrices and vectors allocated"

    @info "filling matrices and vectors with values"
    @time update_all_matrices_vectors!(matrices, u_adv, problem, simcase)
    @info "matrices and vectors updated"
    # Collect the garbage of the allocation (triplets, cell matrices) now:
    # Julia's collector does not see PETSc's memory, so otherwise this garbage
    # is still alive when PETSc allocates its matrices and preconditioners.
    GC.gc()
    record_memory!("matrices filled")

    return matrices
end


"""
    allocate_all_matrices_vectors(u_adv, problem, simcase)

Allocate the matrices and vectors of the segregated scheme.

Building a sparsity pattern goes through (row, column, value) triplets for
every entry of every cell matrix, the largest transient allocation of the
setup. Matrices on the same pair of spaces have the same pattern, so only one
matrix per pair is built from triplets, and the others are copies of it
(values, pattern and assembly cache):

- (U, V): Auu, and ML;
- (P, V): Aup;
- (U, Q): Apu, and Tpu;
- (P, Q): App, and S.

Tuu has no matrix of its own: it is assembled into ML's storage, and ML =
Tuu + θ dt Auu is completed in place (see `update_all_matrices_vectors!`).
"""
function allocate_all_matrices_vectors(u_adv, problem, simcase)
    _, _, Auu, Aup, Apu, App, _, _, rhs = segregated_equations(u_adv, problem, simcase)

    (; Utn1, Ptn1, V, Q) = problem

    Mat_Auu, Vec_Auu = allocate_matrix_and_vector(Auu, rhs, Utn1, V)
    record_memory!("allocate Auu")
    Mat_Aup, Vec_Aup = allocate_matrix_and_vector(Aup, rhs, Ptn1, V)
    record_memory!("allocate Aup")
    Mat_Apu, Vec_Apu = allocate_matrix_and_vector(Apu, rhs, Utn1, Q)
    record_memory!("allocate Apu")
    Mat_App, Vec_App = allocate_matrix_and_vector(App, rhs, Ptn1, Q)
    record_memory!("allocate App")

    Mat_ML  = copy(Mat_Auu)
    Mat_Tpu = copy(Mat_Apu)
    Mat_S   = copy(Mat_App)
    record_memory!("copy ML Tpu S")

    Mat_inv_ML = allocate_Mat_inv_ML(Mat_ML)
    Vec_Ap     = Vec_Apu + Vec_App
    Vec_Au     = Vec_Auu + Vec_Aup

    return SegregatedMatrices(; Tpu=Mat_Tpu, Auu=Mat_Auu, Aup=Mat_Aup, Apu=Mat_Apu, App=Mat_App,
        ML=Mat_ML, inv_ML=Mat_inv_ML, S=Mat_S,
        Vec_Auu, Vec_Aup, Vec_Apu, Vec_App, Vec_Au, Vec_Ap)
end


function allocate_matrix_and_vector(a::Function, rhs::Function, U, V)
    feop = AffineFEOperator(a, rhs, U, V)
    return get_matrix(feop), get_vector(feop)
end


"""
    update_all_matrices_vectors!(matrices, u_adv, problem, simcase)

Reassemble all bilinear-form matrices and their associated Dirichlet
contribution vectors in place, then refresh the lumped inverse `Mat_inv_ML`
and the combined Vec_Au, Vec_Ap.
"""
function update_all_matrices_vectors!(matrices::SegregatedMatrices, u_adv, problem, simcase)
    (; Vec_Auu, Vec_Aup, Vec_Apu, Vec_App, Vec_Au, Vec_Ap) = matrices
    Mat_Tpu, Mat_Auu, Mat_Aup, Mat_Apu, Mat_App = matrices.Tpu, matrices.Auu, matrices.Aup, matrices.Apu, matrices.App
    Mat_ML, Mat_inv_ML, Mat_S = matrices.ML, matrices.inv_ML, matrices.S

    (; Utn1, Ptn1, V, Q) = problem

    @timeit TIMER "weak forms" begin
        Tuu, Tpu, Auu, Aup, Apu, App, _, S, _ = segregated_equations(u_adv, problem, simcase)
    end

    @timeit TIMER "Tpu" update_matrix!(Tpu, Mat_Tpu, Utn1, Q)

    @timeit TIMER "Auu" update_matrix_vector!(Auu, Mat_Auu, Vec_Auu, Utn1, V)
    @timeit TIMER "Aup" update_matrix_vector!(Aup, Mat_Aup, Vec_Aup, Ptn1, V)
    @timeit TIMER "Apu" update_matrix_vector!(Apu, Mat_Apu, Vec_Apu, Utn1, Q)
    @timeit TIMER "App" update_matrix_vector!(App, Mat_App, Vec_App, Ptn1, Q)

    @timeit TIMER "S" update_matrix!(S,  Mat_S,  Ptn1, Q)

    # ML(u,v) = Tuu(u,v) + θ dt Auu(u,v): assemble Tuu into ML's storage,
    # then add θ dt Auu in place, instead of integrating Tuu and Auu a second
    # time. Element by element this is the same Tuu + θ dt Auu as before, when
    # Tuu had a matrix of its own.
    (; θ) = solver_params(simcase)
    (; dt) = time_params(simcase)
    @timeit TIMER "ML" begin
        @timeit TIMER "Tuu" update_matrix!(Tuu, Mat_ML, Utn1, V)
        if !add_scaled!(Mat_ML, Mat_Auu, θ * dt)
            ML = segregated_equations(u_adv, problem, simcase)[7]
            update_matrix!(ML, Mat_ML, Utn1, V)
        end
    end

    @timeit TIMER "lumped ML inverse" inv_lump_vel_mass!(Mat_inv_ML, Mat_ML)

    # In-place combination, no temporary PVector created.
    @. Vec_Ap = Vec_Apu + Vec_App
    @. Vec_Au = Vec_Auu + Vec_Aup
end


function update_matrix_vector!(a::Function, A::AbstractMatrix, b::AbstractVector, U, V)
    dv = get_fe_basis(V)
    du = get_trial_fe_basis(U)

    mat_contribs = a(du, dv)

    uhd  = zero(U)
    data = collect_cell_matrix_and_vector(U, V, mat_contribs, 0.0, uhd)

    assembler = SparseMatrixAssembler(U, V)
    assemble_matrix_and_vector!(A, b, assembler, data)
end


"""
    add_scaled!(C, B, β)

Set `C = C + β B` in place when the two matrices have the same sparsity
pattern on every part, as the copies made by `allocate_all_matrices_vectors`
do. Returns `false`, leaving `C` untouched, otherwise. The decision is
collective.
"""
function add_scaled!(C::PSparseMatrix, B::PSparseMatrix, β::Float64)
    same = map(partition(C), partition(B)) do c, b
        Int(same_pattern(c, b))
    end
    PartitionedArrays.getany(reduction(min, same; destination=:all)) == 1 || return false
    map(partition(C), partition(B)) do c, b
        @. c.nzval = c.nzval + β * b.nzval
    end
    return true
end

same_pattern(_, _) = false
same_pattern(a::SparseMatrixCSC, b::SparseMatrixCSC) =
    size(a) == size(b) && a.colptr == b.colptr && a.rowval == b.rowval


function update_matrix!(a::Function, A::AbstractMatrix, U, V)
    dv = get_fe_basis(V)
    du = get_trial_fe_basis(U)

    mat_contribs = a(du, dv)
    data         = collect_cell_matrix(U, V, mat_contribs)

    assembler = SparseMatrixAssembler(U, V)
    assemble_matrix!(A, assembler, data)
end


end # module
