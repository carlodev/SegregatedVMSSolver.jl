module MatrixCreation
using Gridap
using Gridap.FESpaces
using GridapDistributed
using SparseArrays
using PartitionedArrays
using LinearAlgebra
using Parameters

using Gridap.Arrays
using Gridap.CellData: DomainContribution, add_contribution!, get_domains
using GridapDistributed: DistributedDomainContribution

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
export update_vms2_vector!


"""
    SegregatedMatrices

Matrices of the segregated scheme and the Dirichlet contributions of their
forms (the right-hand sides of the affine operators that assemble them):

- `Auu`, `Aup`, `Apu`, `App`: the blocks of the stabilized operator;
- `Tpu`: the time-derivative block of the continuity equation;
- `ML = Tuu + θ dt Auu`, the matrix of the velocity system;
- `inv_ML`, the diagonal approximation of `ML⁻¹` in the velocity correction:
  the inverse of the HRZ-lumped velocity mass matrix (see `hrz_lumped_mass`),
  or with `SolverParameters(lumping=:rowsum)` the inverse of the row sums of
  `ML` (see `inverse_row_sums!`);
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
  the Taylor extrapolation of the advection velocity;
- `f_vms2`: the second VMS term on the right-hand side of the velocity
  system (see `vms2_rhs`), with the layout of `b1`; `nothing` without
  `VMS(reynolds_stress=true)`.
"""
struct SegregatedVectors{Tp,Tu,Ta,Tsp,Tdas,Tdp,Tda,Tb1,Tb2,Th,Tf}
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
    f_vms2::Tf
end

SegregatedVectors(; pm, um, am, sum_pm, Δa_star, Δpm1, Δa, b1, b2, ũ_vector, f_vms2=nothing) =
    SegregatedVectors(pm, um, am, sum_pm, Δa_star, Δpm1, Δa, b1, b2, ũ_vector, f_vms2)


"""
    hrz_lumped_mass(V, dΩ, D) -> PVector

Lumped mass matrix of the velocity space `V` (`D` components), by HRZ
(Hinton–Rock–Zienkiewicz) lumping: on every cell `K`, the diagonal of the
cell mass matrix, `∫_K φᵢ⋅φᵢ`, scaled so that it adds up to the mass of the
cell, `D |K|`, then assembled over the free DOFs of `V`.

Unlike row-sum lumping, HRZ gives positive entries for every element type and
order. Row-sum lumping gives a zero lumped mass at the vertices of P2
triangles (`∫φ = 0` there) and a negative one at the vertices of P2
tetrahedra (`-|K|/20`). On a P2 triangle HRZ gives `|K|/19` at the vertices
and `16|K|/57` at the edge nodes. On affine P1, Q1 and Q2 cells the two
lumpings are the same, and on Q3 cells they differ.
"""
function hrz_lumped_mass(V, dΩ, D::Int)
    v = get_fe_basis(V)
    # Both factors are the test basis, so the integrand is φᵢ⋅φᵢ for each i:
    # the result is a cell vector, the diagonal of the cell mass matrix.
    cell_diagonal = ∫(v ⋅ v)dΩ
    cell_mass = ∫(Float64(D))dΩ
    return assemble_vector(map_cell_arrays(hrz_scaling, cell_diagonal, cell_mass), V)
end

hrz_scaling(diagonal, mass) = (mass / sum(diagonal)) .* diagonal

"""
    map_cell_arrays(f, a, b)

The domain contribution whose cell arrays are `f` applied to the cell arrays
of the contributions `a` and `b`, cell by cell, on each triangulation of `a`.
"""
function map_cell_arrays(f, a::DomainContribution, b::DomainContribution)
    c = DomainContribution()
    for trian in get_domains(a)
        add_contribution!(c, trian, lazy_map(f, a[trian], b[trian]))
    end
    return c
end

map_cell_arrays(f, a::DistributedDomainContribution, b::DistributedDomainContribution) =
    DistributedDomainContribution(map((a, b) -> map_cell_arrays(f, a, b), local_views(a), local_views(b)))


"""
    inverse_lumped_mass(V, dΩ, D, Mat_ML::PSparseMatrix) -> PVector

`inv_ML` of the velocity correction, `Δa = Δa* - θ inv_ML (Aup Δp)`: the
inverse of the HRZ-lumped velocity mass matrix (see `hrz_lumped_mass`), with
the row layout of `Mat_ML`. The mass matrix does not depend on time, so it is
computed once.
"""
function inverse_lumped_mass(V, dΩ, D::Int, Mat_ML::PSparseMatrix)
    mass = hrz_lumped_mass(V, dΩ, D)
    rows = axes(Mat_ML, 1)
    @assert PartitionedArrays.matching_own_indices(axes(mass, 1), rows) "the lumped mass and ML own different rows"
    inv_ML = pzeros(partition(rows))
    map(own_values(inv_ML), own_values(mass)) do inv_m, m
        @. inv_m = 1 / m
    end
    return inv_ML
end


"""
    inverse_row_sums!(inv_ML::PVector, Mat_ML::PSparseMatrix)

`inv_ML` with `lumping = :rowsum`, the lumping used before HRZ: the inverse
of the row sums of `Mat_ML`, recomputed at every matrix update, exactly as
before. It warns, once per session, if a row sum is not positive. That
happens at the vertices of P2 triangles and tetrahedra, where the solution
blows up, and at some DOFs next to Dirichlet boundaries also with Q1 and Q2
elements (6% of the DOFs of the lid-driven benchmark case). The count is
collective.
"""
function inverse_row_sums!(inv_ML::PVector, Mat_ML::PSparseMatrix)
    map(partition(inv_ML), partition(Mat_ML)) do s, A
        fill!(s, 0.0)
        for (i, a) in zip(rowvals(A), nonzeros(A))
            s[i] += a
        end
    end
    n_bad = sum(map(s -> count(x -> !(x > 0), s), own_values(inv_ML)))
    n_bad == 0 || @warn "row-sum lumping: $n_bad row sums of ML are not positive, so the velocity correction " *
                        "has negative or infinite weights there; lumping = :hrz has none" maxlog = 1
    map(s -> (@. s = 1 / s), partition(inv_ML))
    return inv_ML
end


"""
    initialize_vectors(matrices::SegregatedMatrices, uh0, ph0; reynolds_stress=false) -> SegregatedVectors

Allocate the persistent vectors used by the segregated solver: velocity,
pressure, acceleration, their increments, and the RHS buffers `b1` and `b2`.
With `reynolds_stress`, also `f_vms2`, zero until `update_vms2_vector!`.
"""
function initialize_vectors(matrices::SegregatedMatrices, uh0, ph0; reynolds_stress::Bool=false)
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
        ũ_vector = create_ũ_vector(um),
        f_vms2 = reynolds_stress ? pazeros(Vec_Au) : nothing)
end


"""
    update_vms2_vector!(f_vms2, uh, uh_prev, ph, problem, simcase)

Assemble the second VMS term, `vms2_rhs(uh, uh_prev, ph, problem, simcase)`,
into `f_vms2` in place, as the Dirichlet vectors of the matrices are: the
contributions of the ghost rows are sent to their owners.
"""
function update_vms2_vector!(f_vms2::PVector, uh, uh_prev, ph, problem, simcase)
    (; Utn1, V) = problem
    assembler = SparseMatrixAssembler(Utn1, V)
    assemble_vector!(vms2_rhs(uh, uh_prev, ph, problem, simcase), f_vms2, assembler, V)
    return f_vms2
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

With `lumping = :hrz` (the default), `inv_ML` depends on the mesh only, so it
is computed here, once. With `lumping = :rowsum` it is computed from `ML` at
every matrix update.
"""
function allocate_all_matrices_vectors(u_adv, problem, simcase)
    _, _, Auu, Aup, Apu, App, _, _, rhs = segregated_equations(u_adv, problem, simcase)

    (; Utn1, Ptn1, V, Q, dΩ) = problem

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

    Mat_inv_ML = solver_params(simcase).lumping == :hrz ? inverse_lumped_mass(V, dΩ, space_dim(simcase), Mat_ML) :
                 pzeros(partition(axes(Mat_ML, 1)))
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
contribution vectors in place, then refresh the combined Vec_Au, Vec_Ap.
`inv_ML` is recomputed with `lumping = :rowsum` only: the HRZ-lumped mass
depends on the mesh only.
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
    (; θ, lumping) = solver_params(simcase)
    (; dt) = time_params(simcase)
    @timeit TIMER "ML" begin
        @timeit TIMER "Tuu" update_matrix!(Tuu, Mat_ML, Utn1, V)
        if !add_scaled!(Mat_ML, Mat_Auu, θ * dt)
            ML = segregated_equations(u_adv, problem, simcase)[7]
            update_matrix!(ML, Mat_ML, Utn1, V)
        end
    end

    lumping == :rowsum && @timeit TIMER "lumped ML inverse" inverse_row_sums!(Mat_inv_ML, Mat_ML)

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
