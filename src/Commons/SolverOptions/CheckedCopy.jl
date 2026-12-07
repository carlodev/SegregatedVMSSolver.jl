# Copy of the values of a PSparseMatrix into the PETSc matrix of a solver,
# with the error code of every PETSc call checked.

"""
    copy_to_petsc!(B::PETScMatrix, A::PSparseMatrix) -> B

Overwrite the values of the PETSc matrix `B` with those of `A`. `B` must hold
every entry of the sparsity pattern of `A`: it is the matrix converted from
`A` by `create_PETSc_setup`.

It does what `copy!(B, A)` of GridapPETSc (0.5.3 to 0.5.8) does, one
`MatSetValues` per own row, but GridapPETSc ignores the error code of
`MatSetValues`. When `B` lacks an entry of `A`, for example an entry that was
exactly zero when `B` was created and that PETSc did not store, PETSc refuses
the row: it prints an error on that rank only (and `Main.jl` hides the output
of every rank but 0), the rest of the row keeps its old values, and the solver
goes on with a wrong matrix.

Here a rank stops at the first refused row, and the ranks agree on the
outcome before the collective `MatAssemblyBegin`: if any rank failed, every
rank throws the same error, so that rank 0 prints it and no rank waits
forever in the assembly.
"""
function copy_to_petsc!(B::PETScMatrix, A::PSparseMatrix)
  rows, cols = axes(A)
  failures = map(partition(A), partition(rows), partition(cols)) do a, rows, cols
    csr = convert(GridapPETSc.SparseMatrixCSR{0,PetscScalar,PetscInt}, a)
    rowptr, colval, nzval = csr.rowptr, csr.colval, csr.nzval
    row_gids = local_to_global(rows)
    col_gids = local_to_global(cols)
    row = Vector{PetscInt}(undef, 1)
    columns = Vector{PetscInt}(undef, maximum(i -> rowptr[i+1] - rowptr[i], 1:csr.m; init=0))
    for lid in own_to_local(rows)
      entries = (rowptr[lid]+1):rowptr[lid+1]
      row[1] = PetscInt(row_gids[lid] - 1)
      for (k, e) in enumerate(entries)
        columns[k] = PetscInt(col_gids[colval[e]+1] - 1)
      end
      code = PETSC.MatSetValues(B.mat[], PetscInt(1), row, PetscInt(length(entries)), columns,
                                view(nzval, entries), PETSC.INSERT_VALUES)
      code == 0 || return (code=Int(code), row=Int(row_gids[lid]))
    end
    return (code=0, row=0)
  end
  check_copy_failures(failures)
  @check_error_code PETSC.MatAssemblyBegin(B.mat[], PETSC.MAT_FINAL_ASSEMBLY)
  @check_error_code PETSC.MatAssemblyEnd(B.mat[], PETSC.MAT_FINAL_ASSEMBLY)
  return B
end

# Any other matrix: GridapPETSc's copy, unchecked.
copy_to_petsc!(B::PETScMatrix, A::AbstractMatrix) = copy!(B, A)

# Collective: all the ranks learn whether a part failed, and throw together.
function check_copy_failures(failures)
  nfailed = PartitionedArrays.getany(reduction(+, map(f -> Int(f.code != 0), failures); destination=:all))
  nfailed == 0 && return nothing
  code = PartitionedArrays.getany(reduction(max, map(f -> f.code, failures); destination=:all))
  first_row = PartitionedArrays.getany(reduction(min,
    map(f -> f.code != 0 ? f.row : typemax(Int), failures); destination=:all))
  error("PETSc refused the values of the matrix (MatSetValues error code $code) on $nfailed part(s), " *
        "first at global row $first_row (1-based): the PETSc matrix lacks entries of the sparsity " *
        "pattern of the Julia matrix, such as entries that were exactly zero when it was created.")
end
