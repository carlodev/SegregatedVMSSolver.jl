# Performance and cleanup roadmap (branch `profiling`)

**Goal:**
- Run larger 3D cases on the cluster (about 300 GB of RAM and 80 cores).
- Make the code faster and cleaner.
- **Keep the results unchanged** while doing so.

This file records what we found, what we will change and in which order, and how
each change is checked against stored reference results.

## 1. Where we stand

### Is 10M second-order 3D elements feasible?

No, not with assembled matrices on 300 GB.

The 3D airfoil meshes are extruded hexahedra, so the target is 10M Q2 hexes.

| | Q1 hex | Q2 hex |
|---|---|---|
| nodes per element | ~1 | ~8 |
| nonzeros per velocity row (Gridap stores the full 3×3 coupling between components) | 81 | 192 |
| nonzeros per element, over the 8 matrices | ~1,000 (897 measured on the 3D lid-driven benchmark) | ~19,500 |

At 10M Q2 hexes:
- the 8 matrices hold about 195G nonzeros;
- PETSc's copy of the velocity matrix alone would be about 550 GB;
- each core would hold about 4M unknowns, where PETSc works best with roughly 50–200k.

**The only route to 10M Q2:** a matrix-free velocity operator with a low-memory
preconditioner. Gridap does not provide one, and it is out of scope here.

#### Largest mesh on 300 GB and 80 ranks, from measured costs per cell

Measured in Phase 1 on the laptop (Windows private bytes, 4 ranks):
- Q1 hex: `profile_taylorgreen3d.jl --order 1 --N 32`.
- Q2 hex: `taylorgreen3d` baseline.
- Mesh: `airfoil3d`.

| cost | Q1 hex | Q2 hex |
|---|---|---|
| Julia runtime per rank (packages, compiled code), after warm-up | ~2 GB | ~2 GB |
| serial Gmsh mesh, which every rank kept before Phase 1 | ~770 B × all cells | |
| transient while allocating one velocity matrix (triplets) | ~47 KB/cell | ~530 KB/cell |
| everything kept during the time loop (7 matrices, PETSc copies, GAMG, vectors, FE data) | ~30 KB/cell | ~510 KB/cell |

On a node with 300 GB and 80 ranks:
- each rank has 3.75 GB, of which about 1.75 GB is left after the runtime;
- **before Phase 1:** about 1M Q1 cells (each rank holds the whole mesh, and the three velocity allocations accumulate garbage);
- **after Phase 1:** about 3M Q1 cells, or about 250k Q2 cells. The allocation transient is the limit.

These estimates come from laptop measurements. Check them on the cluster with one run at about 1M cells (`memory.csv` gives the same phases).

**10M Q1 on 300 GB needs Phase 2 to deliver:**
- a pattern builder that does not go through triplets (allocation transient below ~15 KB/cell);
- about 20 KB/cell kept in memory (32-bit indices, PETSc sharing the arrays instead of copying them);
- a runtime of about 1 GB per rank (system image).

It is tight, but possible. My earlier estimate before measuring (10–15M Q1 after Phases 1–2) was optimistic: it counted 16 bytes per nonzero and no runtime. The measured cost is about 28 bytes per nonzero, all included, plus about 2 GB per rank.

### Where the memory goes today (10M Q1, 80 ranks)

1. **Every rank reads the whole mesh.**
   - `GmshDiscreteModel(parts, file)` makes every rank read the full mesh, build its topology and run METIS ([ModelCreation.jl](src/Commons/CreateProblem/ModelCreation.jl)).
   - That is 80 copies of the mesh, and probably the first out-of-memory point.
2. **Matrix allocation goes through triplets.**
   - GridapDistributed first collects one (row, column, value) triplet per cell-matrix entry: about 140 GB, temporarily, for each velocity–velocity matrix.
   - The 8 matrices are allocated one after another.
3. **Stored matrices take about 164 GB.**
   - 8 matrices with 64-bit indices, at 16 bytes per nonzero.
   - `Mat_Tuu` is only used to build `ML = Tuu + θ·dt·Auu`, then keeps 39 GB ([MatrixCreation.jl](src/Commons/MatrixCreation.jl)).
4. **Every matrix update converts to PETSc.**
   - It makes a temporary copy plus a new PETSc matrix while the old one and its GAMG preconditioner are still alive: about 60 GB at the peak.
5. **GMRES stores its Krylov vectors.**
   - Each iteration reached costs one velocity vector: 24 GB per 100 iterations.
6. **Julia's memory manager has no size hint.**
   - Without `--heap-size-hint`, each of the 80 processes sizes its garbage collection against the whole node's memory.

## 2. Rules for every change

Each change is tagged by its expected effect on the results:

| Tag | Meaning | Check level ([benchmark/README.md](benchmark/README.md)) |
|---|---|---|
| **[=]** | results identical bit for bit (on 1 rank; on several ranks, within the run-to-run noise, see below) | `exact` |
| **[≈]** | only round-off differences (for example a different summation order) | `roundoff` |
| **[~]** | the linear solvers iterate differently, but converge to the same solution within their tolerances | `solver` |
| **[!]** | intended change, for example a bug fix; only the affected cases change | explained in the commit |

Workflow:
1. Make one change per commit, with its tag in the commit message.
2. After each change, run `julia --project=. benchmark/check.jl --level <level>`.
   - It runs the reference cases and compares them with the stored baselines: fields, error histories, iteration counts, time and memory.
   - The check must pass at the level of the tag.
   - Also run the test suite.
3. Never regenerate a baseline to make a check pass.
   - Regenerate it only after an accepted [~] or [!] change, and say why in the commit.
   - Keep the timing and memory numbers of the previous baseline in the commit message, so the speed history is not lost.
4. Baselines are tied to the machine, the Julia and PETSc versions and the rank partition.
   - Regenerate them, in a separate commit, when one of these changes.
5. Runs on several ranks are not bitwise reproducible.
   - Measured in Phase 0 by running the same code twice:
     - iteration counts were identical;
     - fields differed by about 1e-12 relative after 250 steps;
     - derived diagnostics (error norms) differed by up to 2e-9.
   - The cause is reduction order in the MPI/PETSc parallel code.
   - 1-rank runs are bitwise reproducible.
   - So `check.jl` runs every case twice, as a short 1-rank variant checked bit for bit and on 4 ranks checked within the noise.
6. `benchmark/` stays out of git (it is in `.gitignore`), and so do the run outputs `Log/`, `PrintSim.txt` and `*.pvd`.
   - The harness, the baselines and the stored results exist only on this machine.
   - Commit messages quote the numbers they need, so the history does not depend on them.

## 3. Phases

Phases 0–2 were committed on 2026-11-26, one commit per item; the hashes are given in each phase.

### Phase 0: benchmark and baselines (done)

Commit: `74ed328` (Profiling module and instrumentation). The harness itself is in `benchmark/`, which is not versioned (rule 6).

- [x] Rewrite `benchmark/` around a shared harness, with one profiling script per reference case. Each case keeps the settings of its example:
  - `profile_taylorgreen2d.jl` (`examples/2D/TaylorGreen2D.jl`): full run, compared with the analytical solution.
  - `profile_taylorgreen3d.jl` (`examples/3D/TaylorGreen3D.jl`): a few steps, records kinetic energy and enstrophy.
  - `profile_liddriven2d.jl` (`examples/2D/LidDriven2D.jl`): full run, at dt = 0.025.
  - `profile_airfoil3d.jl` (`examples/3D/Airfoil3D.jl` settings on `models/sd7003s_3D_simple.msh`): covers the Gmsh reading and the surface export.
- [x] Each run stores:
  - the final velocity and pressure free values, gathered in global DOF order;
  - per-step inner iterations, Krylov iterations and case diagnostics (TGV errors, kinetic energy, enstrophy);
  - the surface export files (airfoil);
  - per-step time and memory, and the memory at the end of each setup phase (`memory.csv`, from `Profiling.record_memory!`);
  - the timer breakdown, and the environment and git state.
- [x] Add `compare.jl` (one run against its baseline) and `check.jl` (runs all reference cases and compares them).
- [x] Generate the baselines in `benchmark/baselines/`: 7 cases, 3 on 1 rank and 4 on 4 ranks.
- [x] Check reproducibility: bitwise on 1 rank, about 1e-12 on 4 ranks (rule 5 above).

**Findings:**
- **The lid-driven example diverged as configured** (with τ₁ = C₁ (1/Δt)², see "Baselines regenerated" below). With dt = 0.1, the inner iterations stopped converging at t ≈ 4 and the velocity became NaN at t = 4.7. The baseline then used dt = 0.025.

**Baselines regenerated on 2026-11-26** ([!], the author's choice of τ₁):
- The Phase 0 baselines were made with `τ₁ = C₁ * (1 / dt_eff)^2` in `tau_m` ([StabilizationOperations.jl](src/Commons/Equations/StabilizationOperations.jl)), i.e. 4/Δt² with the default `Ci[1] = 4`, the form of Bazilevs et al. (2007).
- The solver now uses the committed `τ₁ = C₁ * (2 / dt_eff)^2` (16/Δt²). Only this line differs: with it switched back, the tree reproduces the old baselines bit for bit.
- All seven baselines were regenerated with (2/Δt)², from the Phase 1 code (commit 046ec50 plus the uncommitted diff with SHA-256 `58fa78d9…`). The previous ones are kept in `benchmark/results/baselines_v1_tau1/`.
- **`liddriven2d` now uses the example's settings, dt = 0.1 and 100 steps.**
  - With (2/Δt)², τ_M decreases with Δt, so a smaller time step stabilizes less: dt = 0.025, 0.0125 and 0.01 all diverge (GAMG error at steps 55, 331 and 182).
  - At dt = 0.1 the run is stable to t = 10, but with 11.6 inner iterations per step on average (at most 17), against 3.4 with the old τ₁ at dt = 0.025.
- **The full `GC.gc()` after every step (`petsc_gc_interval = 1`, the default) costs about 0.8 s per step, whatever the problem size.** It is 83–87% of the run time of the 2D cases.
- **The surface export is cheap once compiled:** about 0.02 s per step on the airfoil case. An earlier figure of 2 s per step came from a run without warm-up, so it was compilation.
- **Every rank keeps the full serial mesh for the whole run.** GridapGmsh's local models are `DiscreteModelPortion`s, whose model and grid keep references to the serial model.
  - Measured on `sd7003s_3D_simple.msh` (15,525 cells): 11.5 MiB per rank for the serial model, against 1.9 MiB for a detached local model of a quarter of the mesh.
  - At 10M cells this is about 7.4 GB per rank, **about 590 GB over 80 ranks**: on its own more than the 300 GB available, before any matrix is allocated.
  - Addressed in Phase 1.

### Phase 1: memory [=] (done)

Commits: `34a7ba6` (item 1), `0ec74e1` (items 2–3), `1055c44` (item 4), `f2188ea` (item 5).

**What changed:**

1. **[=] The Gmsh mesh is read once, and the local models are detached** ([ModelCreation.jl](src/Commons/CreateProblem/ModelCreation.jl)).
   - Rank 0 reads and partitions the mesh (same METIS call as GridapGmsh), builds each rank's local model and sends it.
   - The local models are `UnstructuredDiscreteModel`s holding their own nodes, instead of portions of the serial model.
   - A `GC.gc()` frees the serial model.
   - With the debug backend all parts are built in one process.
   - The problem is unchanged in the latest versions (GridapGmsh 0.7.4, GridapDistributed 0.4.17, Gridap 0.20.9): `Geometry.restrict(model, cells)` is still a `DiscreteModelPortion` holding `parent_model`, so upgrading would not fix it.
2. **[=] `Mat_Tuu` is gone.** Tuu is assembled into ML's storage, then `ML .+= θ·dt·Auu` in place: the same element-wise `Tuu + θ·dt·Auu` as before.
3. **[=] One sparsity pattern per pair of spaces** ([MatrixCreation.jl](src/Commons/MatrixCreation.jl)).
   - Only Auu, Aup, Apu and App are built from triplets.
   - ML, Tpu and S are copies of them (`copy(::PSparseMatrix)` copies values, pattern and assembly cache).
   - That is 4 allocations through triplets instead of 8, and the ML form is no longer integrated at allocation.
4. **[=] `GC.gc()` once after the matrices are allocated and filled.**
   - Julia's collector cannot see PETSc's memory, so before this change the allocation garbage was still alive when PETSc built its matrices and GAMG.
   - Rank 0's Julia heap at that point: 1,451 → 431 MiB (TGV3D).
5. **[=] `update_ũ!` computes the extrapolated velocity in place,** with the same operations in the same order, instead of allocating 7 temporary vectors per step ([VectorsOperations.jl](src/Commons/VectorsOperations.jl)).
   - The per-step `deepcopy` in `update_ũ_vector!` was already gone on this branch.
6. **Run settings, measured on the Q1 sizing case (4 ranks):**
   - `--heap-size-hint` only caps the freed heap that Julia retains:
     - 1G: −20% memory, but 2.5× slower per step (garbage collection thrashing);
     - 2G: −3% memory, but 1.4× slower per step.
   - Use it as a safety cap slightly below the per-rank budget (about 3G on a 3.75 GB-per-rank node), not as a reduction.
   - Keep `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, the cluster's MPI, and `printmodel=false`/`printinitial=false` for large runs.
7. **Krylov iterations on the production case:** to measure on the cluster with `profile_airfoil3d.jl --mesh <production mesh> --ranks 80,1,1`, which records them per step.

**Verification:** `check.jl --level exact` passes on all 7 cases.
- The 4 one-rank cases are bitwise identical, including the 13 surface-export files of the airfoil.
- The 4-rank airfoil is bitwise identical too, with its 23 export files.
- TGV2D and TGV3D on 4 ranks are within the run-to-run noise (≤ 2e-12).
- **Sequential test suite** (debug backend, which also covers the new single-process Gmsh path, e.g. `ModelCreationTests` on 2×2 and 2×2×1 parts): 50 pass.
  - The 2 failures and 2 errors are the stale `RestartTests`, which were already failing before this work: `create_search_tree` now returns a tuple, and `restart_uh_field` has a different signature. Fixed in Phase 3, item 2.

**Measured gains:**

Memory is summed over 4 ranks, and the "data" part is the memory above the runtime, measured before setup.

| | before | after |
|---|---|---|
| Q1 hex, 32,768 cells: memory after allocation (data) | 2,163 MiB | 558 MiB (−74%) |
| Q1 hex: peak (data) | 3,456 MiB | 2,888 MiB (−16%) |
| Q1 hex: during the time loop (data) | 1,205 MiB | 952 MiB (−21%) |
| Q1 hex: initialization time | 9.1 s | 4.1 s (−55%) |
| Q2 hex (TGV3D), 4,096 cells: peak during allocation (data) | 4,251 MiB | 2,889 MiB (−32%) |
| Q2 hex: overall peak (data; set by the first PETSc/GAMG setup) | 9,066 MiB | 8,552 MiB (−6%) |
| Q2 hex: during the time loop (data) | 2,438 MiB | 2,054 MiB (−16%) |
| airfoil, 15,525 cells: memory added by the model phase | 163 MiB | 37 MiB |
| airfoil: during the time loop (data) | 811 MiB | 586 MiB (−28%) |
| airfoil: initialization / model setup time | 7.1 s / 0.26 s | 2.3 s / 1.13 s |
| mesh held per rank, extrapolated to 10M cells and 80 ranks | ~590 GB in total | ~5 GB in total |

- The time per step is unchanged within the laptop's noise. The same code varied by up to 25% between runs, and Phase 1 does not change the per-step work.
- The extra `GC.gc()` calls cost about 0.7 s once per run.
- Rank 0 now holds the serial mesh while distributing it: about 7.4 GB at 10M cells, once, on one rank.

**What Phase 1 does not fix (moved to Phase 2):**
- **Allocation transient:** allocating one velocity matrix through triplets still costs about 47 KB per Q1 cell, which is the limit for large meshes.
- **First PETSc setup:** the overall Q2 peak is set by the conversion plus GAMG setup, +4 GB on TGV3D.
- **Runtime:** about 2 GB per rank of Julia runtime.

### Phase 2: matrix storage, PETSc handoff and speed (partly done)

Executed on 2026-11-26 with minimal changes to the code: the small, local [=] items. The structural items (pattern builder, CSR storage, τm at quadrature points) are not done; see "Not done" below.

Commits: `af8710e` (item 1), `ea650fc` (item 2), `5c29169` (item 3), `3a1d256` (item 4), `ac2cf94` (item 5). Two more [=] speedups went in with this phase:
- `569dce4`: the Cartesian stretching map no longer allocates (Gridap evaluates it at every node access);
- `bebf29e`: τm is evaluated through a type-stable function (`Ci` converted to Float64 once, `val_u` without splatting).

**What changed:**

1. **[=] The PETSc matrices are updated in place** ([SolverOptions.jl](src/Commons/SolverOptions.jl), `numerical_setup!`).
   - `copy!(ns.B, A)`, from GridapPETSc, overwrites the values of the existing PETSc matrix, instead of `convert` creating a new one while the old one and its preconditioner are alive.
   - PETSc sees the same matrix with a new state, and `KSPSetUp` rebuilds the preconditioner as before.
2. **[=] Full garbage collection every 100 steps by default** (`petsc_gc_interval = 100`, [Params.jl](src/Commons/ParametersDef/Params.jl)); it was every step.
3. **[=] G, GG and gg are computed once per run** ([StabilizationParameters.jl](src/Commons/Equations/StabilizationParameters.jl), [StabilizationOperations.jl](src/Commons/Equations/StabilizationOperations.jl)).
   - They are stored per cell, and cached in `params[:stab_coeff]` instead of being rebuilt at every matrix update. h, for the scalar formulation, likewise.
4. **[=] Enstrophy and kinetic energy are computed only when requested** in `extra_export` ([ExportUtility.jl](src/Commons/ExportUtility.jl)). Each is an integral over the whole domain at every step.
5. **[=] `print_on_request` runs on rank 0 and broadcasts the answer.**
   - This is one directory listing per step instead of one per rank.
   - Every rank now takes the same decision before the collective VTU output.
6. **Benchmark tooling:**
   - `check.jl --args "..."` passes options to every case.
   - `--gc-interval` is a cost-only option, so a run and a baseline may differ in it. The harness default follows the solver's (100).

**Verification:**
- `check.jl --level exact` passes on all 7 cases against the regenerated baselines:
  - the 1-rank cases are bitwise identical, including the 13 surface-export files of the airfoil;
  - the 4-rank airfoil is bitwise identical, with its 23 export files;
  - TGV2D and TGV3D on 4 ranks are within the run-to-run noise (fields ≤ 7.4e-11, diagnostics ≤ 3.3e-9), with identical iteration counts.
- The same changes also pass `exact` on all 7 cases against the previous baselines, on a copy with τ₁ = C₁ (1/Δt)².
- **Memory with GC every 100 steps:**
  - No growth over 100–250 steps: the last quarter of each run is at the level of the second quarter, and the end-of-run memory is that of the baseline.
  - The transient peak is higher: Julia's heap on rank 0 reaches 600–750 MiB between full collections, against about 160 MiB.
  - The process memory peak, summed over ranks, is +9 to +15% on the 2D cases and ±1% on TGV3D and the airfoil.
  - Where memory is tight, lower `petsc_gc_interval` or use `--heap-size-hint`.
- **Sequential test suite** (debug backend, which also covers `copy!` and `print_on_request` on `DebugArray`): 50 pass. The 2 failures and 2 errors are the stale `RestartTests`, as in Phase 1 (Phase 3, item 2).

**Measured gains** (time per step on the laptop, each check run alone; the baselines are the Phase 1 code with GC at every step):

| case | Phase 1 | Phase 2 | change |
|---|---|---|---|
| liddriven2d (Q2 2D, 1 rank) | 1.044 s | 0.238 s | −77% |
| taylorgreen2d_serial (Q3 2D, 1 rank) | 1.518 s | 0.387 s | −75% |
| taylorgreen2d (Q3 2D, 4 ranks) | 1.068 s | 0.168 s | −84% |
| taylorgreen3d_serial (Q2 3D, 1 rank) | 8.59 s | 5.90 s | −31% (*) |
| taylorgreen3d (Q2 3D, 4 ranks) | 19.07 s | 17.15 s | −10% |
| airfoil3d_serial (Q1 3D, 1 rank) | 9.62 s | 7.51 s | −22% (*) |
| airfoil3d (Q1 3D, 4 ranks) | 3.61 s | 2.57 s | −29% |

(*) The untouched solves were also 24–32% faster in these two runs, so part of the gain is laptop noise.

- **Garbage collection:**
  - Removing the full collection at every step saves 0.85–1.1 s per step, whatever the size.
  - This is most of the gain: 71–85% of the 2D steps, 26% of the airfoil step and 4.5% of TGV3D's.
- **PETSc update:**
  - `copy!` costs about as much as `convert` (it still builds a CSR copy in Julia).
  - The `KSPSetUp` that follows is faster when PETSc keeps the same matrix: TGV3D velocity (GAMG) 55.4 → 47.9 s over 10 updates, TGV3D pressure (ASM) 0.27 → 0.13 s, TGV2D velocity 10.2 → 6.6 s.
  - The memory peak at an update did not change measurably: the GAMG setup dominates it.
- **G, GG, gg:** the matrix assembly time changed by −1% (TGV3D, 4 ranks) to −16% (airfoil, 4 ranks). This cannot be separated from the noise.

**Not done, and why:**
- **Pattern builder without triplets** (item 1 below): it means re-implementing GridapDistributed's `SubAssembledRows` allocation, i.e. the row and column partitions with ghost rows, plus PartitionedArrays' assembly cache, about 200 lines of package internals. It remains the main memory limit for 10M Q1 cells.
- **CSR storage with 32-bit indices:** it changes the matrix type through the assembler, the lumped mass, `add_scaled!` and the order of the SpMV sums ([≈]).
- **τm and τc at the quadrature points:** needs per-point storage in the weak forms.
- **Preallocated ghosted vectors:** at most about 1% (velocity/pressure update is 0.6% of the airfoil step).
- **Merged matrix–vector products** [≈]: at most about 2% (the right-hand sides are 4% of the airfoil step), and the results change at round-off.
- **Runtime per rank and system image:** to measure on the cluster.

**First, the remaining memory limits measured in Phase 1, in order:**
1. **[=] A pattern builder that does not go through triplets.**
   - GridapDistributed's `SubAssembledRows` path builds every matrix from (row, column, value) triplets: 576 per Q1 cell for a velocity matrix, plus copies while converting and while moving ghost rows. That is about 47 KB per Q1 cell (530 KB per Q2 cell), against about 4 KB for the stored matrix.
   - Options:
     - build the pattern once from the cell-to-DOF lists, row by row with sorted unique columns, as Gridap's serial `MinMemory` CSC inserter does;
     - derive the 3-component velocity pattern from the scalar one;
     - allocate in batches of cells.
   - Matrix values stay [=], because the numeric assembly does not change.
2. **Measure the runtime per rank on the cluster,** with PSS from `/proc/<pid>/smaps_rollup` on Linux, then try a PackageCompiler system image.
   - On Windows each rank holds about 1.2 GB of private memory after loading the packages, and about 2 GB after compiling the solver: 100–160 GB on 80 ranks before any data.
3. **Peak at the first PETSc/GAMG setup** (+4 GB on TGV3D Q2).
   - Pass the matrices to PETSc without a temporary copy (below).
   - Collect garbage before `numerical_setup!`.
   - Check whether GAMG's coarse levels can be made cheaper (Phase 4 if that changes the iterates).

**Storage and handoff:**
- **[=] values, [≈] products:** store each rank's matrices in PETSc's row layout, `SparseMatrixCSR{0,PetscScalar,PetscInt}`, with 32-bit indices.
  - Saves 25% per matrix.
  - The PETSc conversion no longer reshuffles the data.
  - The matrix–vector products become [=] if we replicate the current summation order.
- **[=]** Update the PETSc matrices in place with `copy!(::PETScMatrix, ::PSparseMatrix)`, which GridapPETSc already provides.
  - Removes the second copy and the ~250 ms conversion at each update.
  - Adding `-pc_gamg_reuse_interpolation` is a separate [~] option.

**Speed:**
- **[=] The full `GC.gc()` after every step (`petsc_gc_interval = 1`, the default) costs about 0.8–1 s per step, whatever the size,** because it scans the whole Julia heap. The solver already destroys its own PETSc objects at every step.
  - On the airfoil case (4 ranks) it is 36% of the step.
  - With `--gc-interval 100` the results are bitwise identical (fields and export) and there is no memory growth over 10 steps; the time per step went from 2.71 to 2.24 s, on a run where the untouched solves were 30% slower (laptop noise).
  - Check the memory over a few hundred steps, then raise the default or the production setting.
  - This is the largest speed item for small and medium cases (36% of the airfoil, 83–87% of the 2D reference cases). On large meshes its share drops, because its cost does not grow with the mesh.
- **[=]** Compute G, GG and gg once at setup; they depend only on the geometry ([StabilizationParameters.jl](src/Commons/Equations/StabilizationParameters.jl)).
- **[=]** Evaluate τm and τc once per matrix update at the quadrature points. Today τm is recomputed in every integral, about 9 times per update.
- **[=]** Compute enstrophy and kinetic energy only when they are requested ([ExportUtility.jl](src/Commons/ExportUtility.jl), `writesolution`).
- **[=]** `print_on_request`: check for the file on rank 0 only and broadcast, instead of listing the directory on every rank at every step.
- **[=]** Use preallocated ghosted vectors instead of the `change_ghost` allocations in every inner iteration ([SolveProblem.jl](src/Commons/SolveProblem.jl)).
- **[≈]** Merge matrix–vector products in the right-hand sides, for example `-Auu·um + dt·Auu·am → Auu·(dt·am − um)`: 5 products down to 3 per right-hand side.

Verify each item at the level of its tag.

### Phase 3: cleanup (done)

Executed on 2026-11-26, one commit per item. `check.jl --level exact` passes on all 7 cases after items 1–3 (`2ff3c52`) and at the end of the phase (`83dcdb8`). The tests pass: 111 in the sequential suite, without the former `RestartTests` failures, and 59 in `test/UtilsTests`.

1. **[!] Bug fixes, one commit each.**
   - [x] **`update_ũ_vector!` history order** (`09be2b0`).
     - It used to shift the velocity history left and then overwrite the first slot. From the fourth step on the history was (uⁿ, uⁿ⁻³, uⁿ⁻², uⁿ⁻¹) instead of (uⁿ, uⁿ⁻¹, uⁿ⁻², uⁿ⁻³). It now keeps newest-first order.
     - Results differ from `master` whenever the Taylor extrapolation is active (`ntime > Number_Skip_Expansion`, e.g. TGV2D).
     - It was on the branch before Phase 0, so the baselines include it.

   None of the fixes below changes the reference cases.
   - [x] **3D boundary tags of the Cartesian model builder** (`72a26b6`), found while committing Phases 0–2.
     - The 3D branch called `add_tag_from_tags!` on the distributed model, which has no such method (only face labelings do).
     - So 3D cases on a `CartesianMeshParams` mesh stopped with a MethodError. They now use the face labeling, as the 2D branch does.
   - [x] **3D `is_tag` in [AddNewTags.jl](src/Commons/CreateProblem/AddNewTags.jl)** (`2c51842`).
     - It compared x where it should compare y, and |x|, |y|, |z| instead of the signed coordinates.
     - It now does what the 2D version does. No case uses it yet (only the 2D TaylorGreen adds a centre tag).
     - `AddNewTagsTests` now checks, in 2D and 3D, that the tag lands on the right vertex; the old code tagged no vertex in 3D.
   - [x] **Pressure restart** (`2c82f6b`): it looked up 3D points with their first two coordinates, so a restart from a 3D restart file stopped with a `DimensionMismatch`. It now uses the dimension of the restart tree, as the velocity does.
   - [x] **Time-average window** (`d84866f`): it was found by exact float comparison, so a window bound off the time grid stopped the run at its first step. `time_window_steps` finds it with a tolerance; on-grid bounds give the same window as before.
   - [x] **3D friction tangent** (`cdebcba`): `(-n₂, n₁, n₃)` is a tangent only when n₃ = 0. It is now `e_z × n / |e_z × n|`, computed as before when n₃ = 0 (extruded walls, so the airfoil export is bitwise unchanged).
2. **[=] Minor batch:**
   - [x] The debug VTK export of τm and τc is deleted, and the VTU output interval is the parameter `ExportParameters(vtu_interval=100)` (`3558b0d`).
   - [x] Dependencies (`0d78477`): Revise, Pkg and Test are no longer runtime dependencies (Test is the test target); DataInterpolations, UnPack and FileIO are removed; the exact `=` compat pins are caret bounds (the Manifest still pins every version).
   - [x] The stale `RestartTests` are rewritten, with a 3D lookup test (`2c82f6b`).
   - [x] The `.pvd` utility is rewritten as `create_pvd_file` (`7dda921`): it matches the solver's file names instead of assuming alternating entries, writes relative `/` paths, one collection per case.
3. **[=] Typed containers** (`2ff3c52`): `FEProblem` replaces `params::Dict{Symbol,Any}`; `SegregatedMatrices` and `SegregatedVectors` replace the 15- and 10-element tuples; accessors (`time_params(simcase)`, `space_dim`, `fe_order`, ...) with property destructuring replace `@sunpack`.
4. **[=] Split `ExportUtility.jl`** (`89adae8`) into `Export/VTKOutput.jl`, `Export/SurfaceExport*.jl` and `Export/Diagnostics.jl`.
5. **Surface export rewritten** (`80520c6`): `SurfaceExporter`, one HDF5 file per tag (`nodes`, `normals`, `tangents`, `owner`, `time`, `ph[node,t]`, `friction[node,t]`, `uh[c,node,t]`).
   - Nodes from a scalar Lagrangian space on the tagged faces: Q2 edge and face nodes included, global ids and owners from the space, no coordinate comparison.
   - Each node is evaluated on one face of its owner, through a `CellPoint` built once; each field is evaluated once per step.
   - `surface_format=:csv` keeps the former export (the benchmark uses it, against the existing baselines); `surface_dir` sets the folder of both.
   - Validated on the 3D airfoil against the CSV export of the same run: on 1 part, the 762 nodes and all fields bitwise identical; on 4 parts, ph and uh identical, friction and normals identical except at 6 nodes on partition boundaries, where the CSV export took the face of the lowest rank.
6. **Post-processing rewritten** (`13338bf`, [ReadAirfoilResults.jl](src/utils/ReadAirfoilResults.jl)): `SurfaceData` reads the HDF5 file or a former CSV folder; `spanwise_lines` groups the lines in one pass; time averages in one pass; Cp, Cf, CL/CD and separation are plain functions on arrays; `surface_to_csv` converts HDF5 to CSV.
   - **Sides from the normals** (`airfoil_surface`): a node is on the upper side when its outward normal points to the upper side of the chord, `n ⋅ (sin α, cos α) > 0`; nodes whose normal is within ~6° of the chord go to the side of the chord line. The former cubic threshold is `method=:threshold`.
   - **Validation** on the stored CSVs (`test/UtilsTests/Results2D`, `Results3D`): with `method=:threshold`, the same sides and node order, Cp and Cf bitwise identical, CL and CD within 2e-15 (summation order of the trapezoidal rule), the same separation points.
   - With the normals, 6 nodes (2D) and 55 nodes (3D) change side: upper-surface nodes near the trailing edge, with normals pointing up (n_y ≈ 0.92–1.0), that the cubic threshold put on the lower side.
7. **Exact checkpoint and restart** (`768720d`): `ExportParameters(checkpoint_interval, checkpoint_dir)` writes each part's local state (velocity, pressure, velocity history, time averages, SEM eddies and random state) at the step before a matrix update; `InitialParameters(checkpoint=dir)` continues from it. The HDF5 surface files are continued.
   - `CheckpointTests`: TGV2D on 4 parts, 8 steps straight against 3 steps + checkpoint + restart: velocity, pressure and history own values bitwise identical (the ghost entries of the history, never read, may differ).
   - The SEM part (eddies and random state) is not covered by a test.
8. **FFTW in a package extension** (`13338bf`): only `compute_PSD` needs it, and it moves to `ext/SegregatedVMSSolverFFTWExt.jl` (`using FFTW` loads it). ScatteredInterpolation and Trapz are no longer used (nearest neighbours with NearestNeighbors, trapezoidal rule in three lines) and are removed.
9. **[!] Forces on the wall** (after Phase 3, 2026-11-26).
   - **Before:** CL and CD came only from the post-processing, with the trapezoidal rule on the nodal values of each side sorted by x: CL = (∫ Cp_lower dx − ∫ Cp_upper dx)/c, CD = (∫ Cp_upper dy − ∫ Cp_lower dy + LE segment + ∫ Cf dx)/c. It left out the friction lift, the normal viscous stress, the trailing-edge segment (and the leading-edge one in CL), and it ordered the nodes by x, which is not their order along a pitched airfoil near the leading edge.
   - **Solver:** the field `"force"` of `fieldexport` (HDF5 only) integrates at every step F = ∫_Γ (−p n + ν(∇u + ∇uᵀ)·n) dΓ on the faces, with the FE quadrature, as `compute_airfoil_forces` in VMSAdjoint.jl. It writes `force_pressure[c,t]`, `force_viscous[c,t]` and the attributes `span`, `nu`, and logs CL and CD. The integral uses the tagged faces without ghosts. The parts reduce Float64 values only, never a `VectorValue`, which would need a custom MPI op.
   - **Post-processing:** `airfoil_coefficients` and `coefficient_history` take CL, CD and their pressure/viscous parts from these forces (`forces=:integral`, the default when present); `force_history`, `force_coefficients`. Without the force (`:nodes`), `lift_drag` integrates the traction −Cp n + Cf t on the closed polygon through the nodes, with the sides ordered by the chordwise coordinate ξ.
   - **Bug found on the way:** `SurfaceExporter` failed on a part without faces of the tag (an untyped empty comprehension gave `CellPoint` a `Vector{Any}`), i.e. on most parts of a real airfoil run. The test exported the whole boundary of a box, which every part touches.
   - **Validation:** analytic forces on the box (whole boundary and the face y = 0, on 2 of 4 parts), D = 2, 3, Q1, Q2, with `with_debug` and on 4 MPI ranks. On the DU89 2D run: the pressure part of the nodal integral equals the FE integral to all digits (Q1: the pressure is linear on the faces); the tangential viscous force matches the nodal friction to 0.04–0.3%; viscous total = tangential + normal to 1e-15 (the (∂u/∂t)·n term vanishes on the strongly imposed no-slip wall).
     - Averages over the first 48 steps of the Q1 run (Re = 1000, dt = 0.01, t ≤ 0.47):

       | | FE integral | nodal, corrected | former |
       |---|---|---|---|
       | CL | 0.30819 | 0.30770 (−0.16%) | 0.30275 (−1.77%) |
       | CD | 0.32131 | 0.31783 (−1.08%) | 0.31835 (−0.92%) |

       The CD gap of both nodal formulas is mostly the normal viscous stress 2ν ∂u_n/∂n = 2ν div u, which the nodal friction cannot hold. On this start-up, |div u| on the wall is 29% of |∂u_t/∂n|.
     - Q2 (3 steps): the pressure drag of the nodal integral is within 0.02% of the FE integral (the former formula: 0.2%).
   - **Seen in the force log:** the 2D example setup (DU89, BL restart, θ = 0.5, dt = 0.01) has an odd–even oscillation of the wall shear: the viscous CD flips between about +60 and −60 at every step (±230 on Q2), still at t = 0.47. Investigated, see below.
10. **[!] Odd–even wall shear and the inflow ramp** (investigated 2026-11-26, not fixed). 2D DU89, Re = 1000, dt = 0.01, Q1, 4 MPI ranks.
    - **Mechanism:** θ = 0.5 (Crank–Nicolson, the scheme's value) does not damp stiff modes. The first cells on the wall are h ≈ 2.5e-6 c thick (a mesh for high Re), so ν dt/h² ≈ 1.6e6 and the wall-normal diffusion mode is multiplied by −0.9999994 per step. Any excitation of it flips sign at every step and does not decay. A diagnostic run at θ = 0.55 (not a fix: 0.55 is VMSAdjoint's coupled solver) damped it by 0.82 per step, the predicted −(1−θ)/θ.
    - **Excitation at the start:** the impulsive start from `BL_DU89_2D_A1_M.csv` (a quadratic profile for Re = 500k, without pressure) is far from the discrete near-wall balance, so the mode starts at ±60 in viscous CD. Smooth part: 0.13–0.5, as expected.
    - **Ramp from rest** (u0 = 0, `t_endramp`): the wall mode is gone if the ramp reaches the solver smoothly. With the matrices and vectors updated at every step (`matrix_freq_update=1`), the odd–even part of the viscous CD is 1e-5 to 4e-4 after the ramp.
    - **Bug found, stale Dirichlet data:** `Vec_Auu`, `Vec_Aup`, `Vec_Apu` and `Vec_App` (the Dirichlet contributions) are assembled with `U(t)` only at the matrix updates (`update_all_matrices_vectors!`). Between updates the momentum and continuity right-hand sides use inflow values up to `matrix_freq_update − 1` steps old.
      - With the default `matrix_freq_update=10`, the ramp reaches the solver as a staircase: CD_p jumps to +3.4 and −1.5 at every update, against the smooth 0.22 acceleration force.
      - After the ramp it leaves an undamped wall mode of ±0.019 in viscous CD (18% of the mean).
      - The SEM inflow is affected the same way: its fluctuations change the solution only every `matrix_freq_update` steps.
    - **Proposed fix:** refresh the four Dirichlet vectors at every step with `U(tₙ₊₁)` and the frozen advection velocity, keeping the matrices on `matrix_freq_update`, assembled on the cells next to Dirichlet faces. Optionally, a smooth ramp, e.g. (1 − cos(πt/T))/2, so the acceleration force does not jump at `t_endramp`: available since 2026-11-30 as `TimeParameters(ramp_type=:sin)`; the ramp now also starts at `t0` instead of t = 0.

### Phase 4: not scheduled yet

- **[~] Linear solvers:**
  - Benchmark the velocity preconditioner on the production mesh at 80 ranks (`benchmark/solver_options.jl`).
  - The ILU-based options (block Jacobi or ASM with ILU(0)) use about one matrix of memory.
  - At 4 ranks, ASM was 4× faster than GAMG.
- **Newer PETSc:**
  - PETSc_jll 3.15.2 has no HYPRE, so `petsc_options_airfoil()` cannot work with it.
  - On the cluster, link the cluster's own PETSc through `JULIA_PETSC_LIBRARY`.
  - GridapPETSc 0.5.7 and 0.5.8 can be upgraded on their own, since they still support Gridap 0.18.
- **GridapDistributed 0.4.17: not now.**
  - **It forces a big jump:** it needs Gridap ≥ 0.20.8 (two breaking releases past 0.18.12), GridapGmsh 0.7.4 and GridapPETSc ≥ 0.5.7.
  - **Nothing this solver would use:** versions 0.4.8–0.4.17 bring polytopal meshes, patch assembly, Nedelec/RT and block-matrix fixes, redistribution and autodiff tags.
  - **Risks:**
    - private APIs used by the legacy CSV surface export (`_prepare_fdata`, `_prepare_pdata`); the HDF5 export uses public ones;
    - GridapPETSc internals (`_NREFS`, `gridap_petsc_gc`, fields of the numerical setup);
    - a new default quadrature on triangles and tetrahedra since Gridap 0.19.7. It does not affect the quad and hex meshes.
  - **When:** after Phase 3, as one isolated commit that passes `check.jl --level exact`.
