\page newtontheory Newton solvers: sparse Jacobian, MUMPS and Newton-Krylov
# Newton solvers: sparse Jacobian, MUMPS and Newton-Krylov

Implementation reference for the linear algebra of the Kadath Newton-Raphson iteration as used by every FUKA
solver: how each step is assembled and solved, why it is done that way, every option and environment variable,
the output, the error handling, the tests and measured costs. Each design decision cites the work it follows.
Decisions for which our literature search found no precedent are marked **Not found in prior work** and are
collected in [section 15](#15-decisions-not-found-in-prior-work). Sister document (grid layout and adaptive
refinement, which calls these solvers and reads their memory record):
[refinement_theory.md](../FUKA_Solvers/utilities/refinement_theory.md).

Notation: `n` unknowns (spectral coefficients, shape coefficients of variable domains and number unknowns),
`F(u)` the residual vector (`System_of_eqs::sec_member`), `J = dF/du` the Jacobian, `nnz` its non-zero entries,
`P` MPI ranks. "Rank 0" is the MPI host of MUMPS. MUMPS parameters (`ICNTL`, `CNTL`, `INFO`, `INFOG`) are numbered
as in the MUMPS 5.9.2 user guide [MUMPS-UG]; section numbers "UG §x" refer to it.

Contents

1. [Where the code is](#1-where-the-code-is)
2. [The Newton iteration](#2-the-newton-iteration)
3. [Jacobian assembly](#3-jacobian-assembly)
4. [Backends and their selection](#4-backends-and-their-selection)
5. [Dense ScaLAPACK solve](#5-dense-scalapack-solve)
6. [Sparse direct solve with MUMPS](#6-sparse-direct-solve-with-mumps)
7. [Newton-Krylov](#7-newton-krylov)
8. [Environment variables and build options](#8-environment-variables-and-build-options)
9. [Output of a Newton step](#9-output-of-a-newton-step)
10. [Identical residuals on every rank (FFTW planning)](#10-identical-residuals-on-every-rank-fftw-planning)
11. [Error handling](#11-error-handling)
12. [Tests](#12-tests)
13. [Measured memory and time](#13-measured-memory-and-time)
14. [How other initial-data codes solve their linear systems](#14-how-other-initial-data-codes-solve-their-linear-systems)
15. [Decisions not found in prior work](#15-decisions-not-found-in-prior-work)
16. [Limitations](#16-limitations)
17. [Bibliography](#17-bibliography)

## 1. Where the code is

| File | Content |
|---|---|
| `src_par/do_newton.cpp` | `System_of_eqs::do_newton` (parallel), `check_rank_consistency`, the backends `newton_update_scalapack`, `newton_update_mumps`, `newton_update_krylov`, the dispatcher `newton_update`, the per-step memory report, and `do_newton_seq` (dense `Matrice` LU, no MPI). The build copies it over `src/System_of_eqs/do_newton.cpp` (`Cmake/KadathLibrary.cmake`); edit only the `src_par` file. The sequential library (`src_seq/`, `PAR_VERSION=OFF`) was removed in 3.0.0; an exporter-only library (`KADATH_EXPORTER_ONLY`) has no Newton solver. |
| `include/Linear_solvers/newton_linear_solve.hpp` | Public API: `Newton_backend`, `Insufficient_memory`, `newton_update*`, `Newton_krylov_stats`, `Mumps_memory` / `last_mumps_memory()`, `DIVERGENCE_GROWTH`, `newton_diverges`; the environment variables (Doxygen `newton_env`). |
| `include/Linear_solvers/mumps_solver.hpp`, `src/Linear_solvers/mumps_solver.cpp` | `Mumps_solver` (RAII wrapper of `DMUMPS_STRUC_C`), `Mumps_options`, `Mumps_stats`, the wrapper's column permutation, the memory decisions, `pattern_blocks`, `mumps_retry_ladder`. Compiled only with `KADATH_USE_MUMPS`. |
| `include/Linear_solvers/weighted_matching.hpp` | `max_product_matching` (maximum-product bipartite matching with warm start). |
| `include/Linear_solvers/gmres.hpp` | Unrestarted right-preconditioned GMRES. |
| `include/Linear_solvers/sparse_triplets.hpp` | `Sparse_triplets` (COO), `append_column`, `local_row_column_max`, `drop_negligible`, `block_cyclic_columns`, `scalapack_block_size`. |
| `include/system_of_eqs.hpp`, `src/System_of_eqs/solver.cpp`, `src/System_of_eqs/system_of_eqs.cpp`, `src/Ope_eq/ope_eq.cpp` | `do_col_J`, `do_JX`, `Jacobian_shortcuts`, `condition_groups`, `condition_domains`, `unknown_domains`, `get_instance_id`. |
| `include/base_fftw.hpp` | FFTW plans (`FFTW_ESTIMATE`, null-plan check). |
| `Cmake/KadathDependencies.cmake` | Detection of MUMPS and its orderings (`MUMPS`, `MUMPS_ROOT`, ...). |
| `codes/tests/newton_sparse/` | Tests (section 12). |

## 2. The Newton iteration

Kadath discretizes the system by a multi-domain spectral method and solves it with Newton-Raphson
[Grandclément 2010, arXiv:0909.1228, Sec. 5.1]:

    J(u_k) X_k = F(u_k),      u_{k+1} = u_k - X_k      (arXiv:0909.1228 eq. (20) and the text after it; J as in eq. (19))

`System_of_eqs::do_newton(precision, error, solver)` performs one step:

1. `vars_to_terms()`, `second = sec_member()` (the residual `F`), `abs_errs = check_equations()` (max residual per
   equation).
2. `check_rank_consistency(abs_errs, precision)` (section 10). Every rank holds the whole space and system and
   evaluates the residual itself; a NaN/Inf residual throws `std::runtime_error` on every rank, a difference between
   ranks above round-off stops the run.
3. `error = max(abs_errs)`, reduced with `MPI_MAX` over all ranks, so every rank takes the same convergence decision.
   Rank 0 prints `Error init = <error>, Eq: <equation> Dom: <d> Boundary: <b>` for the largest residual.
4. If `error < precision` the step returns `true` (converged).
5. Otherwise `X = linear_solvers::newton_update(*this, second, solver)` (sections 4-7) returns the full update on
   every rank; `xx_to_vars_variable_domains` and `xx_to_vars` apply `u <- u - X` to the shape of the variable
   domains, the fields and the number unknowns.

The step uses the residual as Kadath defines it (`J X = F`, then subtract), so all solvers below solve `J x = F`.

**Divergence test.** Before the sparse backends solve, `newton_update` compares `max|F|` (rank 0's residual,
broadcast) with the largest finite `max|F|` of the same system so far (systems are told apart by
`System_of_eqs::get_instance_id()`, because successive stages can reuse one address):

    diverging  <=>  max|F| is not finite,  or  max|F| > DIVERGENCE_GROWTH * max_{earlier iterates} max|F|,
    DIVERGENCE_GROWTH = 1e6                                                  (derived, see below)

Derivation: a Newton iterate that recovers grows the residual by a few times at most; a growth by `1e6` over every
earlier iterate of the same system (its initial residual, or the one after a parameter change) only happens when
the iteration has left the basin of convergence. The linear solver cannot repair this, and the MUMPS fallbacks
(section 6.7) need more memory, up to out-of-core factors. On a diverging iterate the sparse solvers therefore try
only the configured options (`Mumps_options::retry = false`) and stop with a message that names the iteration, not
the linear solver, as the cause. The threshold is a design choice of this implementation; the check is a pure
function (`newton_diverges`) and is tested in `test_newton_kadath`.

The dense path keeps the legacy behaviour (no divergence test). `do_newton_with_linesearch` (Numerical Recipes line
search, ScaLAPACK through `compute_p`) and `GAUSS_NEWTON` (normal equations) are unchanged and always dense; no
FUKA solver uses them.

## 3. Jacobian assembly

### 3.1 Columns by automatic differentiation

Kadath computes `J` with dual numbers: every quantity carries its variation, and applying the system to
`<u, du>` gives `<F(u), J du>` [arXiv:0909.1228 Sec. 5.2]:

    dF(u, du) = J(u) du                                               (arXiv:0909.1228 eq. (24))

`do_col_J(j)` sets `du = e_j` and returns column `j`; `do_JX(v)` returns `J v` for any `v` (the operator of
Newton-Krylov, section 7). Columns are independent, so Kadath distributes them over ranks
[arXiv:0909.1228 Sec. 5.3].

### 3.2 Distribution and sparse storage

- **Columns.** The sparse backends assign column `j` to rank `j mod P` (`block_cyclic_columns(n, 1, rank, P)`).
  Unknowns are ordered domain by domain, so a round-robin assignment gives every rank the same share of every
  domain and evens out the different per-domain costs of `do_col_J`. (The dense path keeps ScaLAPACK's block-cyclic
  columns, section 5.)
- **Triplets.** `append_column` keeps the non-zero entries of each column as 1-based COO triplets
  (`Sparse_triplets`), the input format of MUMPS (UG §5.4.2). Exact zeros are the structural zeros `do_col_J` leaves
  for equations outside the perturbed domains.
- **Round-off drop.** Many computed entries are round-off (sums of spectral terms that cancel). After the row
  maxima are reduced over the ranks (a column is never split), `drop_negligible` removes

      |J_ij| <= tau * max_k |J_ik|   and   |J_ij| <= tau * max_k |J_kj|              (derived, see below)

  with `tau = JACOBIAN_NOISE = 1e-14` for the exact sparse steps and `tau = 1e-13` for a Newton-Krylov preconditioner
  (section 7.4). The dense path keeps all entries. Derivation: an entry that is below `tau` relative to both the
  largest entry of its row (its equation) and of its column (its unknown) changes neither `J x` in that equation nor
  the influence of that unknown by more than `tau` relative to the dominant terms; it only adds fill-in. Tolerances
  `1e-16 ... 1e-13` left the Newton history (to 6 digits) and the solution (`.info` within 1e-13) unchanged on a BH
  test case; the CI cases were then rerun with 1e-14. The log prints the number and share of dropped entries.

### 3.3 Shortcuts of the assembly

Assembly, not factorization, is the main cost of most runs (section 13). `System_of_eqs::Jacobian_shortcuts`
(all on by default; each gives the same Jacobian, bitwise or to round-off where stated) avoids work that a column
cannot change:

| Switch | Effect |
|---|---|
| `skip_clean_domains` | `do_col_J` recomputes the definitions and the metric only in the domains touched by the current or the previous column (not with global definitions). |
| `prune_zero_derivatives` | Operator subtrees whose derivative is zero in the column are not recomputed; their values are cached per operator (`Ope_eq::action`) until the fields change. |
| `prune_linear` | A node linear in its arguments with a non-zero derivative (derivatives, `+`, `-`, products with one varying factor, quotients with a constant denominator, and `Ope_import` of the import-matched binary spaces) takes its value from the cache and acts on the derivatives only. Same results to round-off. |
| `jx_shortcuts` | `do_JX` uses the same shortcuts outside the variable domains, with the values recorded by `sec_member`. |
| `fast_column_setup` | `do_col_J` gives a derivative only to the term holding the column's coefficient. |

In variable (adapted) domains the collocation points move with the shape unknowns, so `do_JX` adds the
`update_term_eq` contribution of the moving points to every term and constant there, as `do_col_J` does through
`update_terms_from_variable_domains`; `test_newton_kadath` checks `do_JX(e_j) == do_col_J(j)` including variable
domains.

## 4. Backends and their selection

`linear_solvers::newton_update(syst, second, solver)` dispatches every Newton step:

| `KADATH_LINSOLVE` | Backend (`Newton_backend`) | Per step |
|---|---|---|
| `krylov` (default when built with MUMPS) | `KRYLOV`: GMRES on the matrix-free `J v` (`do_JX`), right-preconditioned by MUMPS factors of an earlier Jacobian (section 7) | `J` assembled and factored only when a new preconditioner is needed |
| `mumps` | `MUMPS`: exact sparse Newton step (section 6) | `J` assembled and factored every step |
| `scalapack` (default without MUMPS) | `SCALAPACK`: dense LU (section 5) | dense `J` assembled and factored every step |

- `KADATH_LINSOLVE` is read on rank 0 at every Newton step and broadcast, so all ranks agree. A value not available
  in the build throws `std::invalid_argument` on every rank.
- `GAUSS_NEWTON` steps always use ScaLAPACK.
- The three backends solve the same Newton equation and give the same solution to the requested
  `solver_precision`; they are alternatives for a run, not stages of one.
- `newton_update` prints the backend line before the solve and the memory report after it (section 9).

## 5. Dense ScaLAPACK solve

`newton_update_scalapack` is the original Kadath solver [arXiv:0909.1228 Sec. 5.3; ScaLAPACK]:

1. A `1 x P` BLACS grid; each rank computes its block-cyclic columns with `do_col_J`. Block size
   `scalapack_block_size(m, P)`: 256, halved while `P * bsize > m`; rank 0 warns below 64.
2. `pdgemr2d_` redistributes the matrix to a near-square 2-D grid (`split_2d`).
3. `pdgesv_` (LU with partial pivoting); for `GAUSS_NEWTON`, `pdgemv_`/`pdgemm_` form `J^T F`, `J^T J` first.
4. `MPI_Allgatherv` returns the full solution to every rank.

A non-zero `info` prints `Jacobian is singular! Stopping.` and aborts. Memory grows as `n^2`: about 40 `n^2` bytes
in total were measured (section 13), independent of the rank count, and `O(n^3)` work. Without MUMPS this is the
only backend; its assembly still profits from the shortcuts of section 3.3.

## 6. Sparse direct solve with MUMPS

MUMPS is a distributed multifrontal direct solver with dynamic scheduling [Amestoy et al. 2001; Amestoy et al.
2006]. FUKA calls its C interface directly. (PETSc's direct LU would call MUMPS as well, but its row-owned AIJ
format does not match Kadath's column-wise assembly and would cost a copy of the matrix.)

`sparse_newton_step` (in `do_newton.cpp`) assembles the triplets (section 3.2), builds the options, and runs the
retry ladder (6.7) on the same assembled matrix; `Mumps_solver::solve(n, local, x)` does one complete attempt:
column permutation (6.2), analysis (6.3), memory decision (6.4), factorization and solve (`JOB=5`), residual check
(6.5). `newton_update_mumps` uses the result as the Newton update.

### 6.1 MUMPS settings

| Parameter | Value | Reason |
|---|---|---|
| `SYM`, `PAR` | 0 (unsymmetric), 1 (host works) | Kadath Jacobians are unsymmetric (matching rows). |
| `ICNTL(5)`, `ICNTL(18)` | `ICNTL(5)`: 0 (assembled); `ICNTL(18)`: 3 (distributed, default) or 0 (centralized) | UG §5.4.2. Distributed input avoids gathering `J` on rank 0 (6.2). |
| `ICNTL(6)` | 7 (centralized only); 1 in the structural retry | UG §6.1: `ICNTL(6)` is treated as 0 for distributed input, hence the wrapper's permutation (6.2). |
| `ICNTL(7)` | 5 (METIS), 2 (AMF) after `INFOG(1) = -51` | Sequential ordering [Karypis & Kumar 1998]; AMF has no 2^31 graph limit (UG §8, error -51). |
| `ICNTL(28)`, `ICNTL(29)` | 1 (sequential analysis); parallel analysis (`ICNTL(28)=2`, PT-Scotch) exists as `Mumps_options::parallel_analysis` but is off | Parallel analysis failed above 2^31 graph entries with MUMPS 5.8.1 and 5.9.2 (`test_ordering_large`), and ParMETIS 4.0.3 can abort with SIGFPE on FUKA Jacobians. When enabled, it is used only for `n >= 20000` (`parallel_analysis_min_n`) and graphs below 2^31 entries. |
| `ICNTL(8)` | 0 for centralized input, 77 for distributed input | Centralized input with matching-based scaling (`ICNTL(6)=5/7` with `ICNTL(8)=77`) returned solutions with residuals 1e-2 ... 1 while reporting success on FUKA Jacobians (5 replayed matrices x 9 option sets); without scaling they solved to round-off at the same fill-in. Distributed input has no MUMPS matching and is more accurate with 77. With analysis by blocks MUMPS applies no scaling (UG §6.1, `ICNTL(8)`). |
| `ICNTL(15)` | 1 with `BLKPTR` (analysis by blocks, default with distributed input) | UG §5.7; section 6.3. |
| `CNTL(1)` | 0.1 | Relative pivoting threshold (UG §6.2; default 0.01 for unsymmetric matrices). On the `test_mumps_wrapper` matrix 0.01 left a relative residual of 2e-11 from pivot growth, 0.1 gave 6e-16. |
| `ICNTL(10)` | 3 in `solve`, 0 in `solve_factored` | Up to 3 steps of iterative refinement with a stopping criterion (UG §5.8): a safeguard for Jacobians with many delayed pivots. `JOB=3` with old factors (preconditioner) does no refinement. |
| `ICNTL(14)`, `ICNTL(23)` | `ICNTL(14)`: 30 %, set before the analysis, doubled per workspace retry; `ICNTL(23)`: explicit per-rank budget | Section 6.4. `ICNTL(23)` is sized from the estimates of the analysis, which are valid only if `ICNTL(14)` does not change after it (UG §6.1, `ICNTL(23)`); `ICNTL(14)` is therefore set before `JOB=1`. |
| `ICNTL(22)` | 0 or 1 (out-of-core), decided per solve | Section 6.4. |
| `ICNTL(16)` | 1 | One OpenMP thread per MPI rank (run with `OMP_NUM_THREADS=1`). |
| `ICNTL(20)`, `ICNTL(21)` | 0, 0 | Dense right-hand side and solution centralized on rank 0, then broadcast. |
| `OOC_TMPDIR`, `OOC_PREFIX` | `KADATH_MUMPS_OOC_DIR`, else `$TMPDIR`, else `/tmp`; `kadath_mumps` | UG §6.1 `ICNTL(22)`. |

Block low-rank factors (`ICNTL(35)`) [Amestoy et al. 2015; Amestoy et al. 2019] are not used: on the BBH res 11
and BHNS README second-run Jacobians they left rank 0's peak unchanged or higher (BBH 11.8 GB, against 10.7 GB
without them in the same test series) and made the runs slower (BBH 14:23 vs 12:01, BHNS 29:28 vs 24:14), section
13.6.

### 6.2 Distributed input and the wrapper's column permutation

Kadath Jacobians have zero or small diagonal entries (matching rows, integral rows, number unknowns). With
centralized input MUMPS computes a column permutation that puts large entries on the diagonal (maximum-product
matching, `ICNTL(6)=5/7`, after [Duff & Koster 2001], as in HSL_MC64 job 5). That needs the whole matrix on rank 0.
With distributed input MUMPS computes no permutation (UG §6.1), and without one Kadath Jacobians need much larger
factors and many delayed pivots. FUKA therefore computes the permutation itself from a sample of large entries
(`matching_permutation` in `mumps_solver.cpp`, `max_product_matching` in `weighted_matching.hpp`):

1. **Sample.** Each rank keeps, of each of its columns, the 16 largest `|J_ij|` and the 16 largest
   `|J_ij| / max_k |J_ik|` (relative to the row maximum, so rows with small entries are represented)
   (`matching_entries = 16`). With a hint (step 5) the entry each column was matched to before joins the sample.
   Rank 0 gathers the sample (chunked `MPI_Send`, so counts above `INT_MAX` work).
2. **Matching on the sample.** Cost of an entry and objective:

       c_ij = log( max_k |J_kj| ) - log |J_ij|  >= 0,
       minimize  sum_j c_{sigma(j), j}  <=>  maximize  prod_j |J_{sigma(j), j}| / max_k |J_kj|     (derived, see below)

   Derivation: the logarithm turns the product into a sum; the constant `log max_k |J_kj|` per column makes every
   cost non-negative without changing the optimal assignment; this is the maximum-product transversal of
   [Duff & Koster 2001] (the objective of HSL_MC64 job 5). The assignment problem is solved by successive shortest
   augmenting paths (Dijkstra with row and column potentials, reduced costs `c_ij - u_i - v_j >= 0`), after a greedy
   start that matches each column to its largest entry when that row is free (a cheap initial matching on zero-cost
   entries).
   `colmax` comes from the full matrix (all ranks), so the costs are those of the full matrix restricted to the
   sample.
3. **Growth.** If the sample holds no perfect matching, rank 0 broadcasts the columns its failed searches reached
   (only their unsampled entries can complete the matching; rows reached by a failed search are closed for later
   searches, which keeps many failed searches linear in cost). Those columns send their 4 next-largest entries
   (`matching_growth = 4`), doubled every round, for at most 16 rounds. Without growth (`matching_growth = 0`,
   reachable only from code and tests; `do_newton` sets 4) they send all their entries, for at most 8 rounds and 25 %
   of the matrix (this cap is not applied below 1e7 entries).
4. **Warm start.** Each round restarts from the previous round's matching and potentials. New entries with negative
   reduced cost unmatch their row and lower its potential, so the result is the same optimum (on the sample) as a
   cold start (`test_weighted_matching`).
5. **Hint.** `do_newton` keeps the last permutation and the instance id of its system (`Permutation_hint`). The next
   factorization of the same system with the same `n` passes it as `Mumps_options::matching_hint`; its matched
   entries that are still non-zero join the first sample, so a slowly changing Jacobian usually has a perfect matching
   in the first round. The first factorization at a new resolution has no hint (the unknowns changed).
6. **Apply.** Rank 0 broadcasts the permutation; every rank renumbers its local columns (`J Q`), MUMPS factors the
   permuted matrix, the solution is permuted back and the caller's triplets are restored on every exit path.
7. **Failure.** If no perfect matching is found, `solve` returns `NO_MATCHING` and the ladder (6.7) goes on; with
   blocks its next attempt repeats the matching without blocks, then the centralized attempt gathers the matrix for
   MUMPS's own permutation. A failed round prints the unmatched rows and columns of the three worst domains
   (`System_of_eqs::condition_domains`, `unknown_domains`).

Effect (section 13.3): rank 0 gathers 8-27 % of the entries of the large Jacobians instead of 100 %; rank 0's peak
fell by 34-39 % on the large cases and the runs became faster. `KADATH_MUMPS_INPUT=centralized` restores the gather
and MUMPS's own permutation.

> **Not found in prior work (N2), as a combination.** The column permutation of distributed MUMPS input is computed on
> the host from a distributed per-column sample of large entries (absolute and row-relative), grown only for the
> columns that failed augmenting searches reach, by a warm-started Hungarian solve that is optimal on the sample (the
> unsampled entries are not priced, so for the full matrix it is approximate), and seeded across Newton
> refactorizations with the previous permutation. The parts have precedents: core methods solve the assignment
> problem on a sparse subset of arcs and extend it with warm-started shortest augmenting paths [Derigs & Metz 1986;
> Volgenant 1996]; SuperLU_DIST reuses an earlier row permutation for matrices with similar values
> (`SamePattern_SameRowPerm`) [Li & Demmel 2003]; the Hungarian algorithm has been warm-started for changing costs
> [Mills-Tettey et al. 2007]; suboptimal matchings serve pivoting well [Hogg & Scott 2015]. We did not find these
> combined for distributed input to a direct solver. Other closest work: MC64 [Duff & Koster 2001] (whole matrix on one
> process), HWPM [Azad et al. 2020] (distributed, approximate, no reuse across matrices), DSFM [Tunnell et al. 2026]
> (shared memory, progressively exposed subgraphs by dual slack, approximate, no warm start). See section 15.

### 6.3 Analysis by blocks

MUMPS's analysis (ordering and symbolic factorization) runs sequentially on rank 0 on the graph of `A + A^T`
(`ICNTL(28)=1`). Without blocks this was the largest memory of the run: rank 0 held the pattern, the graph and the
64-bit METIS workspace, many times what any other rank needed (BBH second run 8.7 GB vs at most 1.3 GB, 80 ranks).
MUMPS can analyse a compressed graph whose nodes are blocks of variables (`ICNTL(15)`, `NBLK`, `BLKPTR`; UG §5.7:
"This can significantly decrease the time and memory consumption for the analysis phase"), the user-supplied form of
graph compression by indistinguishable nodes [Ashcraft 1995].

FUKA takes the blocks from the structure of the system, not from the assembled pattern:

- `System_of_eqs::condition_groups()` gives the group of every row: one group per component of every equation in
  one domain (its rows are the coefficients of one residual component), one per integral equation.
- After the column permutation, variable `i` of MUMPS is row `i` together with the unknown matched to it. A block is a
  run of consecutive rows of one group, cut into pieces of at most `max_block = 8` rows
  (`KADATH_MUMPS_BLOCKS=equations:8`, default); `equations:0` takes whole runs. Rank 0 passes `BLKPTR` (blocks of
  consecutive variables, `BLKVAR` identity).
- The rows of one block need not have identical patterns. MUMPS then orders the union pattern of each block, which
  can add fill-in but never changes the solution (the numerical factorization uses the true entries).
- Alternative `pattern`: blocks of consecutive variables whose rows and columns have identical patterns
  (`pattern_blocks`: 64-bit hashes of the row and column sets, one reduction of `2n` values). On real FUKA Jacobians
  these blocks had only 1.1-1.3 variables each, so they hardly compress the graph.
- Blocks are used only with distributed input. MUMPS applies no scaling with blocks (UG §6.1, `ICNTL(8)`), so the
  first retry of a failed attempt is the same input without blocks (6.7).

The cap of 8 rows is a measured trade-off (sweep of the block size on a stage of the BBH second run, 80 ranks, MUMPS
5.9.2): blocks of 8 rows gave 4.80e8 factor entries (no blocks: 4.78e8), 16 rows 5.9e8, 32 rows 7.7e8, whole runs
1.6e9; with 8 rows rank 0's peak fell from 8.8 to 1.8 GB and the analysis from 36 to 0.36 s. A two-step variant (the
block analysis only for the pivot order, then a second analysis of the true pattern with that order) did not reduce
the fill of large blocks (the fill comes from the order) and was removed. Results for all CI cases: section 13.4.

> **Not found in prior work (N1).** Blocks for MUMPS's analysis by blocks taken from the structure of the PDE system
> (rows of one residual component in one domain, at most 8 rows), which need not have identical patterns, used to cut
> the host's analysis memory of a multi-domain spectral Jacobian. Merging non-identical rows or columns and accepting
> the extra fill is not new in itself: relaxed supernodes [Ashcraft & Grimes 1989] do so after the ordering, and the
> MUMPS guide (UG §5.7) allows blocks that add fill. We did not find blocks taken from the equation structure and
> passed to the ordering itself, nor a block cap set from the measured fill. Other closest work: the block format of
> MUMPS itself (UG §5.7: any user-supplied blocks, ordered as given; the guide only remarks that blocks which add
> fill-in can degrade the ordering, and gives no construction or sizing rule), compressed graphs of indistinguishable
> nodes [Ashcraft 1995] and exact graph reductions before nested dissection [Ost et al. 2021]; Celephais [Kuan 2026,
> Sec. III A-B] derives the field-domain structure a priori for the assembly and splits by parity, but orders each
> parity sector (or the full matrix) with METIS. See section 15.

### 6.4 Memory decisions: workspace, out-of-core, refusal

After the analysis (`JOB=1`) every decision uses global or reduced values, so all ranks decide alike:

- **Free memory.** `MemAvailable` of `/proc/meminfo`, divided by the ranks of the node (`MPI_COMM_TYPE_SHARED`),
  minimum over the nodes (`node_memory_share_mb`). Measured while Kadath's own data is resident, so it is what MUMPS
  can still use. Unknown (no `MemAvailable`): the factors are assumed to fit and the log says so once.
- **In core or out of core.** Per node, the sum of every rank's own estimate (`INFO(15)` in core, `INFO(17)` out of
  core; UG §5.12) is compared with 80 % of the node's free memory; the node with the largest need/usable ratio
  decides (`tightest_node`). With `KADATH_MUMPS_OOC=auto` (default): in core if it fits; else out of core
  (`ICNTL(22)=1`, UG §6.1) if that fits, with the log line `MUMPS: OUT-OF-CORE: insufficient memory ...`; else the
  solve returns `INSUFFICIENT_MEMORY`. `off`: in core or `INSUFFICIENT_MEMORY`. `on`: always out of core.
- **Workspace budget.** `ICNTL(23)`, the same on every rank:

      budget = max( e, min( 1.25 e + 64 MB, 0.8 * share ) ),   e = INFOG(16) (in core) or INFOG(26) (out of core)
                                                                                    (derived, see below)

  Derivation: UG §6.1 gives `INFOG(16)` / `INFOG(26)` (largest per-rank estimate) as the lower bound of `ICNTL(23)`
  (UG's bound assumes `ICNTL(14)` unchanged since the analysis, which holds for the first factorization: the 30 % are
  set before the analysis; a workspace retry doubles `ICNTL(14)` together with the budget). A rank with a tiny own
  estimate can receive delayed pivots during factorization; a percentage relaxation (`ICNTL(14)`) of a tiny estimate
  stays too small (`INFOG(1) = -9` on a binary Jacobian at any `ICNTL(14)`), a budget from the largest estimate does
  not. The 25 % + 64 MB margin is capped at 80 % of the free memory per rank, never below the estimate. A workspace
  error (`INFOG(1)` = -8, -9, -17, -19, -20) doubles `ICNTL(14)` and the budget (up to 80 % of the free memory per
  rank), at most 3 times; with `auto`, a workspace error at the cap switches once to out of core with a fresh set of
  retries.
- **Record.** Each analysis with a known free memory updates `last_mumps_memory()` (`need_mb`, `usable_mb`, `count`)
  with the need that decides `INSUFFICIENT_MEMORY` (out of core when allowed). The adaptive refinement predicts the
  memory of its next pass from it (see the sister document).

Out-of-core lowers the factorization memory of every rank to the active fronts; it does not lower rank 0's analysis
memory, and every solve (each GMRES iteration) reads the factors back. On nodes whose `/tmp` is held in memory, set
`KADATH_MUMPS_OOC_DIR` to a parallel file system.

### 6.5 Accuracy: residual check

Every solution of `solve` is checked with the entries as given (every rank multiplies its own, one `MPI_Allreduce`):

    max_i |(A x - b)_i| / max_i |b_i|  <=  residual_tolerance = 1e-10       (design choice of this implementation)

A worse solution is rejected with `INACCURATE_SOLUTION` (-1000), and the factors are not kept. This catches
factorizations that report success but are wrong (the scaling case of 6.1). For Newton-Krylov preconditioners the
tolerance is relaxed to `PRECONDITIONER_RESIDUAL = 1e-6` (section 7.4), because GMRES with the true `J v` finishes
the step.

### 6.6 Solve with kept factors

`solve_factored(b)` runs `JOB=3` with the factors of the last successful `solve` (no residual check, no iterative
refinement, permutation applied), the preconditioner application of Newton-Krylov. The kept instance lives in a
function-local static; it is released in a delete callback of an `MPI_COMM_SELF` attribute, which `MPI_Finalize` runs
first while MPI still works (`JOB=-2` communicates). The destructor skips `JOB=-2` after `MPI_Finalize`.

### 6.7 Retry ladder

`mumps_retry_ladder(base)` lists the configurations a Newton step tries in order on the same assembled matrix:

1. the configured options;
2. distributed input without analysis by blocks (if blocks were used);
3. centralized input (MUMPS's own permutation `ICNTL(6)=7`), if the base was distributed;
4. centralized input with the structural permutation `ICNTL(6)=1`;
5. distributed input without permutation (no gather; large fill-in).

Retries use full analysis, the mode-dependent scaling and the automatic budget. Special cases: `GRAPH_TOO_LARGE`
(`INFOG(1) = -51`, a 32-bit ordering refusing a graph above `2^31 - 1` entries; UG §8) repeats the same attempt with
AMF and keeps AMF for the later attempts; `INSUFFICIENT_MEMORY` ends the ladder (the later attempts need at least as
much memory); on a diverging iterate (section 2) only step 1 is tried. If every attempt fails the step throws
(section 11). Each failed attempt prints its status, residual, delayed and off-diagonal pivots and estimated factor
entries.

### 6.8 MUMPS version and build requirements

- MUMPS 5.x with the double-precision C interface (`dmumps_c.h`, `libdmumps`, `libmumps_common`, optional `libpord`),
  built with the MPI and ScaLAPACK/MKL that FUKA uses. Tested with 5.8.1 and 5.9.2; the analysis by blocks was
  measured with 5.9.2 (the feature exists since MUMPS 5.5.0, UG §2.8).
- METIS and ParMETIS (and optionally Scotch/PT-Scotch) with 64-bit indices: MUMPS orders the graph of `A + A^T`, and
  32-bit orderings stop with `INFOG(1) = -51` above `2^31 - 1` graph entries (about 1.5e9 Jacobian non-zeros). MUMPS
  itself keeps 32-bit default integers. `test_ordering_int64` checks the widths MUMPS reports. Cost of 64-bit METIS:
  rank 0 needs about 7.5 bytes more per graph entry in the analysis (10 -> 25 GB on the 2.0e9-entry graph of a binary
  larger than the CI cases), and the ordering takes about 35 % longer.
- With MUMPS the build uses MKL's `gnu_thread` layer (a threaded MUMPS pulls it in; MKL allows one threading layer per
  process); run with `OMP_NUM_THREADS=1`. Installation: `installation.md`.

## 7. Newton-Krylov

### 7.1 Method

Newton-Krylov solves each Newton equation inexactly with a Krylov method [Knoll & Keyes 2004]. FUKA follows the
MUMPS-preconditioned Newton-Krylov of Celephais, a Kadath-based initial-data code [Kuan 2026, Sec. III C]: at a
refresh step `k_f` the sparse Jacobian `J_{k_f}` is assembled and factored by MUMPS; between refreshes GMRES
[Saad & Schultz 1986] solves the right-preconditioned system with the current Jacobian applied matrix-free:

    dx_k = M_{k_f}^{-1} y_k,      J_k M_{k_f}^{-1} y_k = F_k                     (arXiv:2608.07653v2 eq. (47))

`J_k v` is `do_JX(v)` at the current state, so every Newton step solves the current Newton equation; the stored
factors only change the Krylov convergence rate. Keeping a "stale" Jacobian in the preconditioner while applying the
current one is the MFNK approach [Knoll & Keyes 2004, Sec. 3.1, 5.1].

FUKA adds a row scaling (7.2), a preconditioner from a thinned Jacobian with an exact first step (7.4), explicit
refresh rules (7.3) and the system/resolution bookkeeping of a multi-stage solver.

### 7.2 Row scaling

Kadath rows differ by orders of magnitude (e.g. integral conditions and field equations scale with different powers
of the mass). GMRES and the forcing term would only see the largest rows, so GMRES solves the row-scaled system

    (D J_k) dx = D F_k,     D = diag(1 / max_j |J_{k_f, ij}|),     M^{-1} = J_{k_f}^{-1} D^{-1}
    =>  operator  D J_k J_{k_f}^{-1} D^{-1},   identity at J_k = J_{k_f}                 (derived, see below)

Derivation: left-multiplying the Newton equation by the non-singular diagonal `D` leaves its solution `dx`
unchanged; with right preconditioner `J_{k_f}^{-1} D^{-1}` the preconditioned operator is a similarity transform of
`J_k J_{k_f}^{-1}`, so the preconditioner quality is unchanged while residual norms and the forcing term are measured
with every equation weighted alike. `D` is taken from the row maxima of the Jacobian factored at the refresh (rows
without entries keep 1). One factor per equation (all its rows) was not enough: an equation's largest entries come
from a few rows and the others are again ignored. Without the row scaling GMRES diverged after the BH stage of a BHNS
with a 140 Msun black hole and a 1.4 Msun star.

### 7.3 Forcing term and refresh rules

GMRES stops when the scaled residual satisfies the inexact-Newton condition [Dembo, Eisenstat & Steihaug 1982,
eq. (1.3)]

    || D F_k - D J_k dx ||_2 <= eta_k || D F_k ||_2,      at most m = 48 iterations     (arXiv:2608.07653v2 eq. (48))

with the Eisenstat-Walker forcing term, choice 2 [Eisenstat & Walker 1996, eq. (2.6)] and its safeguard
[ibid., Sec. 2.1], bounded as in Celephais [Kuan 2026, Sec. III C]:

    eta_k = gamma ( ||D F_k|| / ||D F_{k-1}|| )^alpha,                           (Eisenstat & Walker 1996 eq. (2.6))
    eta_k <- max(eta_k, gamma eta_{k-1}^alpha)  if  gamma eta_{k-1}^alpha > 0.1, (Eisenstat & Walker 1996 Sec. 2.1)
    eta_k <- min(ETA_MAX, max(ETA_MIN, eta_k)),   gamma = 0.9, alpha = 2,  ETA_MIN = 1e-8, ETA_MAX = 1e-3
                                              (arXiv:2608.07653v2 Sec. III C, text after eq. (48))

`gamma = 0.9`, `alpha = 2` is one of the parameter pairs of the Eisenstat-Walker experiments; the safeguard is skipped
after a refresh (no previous GMRES forcing term). A step refreshes the preconditioner (assembles and factors `J`,
an "exact sparse Newton step") when, in this order:

| Reason (logged) | Condition |
|---|---|
| `no preconditioner` | no kept factors |
| `new resolution` | `n` changed |
| `new system` | `System_of_eqs::get_instance_id()` changed (a new stage or system) |
| `residual grew` | `||D F_k|| > ||D F_{k-1}||` |
| `GMRES missed the forcing term` | GMRES did not reach `eta_k` within 48 iterations, or a preconditioner solve failed |

A failed GMRES attempt leaves the fields untouched (they change only after `newton_update` returns), so the refresh
solves the same step. GMRES is unrestarted; a miss leads to a refresh instead of a restart (Celephais likewise runs
GMRES without restart before the cap and refreshes the factors periodically or when the residual grows sharply
[Kuan 2026, Sec. III C]). On the CI cases a stage needed 1-2 factorizations (section 13.1).

### 7.4 Preconditioner from a thinned Jacobian

At a refresh the Jacobian is factored without the entries below `PRECONDITIONER_DROP = 1e-13` of both their row and
column maxima (section 3.2), and MUMPS's residual check is relaxed to `1e-6`. This drops 40-80 % of the entries in the
early stages of a BHNS run and 4-6 % in the largest, final-stage Jacobians. The factors then belong to a slightly
perturbed matrix, so the refresh step itself is finished by GMRES with the true `J v` to `EXACT_STEP_TOLERANCE =
1e-10` (typically 1-2 iterations). If that fails, the step is refactored without dropping (`1e-14`, residual check
`1e-10`), whose factors become the preconditioner. Approximations are allowed only in the preconditioner; they change
the iteration count, not the converged Newton step. Larger drop tolerances were measured and rejected. On a Jacobian
with 1.6e9 non-zeros, of a binary larger than the CI cases, `1e-8` dropped 31 % of the entries and lowered rank 0 by 9
%, but the thinned pattern ordered worse (factors +11 %, other ranks' peak +39 %, fullest node 151 -> 157 GB); `1e-10`
grew the factors by 50 % and needed out-of-core; `1e-6` stalled GMRES (2.6 times the wall time).

### 7.5 GMRES implementation

`gmres()` (`gmres.hpp`) is GMRES with right preconditioning [Saad 2003, Alg. 9.5] with modified Gram-Schmidt and
Givens rotations, initial guess 0, residual estimated by the Arnoldi recursion, stop at the tolerance or at a lucky
breakdown. It holds `m + 1 = 49` vectors of `n` doubles. GMRES runs redundantly on every rank: `do_JX` is computed by
every rank on its full copy of the system and rank 0's result is broadcast (`MPI_Bcast` after every `J v`, every
preconditioner solve and the final `x`), so all ranks continue with identical data. One `J v` costs about one
residual evaluation; it is not distributed.

### 7.6 State and counters

`Krylov_state` keeps the MUMPS instance with the factors, the system id and `n` it belongs to, `||D F_{k-1}||`,
`eta_{k-1}`, `D`, and `Newton_krylov_stats` (`krylov_steps`, `krylov_iterations`, `refactorizations`,
`gmres_failures`; `newton_krylov_stats()`, `reset_newton_krylov()`). A failed refresh clears the state before
throwing.

## 8. Environment variables and build options

The `KADATH_*` settings are read from the environment on rank 0 and broadcast. `KADATH_LINSOLVE` is read at every
Newton step, the others at the first sparse step of the process (a failed read throws and is retried at the next
step). An unknown value of a setting with a fixed list of values throws `std::invalid_argument` on every rank; the
directory `KADATH_MUMPS_OOC_DIR` is not checked.

| Variable | Values (default first) | Meaning |
|---|---|---|
| `KADATH_LINSOLVE` | `krylov` (with MUMPS) / `scalapack` (without), `mumps` | backend (section 4) |
| `KADATH_MUMPS_INPUT` | `distributed`, `centralized` | input mode (6.2); `centralized` gathers `J` on rank 0 and lets MUMPS compute the permutation |
| `KADATH_MUMPS_OOC` | `auto`, `off`, `on` (nothing else) | out-of-core factors (6.4) |
| `KADATH_MUMPS_OOC_DIR` | `$TMPDIR`, else `/tmp` | directory of the out-of-core files |
| `KADATH_MUMPS_BLOCKS` | `equations:8`, `equations` (= `equations:8`), `equations:<k>` (`k` a non-negative integer, `0` = whole runs), `pattern`, `off` (these two take no `:<k>`) | analysis by blocks (6.3); distributed input only |
| `OMP_NUM_THREADS` | set to 1 | one thread per rank (`ICNTL(16)=1`) |
| `TMPDIR` | | default out-of-core directory |

Fixed constants (not settable at run time): `JACOBIAN_NOISE = 1e-14`, `PRECONDITIONER_DROP = 1e-13`,
`PRECONDITIONER_RESIDUAL = 1e-6`, `EXACT_STEP_TOLERANCE = 1e-10`, `GMRES_MAX_ITERATIONS = 48`, `ETA_MIN = 1e-8`,
`ETA_MAX = 1e-3`, `DIVERGENCE_GROWTH = 1e6`, `residual_tolerance = 1e-10`, `pivot_threshold = 0.1`,
`matching_entries = 16`, `matching_growth = 4`, `mem_relax_percent = 30`, `max_mem_retries = 3`,
`parallel_analysis = false`, `RANK_TOLERANCE = 1e-6` (section 10). `Mumps_options` exposes the MUMPS ones to code
and tests.

Build (CMake, `Cmake/KadathDependencies.cmake`; details in `installation.md`):

| Option / variable | Default | Meaning |
|---|---|---|
| `MUMPS` | `ON` | use MUMPS when `MUMPS_ROOT` points to an installation; defines `KADATH_USE_MUMPS`; otherwise the dense solver only (`MUMPS: MUMPS_ROOT not set, ...`) |
| `MUMPS_ROOT`, `METIS_ROOT`, `PARMETIS_ROOT`, `SCOTCH_ROOT` | environment | MUMPS and the orderings linked after it (needed for a static MUMPS) |
| `KADATH_FORTRAN_RUNTIME` | Fortran compiler's implicit libraries | runtime of a static MUMPS (`FC` selects the compiler) |
| `KADATH_MKL_THREADING` | `gnu_thread` with MUMPS, `sequential` otherwise | MKL threading layer |
| `KADATH_EXPORTER_ONLY` | `OFF` | `ON` builds a library without Newton solver (no MPI, ScaLAPACK, MUMPS) |

The solvers reuse the library's recorded choices, so `MUMPS_ROOT` matters only when building the library.

## 9. Output of a Newton step

Rank 0 prints, per step (values elided):

```
Error init = <max|F|>, Eq: <equation> Dom: <d> Boundary: <b>
Newton linear solver: Newton-Krylov (GMRES + MUMPS preconditioner)      | MUMPS (sparse) | ScaLAPACK (dense)
Newton-Krylov: GMRES <it> iterations, relative residual <r> <= forcing term <eta>, <t> seconds
  -- or, on a refresh --
Newton-Krylov: exact sparse Newton step, new preconditioner (<reason>)
Assemble sparse Jacobian: <avg> / <min> / <max> seconds (avg/min/max)
Preconditioner: dropped <k> of <nnz> entries (<pct> %) at relative tolerance 1e-13
MUMPS ---- sparse direct solve: <n> unknowns, <P> ranks
  matching    hint: <h> of <n> entries of the last factorization present
  matching    round <r>: <pct> % of the entries, perfect | <c> columns in failed searches (<t> s)
              unmatched <c> columns / <r> rows, most in d<i> (<c> / <r>), ...
  matrix      <nnz> entries (<pct> % of dense), analysed in <b> blocks of <n/b> unknowns
  factors     <e> entries[, OUT-OF-CORE (factors on disk)], <d> delayed pivots
  memory      <MB> MB on the largest rank, <MB> MB in all; analysis need <MB> of <MB> MB usable on the fullest node
  accuracy    relative residual <r>
  time        <t> s: gather <t>, matching <t>, blocks <t>, analysis <t>, factor + solve <t>
Newton-Krylov: exact step finished by GMRES, <it> iterations, relative residual <r>, <t> seconds
Memory high-water mark (VmHWM): max <MB> MB per rank, rank 0 <MB> MB, other ranks max <MB> / mean <MB> MB,
  max <GB> GB per node, total <GB> GB
Distributing solution: <t> seconds
```

Other lines when they apply: `Jacobian: dropped ... at relative tolerance 1e-14` (exact MUMPS steps), the GMRES-miss
and dropped-preconditioner fallback lines of section 7, the retry-ladder lines `attempt <i> (<name>) failed: <status>;
residual = ...` and `retrying with <name>`, `MUMPS: workspace too small ...`, the divergence line of section 2 and the
rank round-off line of section 10.

The VmHWM line (from `/proc/self/status`, reduced per node with `MPI_COMM_TYPE_SHARED`) is the quantity to size a run
by; rank 0 is reported apart because it runs the sequential analysis. The dense backend prints
`DOF / rank = ...`, `Load and redistrib Jacobian: ...` and `Inverting the matrix: ...` instead of the sparse lines.
At the first sparse step, settings given in the environment are echoed (`MUMPS input: centralized ...`,
`MUMPS: out-of-core ...`, `MUMPS analysis by blocks: ...`).

## 10. Identical residuals on every rank (FFTW planning)

Every rank evaluates the residual on its own copy of the system, and the update comes from rank 0. If the ranks'
residuals differed, they could leave the Newton loop at different iterations and deadlock in the next collective.

- **Check.** `check_rank_consistency` reduces each equation's residual with `MPI_MIN`/`MPI_MAX`. A difference above
  `RANK_TOLERANCE = 1e-6` relative to `max(|lo|, |hi|, precision)` stops the run (`MPI_Abort`) with the differing
  equations, the ranks holding the largest values and the unknowns that differ (sum of `|coefficients|` per field and
  domain, number unknowns); smaller differences are reported as round-off and the convergence decision uses the
  largest residual of all ranks (section 2). A NaN/Inf residual throws instead and names likely causes (initial data;
  `fftw_*` symbols from MKL instead of libfftw3).
- **FFTW.** Kadath plans its transforms with `FFTW_ESTIMATE` (`include/base_fftw.hpp`). `FFTW_MEASURE` "find[s] an
  optimized plan by actually computing several FFTs and measuring their execution time" [FFTW manual, Planner Flags],
  so processes can choose different plans; at 25 and 29 angular points the residuals then differed between ranks by up
  to 7e-11, and the exact-equality check of that time stopped a healthy solve. `FFTW_ESTIMATE` uses "a simple
  heuristic" [ibid.] instead of timings; the plan then depends only on the transform and the SIMD support FFTW
  detects, so ranks on nodes of one CPU type compute identical transforms. CI wall times were unchanged (section
  13.7). A plan that comes back `NULL` (the `fftw_*` symbols of MKL's FFTW3 wrappers lack these r2r kinds) throws with
  a message.

## 11. Error handling

| Condition | Behaviour |
|---|---|
| Unknown environment value | `std::invalid_argument` on every rank |
| NaN/Inf residual | `std::runtime_error` on every rank (`check_rank_consistency`) |
| Residual differs between ranks beyond round-off | report, `MPI_Abort(…, 3)` |
| Diverging iterate (section 2) | message; no MUMPS fallbacks; stop if the configured attempt fails |
| Factors fit neither in core nor out of core (or `KADATH_MUMPS_OOC=off` and not in core) | `Insufficient_memory` (derives from `std::runtime_error`) on every rank; a caller with a smaller alternative (the adaptive refinement) catches it |
| Every configuration of the retry ladder failed | rank 0 prints the last status (`mumps_error_message`) and suggests `KADATH_LINSOLVE=scalapack`; `std::runtime_error` on every rank |
| MUMPS `INFOG(1)` = -6 / -10 (singular) after every configuration of the ladder | `Jacobian is singular! Stopping. (...)` with `mumps` and `krylov` alike, then `std::runtime_error` on every rank as above |
| Dense `pdgesv_` failure; number of equations different from the number of unknowns | message and abort |

MUMPS error codes are translated by `mumps_error_message` (-5/-13 allocation, -6 structurally singular,
-8/-9/-17/-19/-20 workspace, -10 numerically singular, -51 graph too large for 32-bit orderings; FUKA's own -1000
`INACCURATE_SOLUTION`, -1001 `NO_MATCHING`, -1002 `INSUFFICIENT_MEMORY`). Diagnostics are printed before throwing.

## 12. Tests

`codes/tests/newton_sparse` (README there; each executable returns 0, 1 on failure, 77 without MUMPS):

| Test | Ranks | Checks |
|---|---|---|
| `test_sparse_triplets` | 1 | block size rule, block-cyclic ownership vs ScaLAPACK `numroc`/`indxl2g`, column to COO, row/column maxima, `drop_negligible` |
| `test_gmres` | 1 | right-preconditioned GMRES: true residual meets the tolerance, one iteration with the exact preconditioner, few with a stale one, iteration cap, zero right-hand side |
| `test_weighted_matching` | 1 | maximum-product matching optimal against brute force (`n <= 8`), permuted diagonally dominant matrix, structurally singular patterns and the reported columns, warm start optimal like a cold start, `n = 2000` |
| `test_ordering_int64` | 1 | MUMPS sees 64-bit METIS/ParMETIS (and Scotch) indices |
| `test_mumps_wrapper` | 1, 2, 4 | `Mumps_solver` on a block-sparse matrix with bordering rows/columns and a zero diagonal: residual, error, identical solution on all ranks, instance reuse, both input modes, wrapper matching (candidates, growth, hint: perfect in the first round for a perturbed matrix; stale or wrong-sized hint harmless), ParMETIS, AMF, independence of the column distribution, residual-check rejection, analysis by blocks and the ladder dropping them first, out-of-core on demand and the insufficient-memory stop, singular matrices |
| `test_newton_kadath` | 1, 4 | nonlinear Kadath system with a number unknown and an integral row (analytic `P = log(1 + a/r)`, `lam = 1/2`): `do_col_J` determinism, `do_JX(e_j) == do_col_J(j)` incl. adapted and homothetic variable domains, shortcuts vs full evaluation (incl. `add_eq_val_mode` / `add_eq_mode` rows), one Newton update MUMPS vs ScaLAPACK, full solves with MUMPS, ScaLAPACK and Newton-Krylov against each other and the analytic solution, the divergence criterion, the row groups |
| `test_ordering_large` | 40, separately | analysis of a graph with 2.6e9 > 2^31 entries with sequential METIS; parallel orderings pass below 2^31 and fail above it |
| `test_rank0_memory` | 8-32, separately | rank 0's peak vs the other ranks on a synthetic FUKA-shaped Jacobian, with and without blocks |

The suite passed (all tests, 1/2/4 ranks) with the builds used for the CI reruns of section 13. On the synthetic
Jacobian of `test_rank0_memory` (1.2e5 unknowns, 4.65e8 entries) rank 0 peaked at 7.2 GB without blocks, 2.5 times the
other ranks, and at 3.0 GB with 118 pattern blocks. During the solve its memory grew by 14.4 and 4.8 bytes per entry.
The analysis took 12 s and 0.8 s, and the factors were identical. Solver-level validation: the FUKA CI cases
(`.hpc_ci_runs`), with every `.info` value compared to the reference within `|new - ref| <= 1e-8 |ref| + 1e-10`.

## 13. Measured memory and time

All runs on 192 GB, 40-core nodes. Times are wall time of the whole run (h:mm:ss or m:ss), memory is VmHWM. Cases
are the FUKA CI cases (first and second runs of each solver) and the README example runs; "res" is the final
resolution.

### 13.1 Backends on the CI cases

ScaLAPACK column: FUKA v2.4.5 reference (first runs), or this solver's dense backend (BH and NS_DIFFROT second
runs). Krylov/MUMPS: centralized input, before analysis by blocks (later improvements: 13.3, 13.4, 13.5).

| Case | n (largest stage) | ScaLAPACK | `krylov` | `mumps` |
|---|---|---|---|---|
| BH first run (res 9) | 10,471 | 1:52 on 200 ranks | 1:22 on 40, 14 GB | 0:39 on 40 |
| BH second run (res 11, chi 0.85) | 20,249 | 2:02 on 200, 66 GB | 3:04 on 40, 17 GB | 3:20 on 40 |
| NS first run (res 9) | 6,492 | 0:56 on 200 | 0:13 on 40, 7 GB | 0:19 on 40 |
| NS_DIFFROT second run (res 13) | 49,107 | 17:31 on 200, 167 GB | 4:52 on 40, 35 GB | |
| NS_isotropic second run | 3,670 | 4:09 on 20 | 0:20 on 20, 4 GB | |
| BBH first run | 33,878 | 22:14 on 400 | 6:10 on 80, 25 GB / node | 10:23 on 80 |
| BNS first run | 48,027 | 53:57 on 400 | 8:37 on 80, 28 GB / node | |
| BHNS first run | 55,653 | 38:15 on 400 | 8:36 on 80, 30 GB / node | 17:17 on 80 |

`krylov` assembles and factors 1-2 times per stage, `mumps` every step; for the binaries `krylov` was 1.6-2.0 times
faster, hence the default. Solutions agreed with the references within 6e-9 (solved parameters, radii, spins,
masses), quantities fixed only by weak conditions (centre of mass) at the 1e-8 stopping tolerance.

### 13.2 Peak memory at the same rank count (centralized input)

| Case | n | ranks | ScaLAPACK | MUMPS | Newton-Krylov |
|---|---|---|---|---|---|
| BH res 9 | 10,471 | 40 | 10.8 GB | 7.1 GB | 7.0 GB |
| BH res 11 | 20,249 | 40 | 23.9 GB | 9.8 GB | 9.1 GB |
| BH res 13 | 34,815 | 40 | 59.9 GB | 14.5 GB | 14.0 GB |
| BBH res 9 | 33,878 | 80 | 85 GB (res 7 run with the res 9 n) | 50 GB | 38 GB |
| BBH res 9, 2 / 4 outer shells | 39,332 / 44,786 | 80 | | 54 / 61 GB | 44 / 48 GB |
| BBH res 11 | 64,634 | 80 | | 83 GB | 72 GB |

Each rank holds the whole space and system (0.2-0.5 GB per rank, the same for every backend); ScaLAPACK adds about
40 `n^2` bytes in total, the sparse solvers their factors (0.1-0.7 GB per rank on these cases) plus rank 0's analysis.
Stress cases (Krylov vs MUMPS, 80 ranks unless noted): BBH res 11 8:31 / 69 GB vs 14:49 / 82 GB; BNS 1.2 + 1.6 Msun
11:14 / 53 GB vs 21:20 / 69 GB; BH res 13 (40 ranks) 2:46 / 16 GB vs 4:03 / 19 GB; BBH q = 0.5 5:44 / 45 GB vs
9:26 / 53 GB vs ScaLAPACK 7:10 on 200 ranks / 141 GB.

### 13.3 Distributed input with the wrapper's permutation

| Case | non-zeros | ranks | wall centralized -> distributed | rank 0 peak |
|---|---|---|---|---|
| BBH res 11 | | 80 | 12:01 -> 10:57 | 10.5 -> 6.5 GB (-38 %) |
| BHNS README second run (res 11) | 3.1e8 | 80 | 24:14 -> 22:08 | 18.2 -> 11.2 GB (-38 %) |
| binary larger than the CI cases | 1.6e9 | 80 | 1:11 h -> 0:59 h | 81 -> 54 GB (-34 %) |

Same solutions within the Newton tolerance; the other ranks needed 1-1.3 GB. Growth 4 gathered 8-10 % of the BBH
res 11 entries in 6 rounds (88 % with full growth of the stuck columns) and took 51 s instead of 366 s. Matching hint
(second runs, 80 ranks): BNS 37:41 -> 33:55 (matching 501 -> 238 s, rounds 123 -> 57), BBH 15:53 -> 15:18, BHNS
unchanged (each of its large systems is factored once).

### 13.4 Analysis by blocks (`equations:8`, MUMPS 5.9.2)

| Case (CI second run) | ranks | wall before -> after | rank 0 peak before -> after | worst difference |
|---|---|---|---|---|
| BH | 40 | 3:04 -> 3:07 | 0.7 -> 0.6 GB (-21 %) | 9.2e-14 |
| NS | 40 | 4:28 -> 3:51 | 1.9 -> 0.9 GB (-54 %) | 1.8e-10 |
| NS_DIFFROT | 40 | 4:52 -> 4:38 | 3.9 -> 1.3 GB (-66 %) | 1.2e-10 |
| NS_isotropic | 20 | 0:20 -> 0:29 | 0.3 -> 0.2 GB (-22 %) | 3.1e-10 |
| BBH | 80 | 15:18 -> 14:03 | 8.7 -> 1.8 GB (-79 %) | 2.3e-10 |
| BNS | 80 | 33:55 -> 31:15 | 10.7 -> 3.0 GB (-71 %) | 1.7e-9 |
| BHNS | 80 | 22:18 -> 20:39 | 11.4 -> 1.9 GB (-83 %) | 2.2e-10 |

The other ranks needed 0.2-1.3 GB, so rank 0 is no longer far above them. Block size vs fill: section 6.3.

### 13.5 Assembly shortcuts for import matching

`Ope_import` in the linear and argument-only operator sets (CI second runs, 80 ranks, assembly summed over steps on
the slowest rank): BBH 229 -> 140 s, BNS 826 -> 471 s, BHNS 351 -> 207 s; wall BBH 14:14 -> 12:45, BNS 31:35 -> 25:04,
BHNS 20:21 -> 17:41; same Jacobian columns. At 1.6e9 non-zeros assembly took 1350 s per Jacobian against 420 s to
factor it.

### 13.6 Options measured and not adopted

| Option | Case | Result |
|---|---|---|
| Block low-rank factors (`ICNTL(35)`, 1e-8) | BBH res 11, BHNS README second run (80 ranks) | rank 0 11.8 vs 10.7 GB and 18.7 vs 18.7 GB; wall 14:23 vs 12:01 and 29:28 vs 24:14 |
| Out-of-core to lower rank 0 | same | rank 0 unchanged (10.7, 18.6 GB); BHNS factor + solve 26 -> 69 s |
| Preconditioner drop `1e-8`, `1e-10`, `1e-6` | 1.6e9 non-zeros | section 7.4 |
| Two-step analysis by blocks | BBH second run | fill of large blocks unchanged; removed |
| Pattern blocks | BBH, BHNS | 1.1-1.3 variables per block; rank 0 8.7 -> 8.1 GB (BBH), +1 % (BHNS) |
| Parallel analysis (PT-Scotch / ParMETIS) | `test_ordering_large` | fails above 2^31 graph entries (MUMPS 5.8.1, 5.9.2); ParMETIS 4.0.3 SIGFPE on FUKA graphs |

### 13.7 FFTW_ESTIMATE

CI reruns with `FFTW_ESTIMATE` vs `FFTW_MEASURE` (same build otherwise): every `.info` within tolerance (worst ratio
to tolerance 0.37, NS); wall BH 3:07/3:07, NS 3:50/3:51, NS_DIFFROT 4:35/4:38, NS_isotropic 0:20/0:29, BBH
14:14/14:03, BNS 31:35/31:15, BHNS 20:21/20:39.

## 14. How other initial-data codes solve their linear systems

| Code | Discretization | Nonlinear / linear solver | Source |
|---|---|---|---|
| Kadath (before this work), FUKA <= 2.4 | multi-domain spectral | Newton-Raphson; dense Jacobian by columns (dual numbers), ScaLAPACK LU; iterative solvers tested and not retained (they "showed a lack of stability", attributed to preconditioning) | arXiv:0909.1228 Sec. 5.3; arXiv:2103.09911 Sec. III, V |
| Celephais (Kadath-based) | multi-domain spectral | sparse Jacobian (dependency-graph filtered, batched), MUMPS factors with METIS, parity sectors, reused as right preconditioner of unrestarted GMRES (cap 48), Eisenstat-Walker choice 2 in [1e-8, 1e-3], periodic refresh or on sharp residual growth; out-of-core | arXiv:2608.07653 Sec. III |
| SpEC / Spells | multi-domain spectral | PETSc Newton-Raphson with line search, matrix-free GMRES; preconditioner: finite-difference approximation of `J`, approximately inverted by PETSc (ILU, overlapping Schwarz) | arXiv:gr-qc/0202096 Sec. 3.4 |
| SpECTRE | discontinuous Galerkin | Newton-Raphson with line search, flexible GMRES, multigrid with additive Schwarz smoother; subdomain solves by preconditioned GMRES with a Laplacian approximation inverted by an explicit sparse ILU, cached over nonlinear iterations | arXiv:2111.06767 Sec. III |
| SGRID | multi-domain pseudospectral | Newton-Raphson; first UMFPACK on the sparse Jacobian; later GMRES with a block-Jacobi preconditioner whose diagonal blocks are inverted by a direct sparse solver | arXiv:0908.0620 Sec. 3.2; arXiv:1910.09690 Sec. III B |
| Elliptica | multi-patch pseudospectral | Newton-Raphson; Schur-complement domain decomposition with the direct solver UMFPACK | arXiv:2109.14511 Sec. II B-C |
| LORENE | multi-domain spectral | quasi-equilibrium iteration of the field equations solved domain by domain | arXiv:gr-qc/0007028 |
| COCAL | finite differences | self-consistent field iteration with Green's integral formula (multipole expansions) | arXiv:1108.3065 |
| NRPyElliptic | finite differences | hyperbolic relaxation in pseudo-time | arXiv:2111.02424 |

Factoring an assembled Jacobian and reusing it as a GMRES preconditioner over later Newton steps of a multi-domain
spectral initial-data problem is therefore prior work (Celephais; the general MFNK idea in [Knoll & Keyes 2004]); so
are direct sparse solves inside a Krylov preconditioner (SGRID, SpECTRE). FUKA's Newton-Krylov follows them and is not
claimed as new. The decisions listed in section 15 concern how the direct solver is fed and sized at scale.

## 15. Decisions not found in prior work

Searches of arXiv, the web and the MUMPS and HSL documentation found no precedent for the following combinations.
Their ingredients have precedents, which the table names together with the closest works we found.

| | Decision | Closest prior work | What differs |
|---|---|---|---|
| **N1** | Analysis by blocks with blocks from the equation structure (one residual component in one domain, patterns need not be identical), capped at 8 rows by the measured fill trade-off, to cut the host's analysis memory (section 6.3; rank 0 -71 to -83 % on the binary CI runs) | MUMPS block format (UG §5.7); compressed graphs [Ashcraft 1995]; relaxed supernodes [Ashcraft & Grimes 1989]; graph reductions [Ost et al. 2021]; Celephais [Kuan 2026, Sec. III A-B] | Ashcraft 1995 and Ost et al. compress exactly; relaxed supernodes [Ashcraft & Grimes 1989] merge non-identical columns after the ordering; the MUMPS block format takes any user blocks without a construction or sizing rule; Celephais uses the a-priori structure for the assembly and the parity split, not for the ordering. We did not find blocks from the equation structure supplied to the ordering, nor a block cap chosen from the fill. |
| **N2** | Column permutation of distributed MUMPS input from a sampled, on-demand grown, warm-started maximum-product matching optimal on the sample, computed on the host and seeded by the previous factorization's permutation across Newton refactorizations (section 6.2; rank 0 -34 to -39 %, BNS matching 501 -> 238 s) | Core assignment methods [Derigs & Metz 1986; Volgenant 1996]; SuperLU_DIST `SamePattern_SameRowPerm` [Li & Demmel 2003]; dynamic Hungarian [Mills-Tettey et al. 2007]; MC64 [Duff & Koster 2001]; HWPM [Azad et al. 2020]; DSFM [Tunnell et al. 2026] | Core methods [Derigs & Metz 1986; Volgenant 1996] extend a sparse subset and price all arcs (exact, sequential); SuperLU_DIST reuses an earlier permutation as is; HWPM is distributed but approximate and has no reuse; DSFM exposes subgraphs by dual slack in shared memory, approximate, no warm start. We did not find a per-column top-k sample (absolute and row-relative) grown only for the columns failed searches reach, nor the previous permutation used as a seed, for distributed input to a direct solver. |

Decisions that follow prior work: matrix-free Newton-Krylov with reused direct factors ([Kuan 2026]; [Knoll & Keyes
2004]); Eisenstat-Walker forcing [Eisenstat & Walker 1996]; inexact Newton [Dembo et al. 1982]; GMRES [Saad &
Schultz 1986; Saad 2003]; maximum-product matching [Duff & Koster 2001]; METIS ordering [Karypis & Kumar 1998];
multifrontal factorization, out-of-core, workspace control [MUMPS-UG; Amestoy et al. 2001, 2006]. Engineering choices
without a literature claim: the residual check of every MUMPS solution, the explicit per-rank workspace budget, the
per-node out-of-core decision, the retry ladder, the divergence stop, the row scaling of the GMRES system, the
thinned preconditioner with an exact first step, and the rank-consistency check.

## 16. Limitations

- **Rank 0.** The analysis is sequential on rank 0; with blocks it holds the block pattern and the matching sample.
  The first node is the one to size a run by.
- **Parallel analysis.** Off (section 6.1). PT-Scotch works below 2^31 graph entries.
- **Assembly.** Every column is evaluated over all equations and structural zeros are dropped afterwards; assembly is
  the largest cost of large runs (13.5). Batching columns by a structural pattern (as in [Kuan 2026, Sec. III A]) is
  not implemented.
- **`do_JX`** runs redundantly on every rank; GMRES gains only while its iterations cost less than an assembly.
- **Refactorizations.** Stages whose scaled residual grows after the first step (e.g. with a virial condition) trigger
  "residual grew" refreshes, up to a few per stage. Each refresh repeats the analysis.
- **Out-of-core** lowers factor memory only, slows every GMRES iteration, and uses RAM on diskless nodes.
- **Divergence.** A Newton iteration diverging from its initial guess is stopped, not repaired.

## 17. Bibliography

- [Amestoy et al. 2001] P. R. Amestoy, I. S. Duff, J.-Y. L'Excellent, J. Koster, "A fully asynchronous multifrontal
  solver using distributed dynamic scheduling", SIAM J. Matrix Anal. Appl. 23(1), 15-41 (2001),
  doi:10.1137/S0895479899358194.
- [Amestoy et al. 2006] P. R. Amestoy, A. Guermouche, J.-Y. L'Excellent, S. Pralet, "Hybrid scheduling for the
  parallel solution of linear systems", Parallel Comput. 32(2), 136-156 (2006), doi:10.1016/j.parco.2005.07.004.
- [Amestoy et al. 2015] P. Amestoy, C. Ashcraft, O. Boiteau, A. Buttari, J.-Y. L'Excellent, C. Weisbecker, "Improving
  multifrontal methods by means of block low-rank representations", SIAM J. Sci. Comput. 37(3), A1451-A1474 (2015),
  doi:10.1137/120903476.
- [Amestoy et al. 2019] P. R. Amestoy, A. Buttari, J.-Y. L'Excellent, T. Mary, "Performance and scalability of the
  block low-rank multifrontal factorization on multicore architectures", ACM Trans. Math. Softw. 45(1) (2019),
  doi:10.1145/3242094.
- [Ashcraft 1995] C. Ashcraft, "Compressed graphs and the minimum degree algorithm", SIAM J. Sci. Comput. 16(6),
  1404-1411 (1995), doi:10.1137/0916081.
- [Ashcraft & Grimes 1989] C. Ashcraft, R. Grimes, "The influence of relaxed supernode partitions on the
  multifrontal method", ACM Trans. Math. Softw. 15(4), 291-309 (1989), doi:10.1145/76909.76910.
- [Azad et al. 2020] A. Azad, A. Buluç, X. S. Li, X. Wang, J. Langguth, "A distributed-memory algorithm for computing
  a heavy-weight perfect matching on bipartite graphs", SIAM J. Sci. Comput. 42(4), C143-C168 (2020),
  arXiv:1801.09809, doi:10.1137/18M1189348.
- [Derigs & Metz 1986] U. Derigs, A. Metz, "An in-core/out-of-core method for solving large scale assignment
  problems", Z. Oper. Res. 30(5), A181-A195 (1986), doi:10.1007/BF01919285.
- [Dembo et al. 1982] R. S. Dembo, S. C. Eisenstat, T. Steihaug, "Inexact Newton methods", SIAM J. Numer. Anal.
  19(2), 400-408 (1982), doi:10.1137/0719025.
- [Duff & Koster 2001] I. S. Duff, J. Koster, "On algorithms for permuting large entries to the diagonal of a sparse
  matrix", SIAM J. Matrix Anal. Appl. 22(4), 973-996 (2001), doi:10.1137/S0895479899358443; HSL_MC64 user
  documentation, https://www.hsl.rl.ac.uk/catalogue/hsl_mc64.html.
- [Eisenstat & Walker 1996] S. C. Eisenstat, H. F. Walker, "Choosing the forcing terms in an inexact Newton method",
  SIAM J. Sci. Comput. 17(1), 16-32 (1996), doi:10.1137/0917003.
- [FFTW manual] FFTW 3 documentation, "Planner Flags", https://www.fftw.org/fftw3_doc/Planner-Flags.html.
- [Grandclément 2010] P. Grandclément, "Kadath: a spectral solver for theoretical physics", J. Comput. Phys. 229,
  3334-3357 (2010), arXiv:0909.1228, doi:10.1016/j.jcp.2010.01.005.
- [Gourgoulhon et al. 2001] E. Gourgoulhon, P. Grandclément, K. Taniguchi, J.-A. Marck, S. Bonazzola,
  "Quasiequilibrium sequences of synchronized and irrotational binary neutron stars in general relativity. I.",
  Phys. Rev. D 63, 064029 (2001), arXiv:gr-qc/0007028.
- [Hogg & Scott 2015] J. Hogg, J. Scott, "On the use of suboptimal matchings for scaling and ordering sparse
  symmetric matrices", Numer. Linear Algebra Appl. 22(4), 648-663 (2015), doi:10.1002/nla.1978.
- [Karypis & Kumar 1998] G. Karypis, V. Kumar, "A fast and high quality multilevel scheme for partitioning irregular
  graphs", SIAM J. Sci. Comput. 20(1), 359-392 (1998), doi:10.1137/S1064827595287997.
- [Knoll & Keyes 2004] D. A. Knoll, D. E. Keyes, "Jacobian-free Newton-Krylov methods: a survey of approaches and
  applications", J. Comput. Phys. 193(2), 357-397 (2004), doi:10.1016/j.jcp.2003.08.010.
- [Kuan 2026] H.-J. Kuan, "Celephais: efficient spectral initial data code for precessing compact binaries",
  arXiv:2608.07653v2.
- [Li & Demmel 2003] X. S. Li, J. W. Demmel, "SuperLU_DIST: a scalable distributed-memory sparse direct solver for
  unsymmetric linear systems", ACM Trans. Math. Softw. 29(2), 110-140 (2003), doi:10.1145/779359.779361; option
  `SamePattern_SameRowPerm` in the `pdgssvx` documentation.
- [Mills-Tettey et al. 2007] G. A. Mills-Tettey, A. Stentz, M. B. Dias, "The dynamic Hungarian algorithm for the
  assignment problem with changing costs", Tech. Rep. CMU-RI-TR-07-27, Carnegie Mellon University (2007).
- [MUMPS-UG] MUMPS 5.9.2 Users' guide (MUltifrontal Massively Parallel Solver), https://mumps-solver.org.
- [Ost et al. 2021] L. Ost, C. Schulz, D. Strash, "Engineering data reduction for nested dissection",
  arXiv:2004.11315.
- [Papenfort et al. 2021] L. J. Papenfort, S. D. Tootle, P. Grandclément, E. R. Most, L. Rezzolla, "New public code
  for initial data of unequal-mass, spinning compact-object binaries", Phys. Rev. D 104, 024057 (2021),
  arXiv:2103.09911.
- [Pfeiffer et al. 2003] H. P. Pfeiffer, L. E. Kidder, M. A. Scheel, S. A. Teukolsky, "A multidomain spectral method
  for solving elliptic equations", Comput. Phys. Commun. 152, 253-273 (2003), arXiv:gr-qc/0202096.
- [Rashti et al. 2022] A. Rashti et al., "Elliptica: a new pseudo-spectral code for the construction of initial
  data", Phys. Rev. D 105, 104027 (2022), arXiv:2109.14511.
- [Saad & Schultz 1986] Y. Saad, M. H. Schultz, "GMRES: a generalized minimal residual algorithm for solving
  nonsymmetric linear systems", SIAM J. Sci. Stat. Comput. 7(3), 856-869 (1986), doi:10.1137/0907058.
- [Saad 2003] Y. Saad, Iterative Methods for Sparse Linear Systems, 2nd ed., SIAM (2003), Sec. 9.3.2, Alg. 9.5;
  https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf.
- [Assumpcao et al. 2022] T. Assumpcao, L. R. Werneck, T. P. Jacques, Z. B. Etienne, "NRPyElliptic: a fast hyperbolic
  relaxation elliptic solver for numerical relativity, I", Phys. Rev. D 105, 104037 (2022), arXiv:2111.02424.
- [ScaLAPACK] L. S. Blackford et al., ScaLAPACK Users' Guide, SIAM (1997), https://netlib.org/scalapack/slug/.
- [Tichy 2009] W. Tichy, "A new numerical method to construct binary neutron star initial data", Class. Quantum
  Grav. 26, 175018 (2009), arXiv:0908.0620.
- [Tichy et al. 2019] W. Tichy, A. Rashti, T. Dietrich, R. Dudi, B. Brügmann, "Constructing binary neutron star
  initial data with high spins, high compactness, and high mass ratios", Phys. Rev. D 100, 124046 (2019),
  arXiv:1910.09690.
- [Tunnell et al. 2026] M. A. Tunnell, O. Selvitopi, X. S. Li, "Dual-Slack Frontier Matching: parallel approximate
  maximum-product matching", arXiv:2611.17502.
- [Uryu & Tsokaros 2012] K. Uryu, A. Tsokaros, "A new code for equilibriums and quasiequilibrium initial data of
  compact objects", Phys. Rev. D 85, 064014 (2012), arXiv:1108.3065.
- [Volgenant 1996] A. Volgenant, "Linear and semi-assignment problems: a core oriented approach", Comput. Oper.
  Res. 23(10), 917-932 (1996), doi:10.1016/0305-0548(96)00010-X.
- [Vu et al. 2022] N. L. Vu et al., "A scalable elliptic solver with task-based parallelism for the SpECTRE
  numerical relativity code", Phys. Rev. D 105, 084027 (2022), arXiv:2111.06767.
