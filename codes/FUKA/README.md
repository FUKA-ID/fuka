\mainpage FUKA Initial Data
# FUKA solvers

Author(s)    : Samuel D. Tootle,  L. Jens Papenfort
Maintainer(s): Samuel D. Tootle - tootle@itp.uni-frankfurt.de
License      : GPLv3+ for all other code

---

# 1. Overview

FUKA is a suite of initial data solvers that aims to produce highly
accurate solutions via robust solvers. While FUKA gives options on the
physics, there is little control over the solver, by design. If it
doesn't work, please submit an issue.

FUKAv2 was a rewrite of the original initial data (ID) solvers that were made publicly
available in 2021.  Although portions of the original codes have been reused, a significant
overhaul of the solvers has been done not only to make the interface more accessible to the user,
but to also provide a coherent interface between the isolated and binary solvers.

Aside from the abstraction and interface, the key component that makes the v2 binary solvers
considerably more reliable and functional is the use of super-imposed boosted isolated objects
to construct the "initial guess" for the binary solver.  This allows *nearly* arbitrary configurations
to be constructed from scratch without iterative changes to the binary objects as was required in
the FUKAv1 binary solvers.

FUKAv3 takes this a step further.  By leveraging a Newton-Krylov solver
with MUMPS direct solver and preconditioner, it is now possible to
compute solutions using adaptive refinement on consumer hardware. While
large memory may still be needed for the highest possible refinement,
(near) production quality initial data can be obtained for a variety of
isolated and binary systems on laptop and desktop computers.  HPC can
benefit speed as well as large memory capacities to test the limits of
spectral accuracy for a given solution, which would benefit systems of
high mass asymmetry.

# 2. Nomenclature and Units

- In all FUKA solvers we work in geometric units such that `G = c = 1` unless otherwise specifically stated [^1]
- There will be mentions of *implicit solutions* throughout the various solver READMEs.  Each subsequent stage for
a given solver builds on the solution of previous stages.  These solutions usually have some useful characteristics
(e.g. a non-rotating TOV solution prior to generating a rotating one; all stages of the isolated solutions when generating binary ID)
which can be reused or analyzed later. However, these solutions do not match what has been requested by the user,
they are simply a consequence of the ID solving process.
- In the case of binary ID, we use the convention throughout the documentation and within the FUKA solvers that `q <= 1`
- When fixing the spin, it is common to use the dimensionless spin parameter `chi = S / M^2` where
    - S is the spin angular momentum as measured (quasi)-locally on the compact object
    - `M` is the compact object's gravitational mass.
        - In the case of NS ID, `M` is the ADM mass as computed from the isolated solution for a given rest mass and spin
        - In the case of BH ID, `M` is the Christodoulou mass
- For details on the formulations used within these solvers, please review the original [publication](https://arxiv.org/abs/2103.09911)

[^1]: There exists a variable in the config file call `qpig` which is equivalent to `4*PI*G`.  This was originally designed to allow an arbitrary rescaling of the system of equations, matter, etc; however, this has not been implemented consistently as there was no clear benefit other than confusion when working in different unit systems

# 3. Organization

The solvers in `codes/FUKA`:

| Solver | Initial data |
|---|---|
| [BH](BH/README.md) | isolated spinning black hole (optionally with a linear boost, `linboost` stage) |
| [NS](NS/README.md) | isolated non-rotating and uniformly rotating neutron star |
| [NS_DIFFROT](NS_DIFFROT/README.md) | isolated differentially rotating neutron star (XCTS) |
| [NS_isotropic](NS_isotropic/README.md) | rotating and differentially rotating neutron star in quasi-isotropic coordinates (2D) |
| [BBH](BBH/README.md) | binary black hole |
| [BNS](BNS/README.md) | binary neutron star |
| [BHNS](BHNS/README.md) | black hole - neutron star binary |
| [BNS_headon](BNS_headon/README.md) (alpha) | head-on BNS (stars from rest, BNS solver's `headon` stage) |

The solvers are structured as follows:

1. Each directory contains the files needed for the respective solver
    1. `CMakeLists.txt` is the file needed by CMake to compile the codes
    2. `compile` is a symbolic link to the script stored in `$HOME_KADATH/build_release` to ease compiling
    3. `src` directory contains the relevant source files:
        - `solve.cpp`: the one and done solve code for each solver
        - `reader.cpp`: the reader can provide diagnostics from ID solutions that are computed from the ID
2. The related `solve.cpp` in most cases is simply a frontend with minimal functionality.
Most of the business is stored in `$HOME_KADATH/include/FUKA_Solvers`: one directory per solver (`BH_XCTS`, `NS_XCTS`,
`NS_isotropic`, `BBH_XCTS`, `BNS_XCTS`, `BHNS_XCTS`) and the code they share in `utilities/` (among them the parameter
sequences in `utilities/sequences`, with `bco_sequence` for the mass and spin fixing values of a compact object, and the system-of-equations tools of the readers in `utilities/fuka_syst`)
3. Each solver has its own `reader.cpp` (NS_DIFFROT and BNS_headon link to the NS and BNS readers)
4. Errors: every code's `main` runs through `run_fuka_main` (`FUKA_Solvers/utilities/solver/fuka_main.hpp`). A
failure that all ranks detect together (`Collective_error`: a missing or misspelled config file, a missing solution
`.info` / `.dat`, an unknown EOS type or an invalid EOS parameter file, a missing command-line argument, more than one
sequence parameter, a config without a supported stage, a separation too small for the masses, an even resolution, the
Newton iteration limit, a non-finite Newton residual, a star above the maximum TOV mass without a rotating stage,
refinement with shells inside a binary star) prints `Error: <message>` once and the code exits with `EXIT_FAILURE`. At
the Newton iteration limit the termination checkpoint `<stage>_termination_chkpt.<...>` is written first and the message
names it. Any other error prints `Error on rank <r>: <message>` (also from a rank whose normal output is silenced) and
ends all ranks through `MPI_Abort` with `EXIT_FAILURE`, so no rank is left waiting.
5. Converged solutions are named `<SOLVER>_<STAGE>.<physical parameters>.s<nshells>.r<res>` (isolated objects) or
`<SOLVER>_<STAGE>.<physical parameters>.q<q>.r<res>` (binaries). A previous solution is reused only if its name, and
for binaries its companions' shell counts, match. Solutions of the eccentricity
reduction stage (`ecc_red`) also carry the orbit, `.q<q>.o<ecc_omega>.a<adot>.r<res>`. This stage is always solved, never
reused, with the `adot` and `ecc_omega` of the config file even when an earlier stage is reused (3.5PN estimates if one of
them is not set or `use_pn` is on, see `include/FUKA_Solvers/utilities/pn_orbit_theory.md`).
6. Unit tests: `codes/tests/fuka_solvers` (solver utilities and refinement layouts) and `codes/tests/newton_sparse`
(sparse Newton solvers), each with a README.

# 4. Getting Started

First and foremost, see \ref install for instructions on how to obtain and build
the FUKA library, initial data codes, and related PythonTools.

Once the intended features have been successfully compiled, the \ref tutorials are
a great place to get acquainted with FUKA!

# 5. Newton solvers, memory and number of nodes

Every solver stage is a Newton-Raphson iteration. Built with MUMPS (see \ref install), FUKA solves each
Newton step with a sparse Jacobian; nothing needs to be configured. `KADATH_LINSOLVE` selects the solver:

| `KADATH_LINSOLVE` | Solver | Use |
|---|---|---|
| `krylov` (default with MUMPS) | GMRES on the matrix-free Jacobian product, preconditioned by MUMPS factors of an earlier Jacobian | all runs |
| `mumps` | exact sparse Newton step every iteration | when Newton-Krylov struggles (it re-assembles the Jacobian every step, about twice as slow) |
| `scalapack` (default without MUMPS) | dense LU, the solver of FUKA <= v2.4 | small systems; memory grows as the square of the number of unknowns |

The three are alternatives for the same Newton iteration and give the same solution to the requested
`solver_precision`; only one is used per run (e.g. `export KADATH_LINSOLVE=mumps` before `mpirun`). Use the
default unless a run fails to converge. A Newton iteration that diverges (the residual becomes non-finite or grows by more
than a factor 1e6) stops with a message instead of trying the MUMPS fallback configurations, which cannot repair
it; check the initial data and configuration in that case.

The Newton solvers keep the Jacobian distributed for MUMPS: rank 0 gathers only a sample of large entries (about
10 % of a large matrix) to compute the column permutation that puts large entries on the diagonal, instead of the
whole matrix; later factorizations start from the previous permutation. `export KADATH_MUMPS_INPUT=centralized` gathers the whole matrix on rank 0 and lets MUMPS compute the
permutation (the previous behaviour; same solutions, more memory on rank 0). Rank 0 runs the MUMPS analysis
(ordering) on blocks of up to 8 rows that belong to one equation component in one domain instead of on every row
(MUMPS analysis by blocks): on a BBH Jacobian this lowers rank 0's peak from 8.8 to 1.8 GB and the analysis from
36 to 0.4 s with the same factors. `KADATH_MUMPS_BLOCKS=equations:<k>` sets the largest block (larger blocks give
larger factors), `KADATH_MUMPS_BLOCKS=off` analyses every row (the previous behaviour). Rank 0 still needs the most
memory of all ranks for the largest Jacobians: give it a node with free memory.

If the MUMPS factors do not fit in memory (on some node the sum of its ranks' analysis estimates exceeds 80 % of
the node's free memory, or the factorization still runs out of memory at that limit), FUKA writes the factors to disk (MUMPS out-of-core)
and logs `MUMPS: OUT-OF-CORE: insufficient memory ...` with the directory used. The run continues but is slower,
since every solve, including each GMRES iteration, reads the factors back. `KADATH_MUMPS_OOC=off` makes such a run
stop with an insufficient-memory error instead, `KADATH_MUMPS_OOC=on` always uses the disk, and
`KADATH_MUMPS_OOC_DIR=<dir>` sets the directory (default `$TMPDIR`, else `/tmp`; a node-local disk is fastest).
On diskless nodes `/tmp` is held in memory, so the factors written there take the same RAM: check with
`df -T /tmp` in a job and point `KADATH_MUMPS_OOC_DIR` to a parallel file system instead.
Out-of-core lowers the factorization memory of every rank, not the analysis memory of rank 0.

## Memory

The memory of a run has two parts:

1. Every MPI rank holds the whole numerical space and system of equations, so this part grows with the number of
   ranks `R` (and somewhat with the size of the problem).
2. The linear solver: the MUMPS factors, its work space and the distributed Jacobian. This part depends on the
   problem only, not on `R`.

A conservative estimate of the peak memory of a run, for the sparse solvers (the default), is

    total memory   = 1.25 x [ R x (0.4 + 0.09 ID_FAC) + 6 ID_FAC ]  GB
    memory per rank = total memory / R

where `ID_FAC` (GB) is the size of the MUMPS factors of the largest system the run solves. It depends on the type of
initial data and on how far refinement goes; the values below are the largest seen for fully refined solutions of
the example configurations at `res 9`, unless stated otherwise:

| Initial data | `ID_FAC` | 8 ranks | 40 ranks | 80 ranks | 160 ranks |
|---|---|---|---|---|---|
| BH | 0.5 GB | 1.0 / 8 GB | 0.7 / 26 GB | 0.6 / 48 GB | 0.6 / 93 GB |
| NS | 1.2 GB | 1.8 / 14 GB | 0.9 / 34 GB | 0.7 / 60 GB | 0.7 / 111 GB |
| NS_DIFFROT (`res 13`) | 10 GB | 11 / 88 GB | 3.5 / 140 GB | 2.6 / 205 GB | 2.1 / 335 GB |
| BBH, BNS, BHNS | 14 GB | 15 / 122 GB | 4.7 / 188 GB | 3.4 / 271 GB | 2.7 / 437 GB |
| BHNS (`res 11`) | 22 GB | 24 / 189 GB | 7.1 / 284 GB | 5.0 / 403 GB | 4.0 / 641 GB |

Each entry is memory per rank / total memory. For example, a fully refined BNS on 2 nodes of 40 ranks needs about
3.4 GB per rank, 271 GB in all, about 136 GB per node. Without refinement the factors are 5-20 times smaller (BH
0.03, NS 0.15, BBH 0.5-1, BNS and BHNS 2 GB at `res 9`), and the formula gives the memory of the unrefined solve.
The bracket is a fit to 16 measured runs (8 to 400 ranks); no run used more than 1.22 times the fit, so with the
factor 1.25 the estimate is above every measured run and well above most.

To size a run from an earlier one, read `ID_FAC` from its log: the largest `factors ... entries` of a `MUMPS ----
sparse direct solve` block, times 8 bytes. A refinement pass multiplies it by about the growth of the layout's
`sum points^2` printed with each pass; the binaries print a memory estimate of the fully refined grid before their
first solve.

The solvers print the peak memory per rank, per node and in total after every Newton step
(`Memory high-water mark (VmHWM)`). It is the peak of the whole run so far, not of the current solve: after a
refinement pass that did not fit in memory, or a reverted one, the later lines still show that pass's peak.

Dense ScaLAPACK (`KADATH_LINSOLVE=scalapack`) needs about 40 n^2 bytes in total for n unknowns (46 GB for n = 34,815),
independent of the number of ranks, plus the replicated part.

## Choosing the number of nodes

- Size the run with the estimate above. More ranks shorten the Jacobian assembly but add the replicated part
  (0.4 GB or more per rank), so do not use more ranks than the memory per node allows.
- Keep the first node's memory (`max ... GB per node` in the log) below the node memory; it is the largest.
  Rank 0 grows with the Jacobian's non-zeros: about 53 GB at 1.5e9 and 149 GB at 2.8e9 non-zeros (centralized
  input, 64-bit METIS for the latter, without analysis by blocks; distributed input lowers this by about a third,
  the analysis by blocks, the default now, lowered it by 71-83 % on the binary CI runs). For such
  cases put rank 0 alone on the first node (e.g. a heterogeneous job, or a host file with one slot on the first
  node).
- Use `OMP_NUM_THREADS=1` (one MPI rank per core).

# 6. Refinement

By default every domain of a solution has the orders of the requested resolution `res`. With refinement on, the
converged solution of the last stage is refined from the solution itself (BNS and BHNS: of the last stage that solves
hydrostatic equilibrium, `total` / `headon` or `total_bc`; the later stages, which only rescale the matter, are then
solved on the refined grid, as for the resolution steps; without that stage, e.g. a run of `ecc_red` alone, nothing is
refined. A boosted NS (`binary_boost`) is never refined either, only the stationary star it starts from): domains whose
spectral tails or sampled Hamiltonian and momentum constraints are not resolved get higher orders, along the resolution
ladder below.

A shell (from the inner adapted or homothetic shell outwards) that needs a higher radial order is split in two at the
geometric mean of its radii, each half keeping its order, when

- the order it needs is above `max_shell_resolution`, or
- its spectral tails ask for the order and two halves cost less than one raised shell (the cost of a domain is the
  square of its number of points);

otherwise it is raised. A shell whose halves would be thinner than `refine_min_split_ratio` (outer / inner radius) is
always raised. The compactified outer domain follows the same rule: when it would need a radial order above
`max_shell_resolution`, a shell is added from its inner radius r to 2r (half of its range in 1/r) and the compactified
domain starts at 2r. A star's outer adapted shell (from the nucleus to the surface) is never split, and its radial
order stops at `refine_strict_from` (17), as its angular orders do: the matter fields are not smooth at the surface
and higher orders gain little. Shells inside a star (`n_inner_shells > 0` in a BNS or BHNS) are not supported by the
refinement: such a config with `refine on` is rejected before anything is solved.

Each refinement pass is solved again and judged on the sampled constraints of every region (Hamiltonian and momentum,
maximum and rms; regions below a tenth of the worst rms do not count). It is reverted if

- any region grows by more than `refine_accept_factor`,
- no region improves by at least 1.1, or
- a region grows by g > 1.1 and no region improves by at least g².

New NaN / Inf values of the sampled constraints in a region count as growth of that region. Each refined group (a
domain with its split halves, or an angular group such as a star's adapted pair or the bispheric block of a binary) is
then judged by its own gain, the drop of its worst sampled constraint:

- A group gaining less than `refine_stall_gain` fails the pass; a Gibbs-limited group (algebraic decay exponent
  below `refine_q_gibbs`) below order `refine_strict_from` uses `refine_stall_low` and fails only after two such
  passes in a row. A group that fails is frozen; after a single lenient failure the next pass tries the order beyond
  the one that failed (look-ahead), and none if no ladder order beyond it fits under the cap.
- A pass in which no refined group gains at least 1.1 is reverted and all its refined groups are frozen.
- In a reverted pass the growth is blamed on the group refined in the region that grew; unblamed groups that gained
  enough are retried.
- A pass whose refined solve fails freezes the groups it changed.
- A pass that does not fit in memory ends the refinement, and the last accepted solution is written. Once a refined
  system has been solved, the memory of the next pass is predicted from its MUMPS analysis, so most such passes stop
  before the solve; a pass that MUMPS refuses stops after it. With `refine_memory_retry 1` the refinement continues
  instead: steps predicted not to fit are dropped, costliest first (their groups frozen), and a refused pass is
  retried once without the step that adds the most cost (that group is frozen); if it still does not fit, all its
  groups are frozen.

Refinement stops when no group that is not frozen asks for more, after `refine_max_passes` passes, when a pass does
not fit in memory (unless `refine_memory_retry 1`), or when writing a refined layout fails.

Turn it on in the config file:

```
sequence_controls
{
    refine on
}
```

All solvers except NS_isotropic (BH, NS, NS_DIFFROT, BBH, BNS, BNS_headon, BHNS) support it. Every element of a parameter sequence is refined; the
next element starts from the refined solution. Intermediate steps that only lead to the target (the spin-up steps
of a rapidly spinning BH or NS, the lower resolutions of the resolution increase) are not refined. In a binary run
the implicit isolated solutions of the companions are refined as well, and the binary's initial grid takes each
companion's refined orders around it (the bispheric and outer domains start at the binary's `res`).

Before the first binary solve, a binary run with refined companions prints a conservative memory estimate: the MUMPS
need on the fullest node of the initial binary grid and of a fully refined one (12 times the initial grid's cost),
calibrated on the companions' own refined solves in the same job, against the usable memory. If either does not fit, a
warning says roughly how many times the memory to request (more nodes at the same ranks per node, or fewer ranks per
node); the solve is attempted anyway.

Every order the refinement chooses is admissible for the FFTW3 transforms of Kadath: N_r and N_theta (and every
direction of the bispheric domains) of the form 2^a 3^b 5^c + 1, N_phi of spherical domains 2^a 3^b 5^c. Orders step
along the resolution ladder 9, 11, 13, 17, 21, 25, 33 (N_phi one below), and caps that are not on it (for instance
`max_resolution 23`) stop at the largest ladder order below them. Resolution sequences step along the same ladder. A
starting layout with orders off the ladder (a user's `res 15`) gets a warning; the refinement moves such a domain onto
the ladder only where it refines it, and a refinement that would produce an inadmissible order from an admissible
layout stops with an error.

The implementation, with its derivations, sources and validation, is described in
`include/FUKA_Solvers/utilities/grid_layout_theory.md` (domains, orders, regrids) and
`include/FUKA_Solvers/utilities/refinement_theory.md` (measures, judge, stopping, settings).

## Settings

The settings go in `sequence_settings`. A setting that is not given, or is not positive, keeps its default.

| Setting | Default | Meaning |
|---|---|---|
| `max_resolution` | 25 | largest order of a refined domain |
| `max_angular_resolution` | 25 | largest angular order `N_theta` (`N_phi` is one below) |
| `max_shell_resolution` | 17 | largest radial order of a shell; a shell that needs more is split |
| `refine_min_split_ratio` | 1.25 | smallest outer / inner radius ratio of each half of a split shell; a thinner shell is raised instead |
| `refine_tolerance` | 1e-7 | relative spectral tail above which a domain is refined |
| `refine_constraint_tol` | 1e-7 | relative sampled constraint above which a domain is refined even if its tails are resolved |
| `refine_memory_retry` | 0 | 0: a pass that does not fit in memory (predicted, or refused by MUMPS) ends the refinement and the last accepted solution is written; 1: the pass is retried with fewer steps |
| `refine_max_passes` | 6 | largest number of refinement passes |
| `refine_min_gain` | 4 | an order beyond the next step of the resolution ladder is taken only if it lowers the estimated tail by at least this factor |
| `refine_slow_decay` | 0.7 | decay ratio below which a spectrum is slow: its domains take single ladder steps |
| `refine_accept_factor` | 2 | a pass is reverted if it raises a region's sampled constraints by more than this factor |
| `refine_samples` | 1600 | random sample points per domain for the constraint check |
| `refine_stall_gain` | 2 | a refined domain whose worst sampled constraint drops by less than this factor is frozen |
| `refine_stall_low` | 1.5 | stall factor of Gibbs-limited domains below `refine_strict_from`; frozen after two failures in a row |
| `refine_strict_from` | 17 | order from which one stall freezes a domain; Gibbs-limited angular groups are not raised beyond it |
| `refine_q_gibbs` | 6 | algebraic decay exponent of a spectrum below which a domain is Gibbs-limited (e.g. at a stellar surface) |

## Output

`<base>` is the file name of the converged solution of the refined stage, as written without refinement:

- `refinement_log.txt` in the output directory records every pass: the constraints before and after, the orders
  and domains of each layout, and whether the pass was accepted or reverted.
- The `refinement/` subdirectory holds the intermediate files: the starting solution `<base>`, one solution per pass
  `<base>.ref<p>` (`<base>.ref<p>.reverted` for a reverted pass), the setups of each pass (`refine_setup<p>`) and the
  Newton checkpoints.
- The final, refined solution replaces `<base>` in the output directory. Its config has `refined_layout on` in
  `sequence_controls`, written by the refinement. A solution with `refined_layout on` keeps its domains: a later run
  that raises the resolution only raises orders, and it is reused as a previous solution whatever its number of
  shells. Do not set `refined_layout` by hand.

Each regrid and each refinement pass prints one kind of table: per domain its type, radii and orders before and
after (binaries add the region of each domain, a refinement the domains that were split), then the points and the
dense-block cost before and after. Each MUMPS solve
prints one block: the matching rounds (with the domains holding most unmatched rows), the matrix and factor sizes, the
memory on the largest rank and on the fullest node, the residual and the time split.

The readers print the orders of each domain.

# 7. Acknowledgements

I have been developing FUKAv2 since before the initial public release in an
effort to automate ID construction across the space of parameters.
To that end, I am very grateful to my original collaborators
L. Jens Papenfort and Elias R. Most for their helpful discussions.

Furthermore, I would like to thank Konrad Topolski for being an early adopter of the v2 codes and for his continued feedback and support throughout the many changes since
then.

# 8. Outstanding Tasks

The following are on the list of things to do based on expected level of effort:

1. Implement solvers for BH, BBH, and BHNS that allow for maximal spinning black holes

# 9. Contributing

1. Feedback and bugs are always a welcomed contribution.  One can always e-mail the maintainers for issues experienced or configurations that provide challenges as this can help to diagnose limitations in the solvers
2. Help with the current outstanding tasks is of course possible whether through code or experience with certain issues, e.g. optimizing a fixed grid setup to avoid spectral artifacts.  For code contributions, forking and submitting pull requests is possible.