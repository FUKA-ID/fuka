# Frankfurt University/Kadath Initial Data (FUKA) - Release Notes

## v3.1.0

### New Features
* **Differential rotation law `uryu8`** ([arXiv:1709.02643](https://arxiv.org/abs/1709.02643) eq. (8)) for `NS_DIFFROT`
  and `NS_isotropic`: the angular velocity has its maximum inside the star, as in the remnants of binary neutron star
  mergers. It is chosen with `law` and set by `lambda1`, `lambda2`, `p` and `q`; the default stays `keh`. Tested ranges
  and limits: `codes/FUKA/NS_DIFFROT/README.md`.

## v3.0.0

### Summary
FUKA 3.0.0 is a clean break from v2.4: headers moved, types and functions were renamed, the legacy solvers and the
sequential library were removed, and converged solutions have new file names. There are no forwarding headers or
type aliases. Read "Upgrading from v2.4" below before updating. (A version 2.5.0 was never released; its changes are
part of this release.)

* Sparse Newton solvers: with the optional MUMPS library, every Newton step uses a sparse Jacobian and, by default,
  Newton-Krylov. The default BBH and BNS CI cases run on 2 nodes instead of 10, 3-6 times faster, with the same
  solutions.
* Solution-driven adaptive refinement (`refine on`) for every solver except NS_isotropic.
* Every code runs on the solvers in `include/FUKA_Solvers` (new: `BH_XCTS`, `BBH_XCTS`, `BHNS_XCTS`, all on one
  solver base); the legacy solvers in `include/Solvers` are gone.
* An exporter-only library for evolution codes and the Python readers (no MPI, ScaLAPACK or MUMPS).
* Errors end a run with one message and a non-zero exit code on every rank.
* Binaries: the eccentricity-reduction expansion is centred on the centre of mass, and every exporter puts the
  evolution origin there. The default orbit of the eccentricity reduction is a 3.5PN estimate with spins, matched to
  the ADM angular momentum of the quasi-equilibrium solution.

### Upgrading from v2.4
1. **Rebuild the library first, then every code.** The codes load the library's build record
   (`$HOME_KADATH/lib/cmake/Kadath`, `find_package(Kadath)`) and take its options and dependencies (`GRHAYL_EOS`,
   MUMPS, ...) from it: a contradicting `-DGRHAYL_EOS` stops `cmake`; `MUMPS` and `KADATH_EXPORTER_ONLY` always follow
   the library. CMake 3.16 or newer is required.
2. **`Cmake/CMakeLocal.cmake` is no longer tracked.** Save a locally edited copy before updating (git reports the
   file as deleted upstream), then copy it back or start from `Cmake/CMakeLocal.cmake.example`. Settings in it are
   recorded by the library build: a later change needs a library rebuild (the codes ignore it with a warning).
   Removed: `-DMKL_VERSION`, `USE_KADATH_CMAKE_MODULES` and the bundled `Find*.cmake` modules.
3. **The sequential library is removed** (`-DPAR_VERSION=OFF`, `src_seq/`, `install_seq.sh`, `codes/Seq_version`). It
   had no Newton solver. The library is always built with MPI; for exporters and readers without MPI use
   `-DKADATH_EXPORTER_ONLY=ON`. Drop `-DPAR_VERSION=...` from build scripts: `-DPAR_VERSION=OFF` stops `cmake` with
   this hint (`-UPAR_VERSION` clears a cached value).
4. **The legacy solvers are removed:** `include/Solvers/{bbh,bhns,bns,bh_3d,ns_3d}_xcts` and `Solvers/exporter.hpp`.
   Their drivers (`bbh_xcts_driver`, `bbh_xcts_solution_driver`, `bbh_xcts_sequence`, `bbh_xcts_sequence_setup` and
   the `bh_3d_`, `ns_3d_`, `bns_`, `bhns_xcts_*` counterparts) are replaced by `<SOLVER>_XCTS_solution_driver` and
   `<SOLVER>_XCTS_sequence` of `BH_XCTS`, `NS_XCTS`, `BBH_XCTS`, `BNS_XCTS` and `BHNS_XCTS`.
5. **Moved headers** (all under `include/`, old -> new):
   * `Solvers/sequences/*` -> `FUKA_Solvers/utilities/sequences/*`; `generate_sequence_config` and
     `binary_generate_sequence_config` are in `sequence_config.hpp`. `bco_sequence` (`bco_sequence.hpp`,
     with `find_fixing_values` and `find_fixing_values_binary`) is the common sequence type of compact objects,
     isolated or in a binary; its errors are now `Collective_error`. The solvers do not use it yet: the isolated NS
     solvers still use `ns_sequence`, which it is meant to replace, and the BNS solver no longer uses it for its file
     names
   * `Solvers/fuka_syst/*` -> `FUKA_Solvers/utilities/fuka_syst/*`
   * `Solvers/ns_isotropic/*` -> `FUKA_Solvers/NS_isotropic/*`
   * `Solvers/solvers.hpp` -> `FUKA_Solvers/NS_isotropic/ns_isotropic_solver_base.hpp` (`Solver<config_t, space_t>`
     is now `NS_isotropic_base`; `XCTS_Solver` is removed)
   * `Solvers/exporter.hpp` -> `FUKA_Solvers/utilities/exporters/exporter.hpp`
   * exporters `Solvers/{bh_3d_xcts/bh,ns_3d_xcts/ns,bbh_xcts/bbh,bns_xcts/bns,bhns_xcts/bhns}_exporter.hpp` ->
     `FUKA_Solvers/<SOLVER>_XCTS/utilities/<SOLVER>_XCTS_exporter.hpp`
   * `Solvers/ns_3d_xcts/NS_ISO_to_XCTS_convert.hpp` -> `FUKA_Solvers/NS_XCTS/utilities/NS_ISO_to_XCTS_convert.hpp`
   * `FUKA_Solvers/utilities/{solver_startup,solver_utilities,format_settings,fuka_path_tools}.hpp` ->
     `FUKA_Solvers/utilities/solver/`
   * `FUKA_Solvers/utilities/{config_utils,simple_calculations}.hpp` -> `FUKA_Solvers/utilities/config/`
   * `FUKA_Solvers/utilities/scalar_calculations.hpp` -> `FUKA_Solvers/utilities/fields/`
   * `FUKA_Solvers/utilities/compact_object_drivers/{solve_BH_for_binary,solve_NS_for_binary_v1,
     solve_NS_for_binary_v2}.hpp` -> `FUKA_Solvers/utilities/drivers/solve_{BH,NS}_for_binary.hpp` (one
     `solve_NS_for_binary`)
   * `FUKA_Solvers/utilities/compact_object_initializers/{setup_2dns_isotropic,setup_interpolator_from_TOV,
     setup_ns_config_from_TOV}.hpp` -> `FUKA_Solvers/utilities/initializers/`
   * `compact_object_initializers/setup_3d_BH_xcts.hpp` -> `FUKA_Solvers/BH_XCTS/utilities/BH_XCTS_setup.hpp`
   * `compact_object_initializers/setup_3dns_xcts.hpp` -> `FUKA_Solvers/NS_XCTS/utilities/NS_XCTS_setup.hpp`
   * `FUKA_Solvers/utilities/setup_xcts_from_iso.hpp` -> `FUKA_Solvers/NS_XCTS/utilities/NS_XCTS_setup_from_iso.hpp`
   * `NS_XCTS/NS_XCTS_{NOROT,UNIFORM_ROT,DIFF_ROT}.cpp` -> `NS_XCTS/stages/`; `NS_XCTS_BASE.cpp` -> `NS_XCTS_imp.cpp`
   * BNS stage files `.hpp` -> `.cpp`; `BNS_XCTS_{regrid,syst_init,do_newton}.cpp` are removed (their code is on the
     binary base)
6. **Renamed types and functions:**
   * `NS_XCTS_BASE` -> `NS_XCTS_base`; `NS_XCTS_seq_driver` -> `NS_XCTS_sequence`
   * `setup_3d_BH_xcts` -> `BH_XCTS_setup_space`; `setup_3dns_xcts_functor` -> `NS_XCTS_setup_space(config,
     mass_fixing)`; `solve_NS_ISO_from_XCTS_config` -> `NS_XCTS_setup_from_isotropic`
   * `bco_utils::print_constant_space_resolution` -> `bco_utils::print_space_resolution`; the unused
     `bco_utils::set_arb_bounds` and `bco_utils::gen_shell_bound_radius` are removed (use `set_arb_boundsv3`)
   * `bco_utils::KadathPNOrbitalParams` is removed: use `bco_utils::pn_orbit` (`pn_orbit.hpp`)
   * NS_isotropic: `Solver`, `ns_isotropic_*_solver` -> `NS_isotropic_base`, `NS_isotropic_NOROT`,
     `NS_isotropic_UNIFORM_ROT`, `NS_isotropic_DIFF_ROT`; functors `launch_uniform_rot_solver`,
     `launch_diff_rot_solver`; drivers and solvers return `void` and throw (no `int` status codes)
   * `MargheritaTOV::solve_for_MADM` -> `solve_for_mass(M, mass_kind_t::ADM | BARYON)`, which returns
     `{above_maximum, max_mass, max_mass_rhoc}`, prints nothing and throws instead of exiting
7. **Changed signatures and interfaces:**
   * Binary drivers: `<SOLVER>_XCTS_solution_driver(bconfig, resolution, outputdir)` takes no companion fixing values;
     `<SOLVER>_XCTS_sequence<seq_t>(seqconfig, seq, resolution, outputdir)`; the XCTS `launch_*` functors are removed;
     new shared entry `FUKA_Solvers::solve_binary_config`. `NS_XCTS_binary_boost_driver` takes the binary config by
     reference and no companion index.
   * `FUKA_Solver_base`: `print_diagnostics` is `const`, `setup_syst()` is pure virtual, `do_newton` returns `void`;
     the constructors and I/O virtuals are protected. `FUKA_XCTS_Solver_base::checkpoint()` takes no argument,
     `check_max_iter_exceeded(bconfig, ite, conv, checkpoint_name, checkpoint)`.
   * `BNS_XCTS_base` (now on the new `FUKA_XCTS_Binary_base`) loses `h_cut`, `eos_file` and `eos_type`. Matter
     solvers implement `constraint_eos_function()`; `eos_density_pressure<eos_t>` is in `solver_utilities.hpp`.
   * `setup_ns_config_from_TOV` returns `TOV_setup{tov, star}`; `NS_XCTS_setup_space` and the isotropic setup return
     which star was set up (`tov_setup_star_t`).
   * The refinement hooks are virtual members of the solver bases (`make_space`, `layout_of_space`, `regrid`,
     `refinement_globals`, `excised_domains`, ...); a new XCTS solver must implement `excised_domains()` (pure
     virtual: the domains inside its horizons, none for a star).
   * Kadath core: `Ope_eq::compute()` replaces `action()` as the override point of custom operators; the Jacobian
     shortcuts of `System_of_eqs` are switched with `get_jacobian_shortcuts` / `set_jacobian_shortcuts`.
8. **No namespace-scope `using` directives in FUKA headers** (`FUKA_Config`, `FUKA_Config_Utils`, `FUKA_EOS`,
   `Margherita`, `FUKA_pyTools`; `EOS/EOS.hh` no longer injects `Kadath`). Codes that used these names unqualified
   (e.g. `kadath_config_boost<BIN_INFO>`, `BCO_PARAMS::RIN`, `Scalar` after including only FUKA headers) qualify them
   (`Kadath::FUKA_Config::...`) or add e.g. `using namespace Kadath; using namespace Kadath::FUKA_Config;` after
   their includes.
9. **Version macros:** `FUKA_VERSION_MAJOR`, `FUKA_VERSION_MINOR` and `FUKA_VERSION_PATCH` in
   `FUKA_Solvers/utilities/fuka_version.hpp` (generated by the build), for e.g.
   `#if defined(FUKA_VERSION_MAJOR) && FUKA_VERSION_MAJOR >= 3`; undefined means an older release. The `metadata`
   of new solutions records `fuka_version v3.0.0`.
10. **Converged file names.** Isolated solutions end in `.s<nshells>.r<res>` and binaries in `.q<q>.r<res>`,
    solutions of the eccentricity reduction in `.q<q>.o<ecc_omega>.a<adot>.r<res>`, e.g.
    * `NS_TOTAL_BC.togashi.madm.1.4.chi.0.0.09` -> `NS_UNIFORM_ROT.togashi.madm.1.4.chi.0.s0.r09` (the uniformly
      rotating NS stage is named `UNIFORM_ROT`)
    * `BH_TOTAL_BC.0.5.0.0.09` -> `BH_TOTAL_BC.0.5.0.s0.r09`
    * `BBH_ECC_RED.10.0.0.1.q1.0.0.09` ->
      `BBH_ECC_RED.10.0.0.1.q1.o<ecc_omega>.a<adot>.r09`

    Solutions of v2.x (including cached companion solutions in `COs/`) are not found by name and are solved again
    once; a binary solution whose companions have other shell counts is not reused. The stage `ecc_red`
    is always solved, with the `adot` and `ecc_omega` of the run's config, also when an earlier stage is reused. BNS
    names use the config's ADM masses for `Mtot` and `q`. The BH linear boost writes `BH_LINBOOST_<velx>_<vely>...`.
11. **Stage keys and controls:**
    * NS: the stage `total_bc` is now `uniform_rotation` (the old key is still read).
    * BH: new stage `linboost`.
    * BHNS has no `total` stage: an enabled `total` is ignored with a warning naming the supported stages. In every
      binary solver an unsupported stage is ignored with such a warning, and a config without any supported stage
      is an error (it used to report success without solving).
    * The control `delete_shift` is removed (it had no config key and did nothing).
    * New controls `refine` and `refined_layout` (the latter is written by the refinement; do not set it by hand),
      and the refinement settings in `sequence_settings` (see `codes/FUKA/README.md` §6).
    * `mb_fixed <value>` in the `ns` section fixes the baryonic mass instead of `madm`, now also for a new star.
    * `new_initial_data` is still read, for BNS data older than v2.3.
    * Every other config key, and the defaults `initial_resolution 9` and `solver_max_iterations 20`, are unchanged.
12. **Readers:** the resolution line `RES = [...]` is now `ORDERS = d0-3 (9,9,8) ...` (orders per range of
    domains); the NS_isotropic reader no longer prints GRV2 (see Behaviour changes). The usage examples of the
    readers name 3.0 files. The PythonTools readers have a new entry `vars['domain_resolutions']`, the orders
    `[N_r, N_theta, N_phi]` of every domain.
13. **Unchanged:** the exporter structs (`CFMS_{BH,NS,NS_ISO,BBH,BNS,BHNS}_Exporter`, `Exporter`) keep their names
    (only their header paths change, item 5), and the command lines of the solver and reader executables are the
    same.

### New Features
* **Adaptive refinement** (`refine on` in `sequence_controls`; BH, NS, NS_DIFFROT, BBH, BNS, BNS_headon, BHNS). The
  converged solution is refined (in a binary with a star, the last stage that solves hydrostatic equilibrium, before
  eccentricity reduction) from its own spectral tails and sampled Hamiltonian and momentum
  constraints, domain by domain (higher orders, split shells, added outer shells). Each pass is solved again and kept
  only if the constraints improve; it stops when nothing improves, or at a pass that does not fit in memory (the last
  accepted solution is written; `refine_memory_retry 1` retries such a pass with fewer steps instead). Binary runs refine their isolated companions first,
  start from their refined grids and print a memory estimate before the first binary solve. The sampled constraints
  leave out points inside an excision surface (each solver names its excised domains, `excised_domains()`), since a
  horizon can move outwards between passes. Settings in
  `sequence_settings`, log in `refinement_log.txt`, intermediate files in `refinement/`. See the Refinement section of
  `codes/FUKA/README.md`.
* **Sparse Newton solvers** for all ID codes when FUKA is built with MUMPS (optional, see `installation.md`). The
  Jacobian of each Newton step is assembled as a sparse matrix, so the solve no longer needs memory proportional to
  the square of the number of unknowns.
    * Default: Newton-Krylov. GMRES on the matrix-free Jacobian-vector product, preconditioned by MUMPS factors of an
      earlier Jacobian; the Jacobian is re-assembled only when the preconditioner no longer suffices (typically 1-2
      assemblies per stage).
    * `KADATH_LINSOLVE` selects the solver at run time: `krylov` (default with MUMPS), `mumps` (exact sparse Newton
      step every iteration) or `scalapack` (the dense solver of v2.4, the default without MUMPS).
    * Distributed MUMPS input: the column permutation is computed from a sample of large entries gathered on rank 0
      instead of the whole matrix, and later factorizations start from the previous permutation
      (`KADATH_MUMPS_INPUT=centralized` gathers the whole matrix).
    * MUMPS analysis by blocks of up to 8 rows of one equation component in one domain, which lowers the memory of
      rank 0 several times (`KADATH_MUMPS_BLOCKS`).
    * Out-of-core factors when memory is short, logged as `MUMPS: OUT-OF-CORE: insufficient memory ...`
      (`KADATH_MUMPS_OOC`, `KADATH_MUMPS_OOC_DIR`).
    * Large Jacobians: METIS and ParMETIS (and optionally PT-Scotch) built with 64-bit indices (see
      `installation.md`). With 32-bit orderings MUMPS stops with `INFOG(1) = -51` once the graph of A + A^T has more
      than 2^31 - 1 entries; FUKA then retries with MUMPS's internal AMF ordering.
    * Every variable, its values and defaults: `include/Linear_solvers/newton_linear_solve.hpp` and
      `codes/tests/newton_sparse/README.md`; the design: `include/Linear_solvers/newton_solvers_theory.md`.
    * Tested with MUMPS 5.9.2; tests in `codes/tests/newton_sparse`.
* **Faster Jacobian assembly** for every solver (also with ScaLAPACK): `do_col_J` only re-evaluates the definitions
  and operators that a column can change (linear operators, including the import matching of the binary spaces, act
  on the derivative only), and `do_JX` uses the same shortcuts.
* **Exporter-only library** (`-DKADATH_EXPORTER_ONLY=ON`) for evolution codes (e.g. the Einstein Toolkit's
  KadathThorn) and the PythonTools readers: no Newton solver, MPI, ScaLAPACK, MKL, MUMPS or orderings; it needs
  FFTW3, GSL, LAPACK and Boost headers. It defines `DEFAULT_KAD_MEM` (no memory pools, so exporters can interpolate
  on several threads) for the library and every code built against it; this replaces editing `include/memory.hpp`
  or setting `-DDEFAULT_KAD_MEM` by hand.
* **BH linear boost** as the stage `linboost` of the BH solver (see its README).
* **Fixed baryonic mass for new stars:** `mb_fixed <value>` now also sets up a new NS (NS, NS_DIFFROT,
  NS_isotropic): the TOV setup finds the star of that baryonic mass, also above the maximum TOV baryonic mass with
  spin (see Known limitations).
* **Shells inside a star in BNS:** BNS keeps `n_inner_shells` and `nshells` of its stars, as BHNS does, and binary
  stars with inner shells work in BNS and BHNS (the inner shells split the star's interior evenly).
* **Version macros** `FUKA_VERSION_MAJOR/MINOR/PATCH` (Upgrading item 9).
* New public headers: `Linear_solvers/{gmres,mumps_solver,newton_linear_solve,sparse_triplets,weighted_matching}.hpp`,
  `space_orders.hpp` (per-domain orders of the spaces), `Configurator/atomic_file.hpp`,
  `FUKA_Solvers/FUKA_XCTS_Solver_base.hpp`, `FUKA_Solvers/FUKA_XCTS_Binary_base.hpp`, `FUKA_Solvers/utilities/binary/*`,
  `FUKA_Solvers/utilities/refinement/*`, `FUKA_Solvers/utilities/solver/{fuka_main,collective_error,
  isolated_solution,solution_snapshot}.hpp` and `FUKA_Solvers/utilities/sequences/sequence_config.hpp`. New EOS function
  `EOS<...>::rho_max()` (largest density of the EOS, `FUKA_EOS_Wrapper.hh`).
* Unit tests of the solver utilities, the refinement layouts and the PN orbit in `codes/tests/fuka_solvers`.
* **Faster point evaluation** (`Base_spectral::summation`, used by `Scalar::val_point`, the exporters, the Python
  readers and solution import): no index bookkeeping or coefficient copies, and the 1d basis values at a point are
  cached per thread. Same operations in the same order, so the results are bit-identical; the exporters run 6-8
  times faster. Contributed by Erik Schnetter (issue #17).

### Behaviour changes
* **Errors.** Every code's `main` runs through `run_fuka_main`.
    * A failure all ranks detect together (`Collective_error`, a `std::runtime_error`: a missing or unreadable config
      file, a missing solution `.info` / `.dat`, an unknown EOS type or an invalid EOS parameter file, a missing
      command-line argument, more than one sequence parameter, a config without a supported stage, a separation too
      small for the masses, an even or too small resolution, a Newton iteration limit, a non-finite Newton residual, a
      star above the maximum TOV mass without a rotating stage) prints one `Error: <message>` line; every rank finalizes
      and the code exits with `EXIT_FAILURE`.
    * Any other error prints `Error on rank <r>: <message>` and ends all ranks through `MPI_Abort(EXIT_FAILURE)`.
      Ranks other than 0 stay silent in a normal run, but their fatal errors are printed (through a saved copy of
      stderr).
    * At the iteration limit the termination checkpoint `<stage>_termination_chkpt.<...>.info/.dat` is always written
      (with more than one rank it was usually lost) and the message names it and the precision reached.
    * The `std::_Exit` and SIGABRT exits of the solvers, drivers and the EOS parameter-file parser are gone.
      Unknown `KADATH_*` values and a failed sparse solve (every configuration of the MUMPS retry ladder) throw on
      every rank.
* **Newton output.** Each Newton step prints the backend it used and the peak memory per rank, per node and in total
  (`Memory high-water mark (VmHWM)`). A diverging Newton iteration (non-finite residual, or one growing by more than
  1e6 over the largest residual of the system) stops with a message instead of trying the MUMPS fallback
  configurations. A singular Jacobian is reported as `Jacobian is singular!` with every backend. Each MUMPS solve
  prints one block, and every regrid and refinement pass prints one table of the domain layout.
* **FFTW plans** are made with `FFTW_ESTIMATE` instead of `FFTW_MEASURE`, so all ranks compute identical
  transforms (run a job on nodes of one CPU type). Transform timings are unchanged.
* **Resolutions.**
    * Every resolution step and every order the refinement chooses follows the ladder 9, 11, 13, 17, 21, 25, 33
      (`N_phi` one below), whose sizes FFTW3 transforms well.
    * An even `res`, or one below 5, is rejected up front ("the resolution must be odd"): Kadath needs odd numbers of
      points in r and theta. An odd `res` that FFTW3 does not admit (e.g. 15, 23) stops the run at its regrid with
      an error naming the allowed orders. The NS_isotropic drivers step to the next admissible order.
* **Same-resolution regrid.** A star solved at a single resolution (NS, NS_DIFFROT, and the stars of BNS / BHNS) is
  regridded once at that resolution in the last stage and solved on the fitted space, with its outer radius `R_OUT`
  at the golden ratio times the stellar radius. In v2.4 NS_DIFFROT and the BNS stars discarded this regrid and kept
  `R_OUT` = 2 times the radius (they now take 2-3 more Newton iterations); NS and the BHNS stars regridded with
  `R_OUT` = 1.5 times the radius. Globals move within the res-9 truncation. BNS `TOTAL` / `HEADON` fit the same way.
  Runs with a resolution step are unchanged.
* **Stars near and above the maximum TOV mass** (`M_TOV`; for `mb_fixed`, the maximum baryonic mass):
    * A star above 0.99 `M_TOV`, including targets just below `M_TOV`, is set up below it: at 0.99 times the mass
      of the star with 0.99 times the central density of the maximum-mass star, whose radius sets the domain radii.
      It is spun up there, and the mass is raised to the target in the last stage. Before, the setup used a star at
      `M_TOV`, where the static solve is ill-conditioned: SFHo, APR4 and BHBlp stars above `M_TOV`, and APR4 at
      0.999 `M_TOV`, now converge.
    * The TOV mass scan stays inside the EOS table (beyond it the masses are not physical).
    * The final resolution of such a star is at least 11 (a lower `res` is raised, with a note). A star requested
      without a resolution step above 9 is set up at resolution 9 and steps to the requested one (with a note).
    * Stars below 0.99 `M_TOV`, and stars requested with a resolution step to 11 or more, are unchanged.
    * NS_isotropic uses the same setup at 0.99 `M_TOV`.
* **Binaries.**
    * One resolution-stepping rule for BBH, BNS and BHNS: the resolution is stepped up, and refined with `refine on`,
      after the stages that solve hydrostatic equilibrium (BNS `total` / `headon`, BHNS `total_bc`; BBH its last
      stage). The later stages (BNS `total_bc`, `ecc_red`; BHNS `ecc_red`) only rescale the matter and are solved on
      that final grid. Without such a stage a BNS or BHNS run stops with an error if the resolution has steps left,
      and skips the refinement with a warning (before, the last enabled stage stepped, or the step was skipped
      silently). Other stages, e.g. `ecc_red`, are never refined, even when they are the only stage run, and neither
      is a boosted NS (`binary_boost`). Unchanged for the standard stage sets, except that the refinement now runs
      before `ecc_red`.
    * BNS and BHNS use the BBH rule for the uniform regrid (`REXT = 2 DIST`, minimal shell width).
    * `refine on` together with a star with `n_inner_shells > 0` (BNS, BHNS) is rejected at start-up with one error
      message (before, it solved every stage and then aborted).
    * BHNS takes its companions' parameters after the isolated hole and star updated their radii (as BBH and BNS
      do); results move within the res-9 truncation.
    * BHNS: the initial guess has zero shift inside the horizon; the stored `hc` and `nc` of the star are the binary
      values; the hole's `mch` is updated for a fixed spin frequency or corotation, as in BBH (the file name, which
      carries `mch`, can then differ from v2.4).
    * BNS / BHNS: the ADM momentum integrands carry 1 / (8 pi G), so the printed `Padm` is the ADM momentum (the
      force-balance rows are the same equations rescaled).
    * BNS and BHNS always construct their stars with the 3D XCTS solver; `use_iso_solver` in a binary config is
      ignored.
    * BNS single runs create `outputdir`.
    * Intermediate regrid and refinement-setup `.info` files record the user's full stage set, so a restart from one
      solves all stages.
    * BNS with unequal stars: each star's stored radii (`rin`, `rmid`) are its own. v2.4 binary files recorded the
      second star's radii under the first star and kept the second star's setup radii, and `initbin.info` stored `q`
      as m2 / m1 (the solution and the file names were not affected).
* **PN orbit of the eccentricity reduction.** The estimates of `ecc_omega` and `adot`, used when one of them is not set
  or `use_pn` is on, are 3.5PN with spin-orbit, spin-squared and cubic-in-spin terms (before: the frequency to 3PN and
  the radial velocity to relative 1PN, without spins). They are evaluated at the separation that reproduces the ADM
  angular momentum of the preceding stage instead of the coordinate distance, once per run. ECC_RED solutions with
  estimated orbits therefore have another `ecc_omega` and `adot` than in v2.x; a given pair is used as before.
  `global_omega` of a new setup starts from the same formula at `distance`. The estimate is a start value and does not
  replace iterative eccentricity reduction. See `include/FUKA_Solvers/utilities/pn_orbit_theory.md`.
* **Centre of mass in eccentricity reduction.** The radial expansion `adot * r` is now measured from the centre of
  mass `(-com, comy)` instead of its mirror image `(-com, -comy)`. ECC_RED solutions have the same spacetime (fields
  agree within the solver tolerance; `com` changes at order `adot^2`), but the stored `comy` moves by about
  `-2 adot com / Omega` (0.02 M for a q = 0.25 BBH, 0.08 M for a q = 0.5 BHNS) and is now the centre of mass.
  Scripts that read `comy` from v2.x ECC_RED files see the old value.
* **Exporter origin.** All binary exporters (`CFMS_*_Exporter`, `export_*`) put the evolution origin at the centre
  of mass: the evolution point (x, y, z) is the Kadath point (x - com, y + comy, z). Before, the y shift had the
  wrong sign in the BBH, BNS and BHNS `CFMS_*_Exporter` and in `export_bbh` / `export_bhns`, and `export_bns` had no
  y shift. Star and puncture positions of new BNS / BHNS evolutions therefore differ from v2.x data by `2 comy` in y
  (by `comy` for data written with `export_bns`); x is unchanged.

  **BBH in v2.x** (`CFMS_BBH_Exporter`, used by PythonTools and the Einstein Toolkit importer's `BBH` path) shifted
  only its excision test: outside the holes it evaluated the solution at the unshifted point, so the evolution origin
  was the Kadath origin, `com` away from the centre of mass, while the regions filled inside the horizons were
  centred at the shifted horizon positions. For unequal masses (`com` comparable to the horizon radii) the filled
  regions were therefore not at the horizons of the solution. Equal-mass BBH (`com` about 0) were not affected. The
  effect on evolutions of v2.x unequal-mass BBH data is untested.
* **BNS reader** (also BNS_headon): the ADM linear momentum has the 1 / (8 pi G) factor, `A-COMx` has the sign
  convention of `COMx`, and the orbital rotation field `Morb` is taken about the centre of mass (it lacked the
  `comy` term), as in the solver and the BBH / BHNS readers.
* `NS_isotropic` reader: the GRV2 virial identity is no longer printed (its integrand mixed rescaled matter sources
  with unrescaled field terms and was not the GRV2 residual); the energy density of the angular momentum integral
  matches the solver (`E = W^2 p h - p delta` in the rescaled variables).

### Bug Fixes
* `-f`, `x f`, `n f` and `f / x` of a field `f` whose derivatives were already computed kept the derivatives of `f`, so
  a later derivative of the scaled field was wrong.
* Copying a `Space_bin_bh` with different numbers of shells around the two holes left domains uninitialised or
  crashed.
* Boosted NS stage: the source of the lapse equation had one pressure term too many (`4 p` instead of `3 p` in the
  stress trace), which lowered the central lapse of a 1.4 solar mass star by 2.7 % and raised its Komar mass by 4 %.
  Boosted stars are only used for the initial guess of binaries.
* Boosted NS stage (BNS companion stars): the unknown `Hscale` was not initialized, so every rank started
  Newton from its own value, and runs over several nodes could hang. It now starts at 0. The parallel Newton solver
  also compares the residual of every equation across ranks at each iteration and stops with a report of the
  differing equations and unknowns instead of hanging.
* `FFTW_MEASURE` could choose different plans per rank, so residuals differed at round-off level between ranks and
  the rank consistency check stopped healthy solves (fixed by `FFTW_ESTIMATE`, see above).
* Solutions, checkpoints and config files are written atomically (temporary file, `fsync`, rename). Ranks on other
  nodes could read a partly written regrid file and abort with `std::bad_alloc`.
* `Lorene_Table` stops with an error naming the file when no EOS entries are read, instead of corrupting the table
  sizes.
* Build: when single-precision FFTW was installed, the old `FindFFTW.cmake` linked it instead of `libfftw3`, so the
  `fftw_*` calls went to MKL's FFTW3 wrappers, which return no plan for the transforms Kadath uses, and every solve
  started from NaN. The FFTW plan setup now throws when a plan cannot be created, and `cmake` checks the transforms
  with the final link line.
* Binary solutions with holes are reused again (shell counts were compared wrongly); `set_arb_boundsv3` lacked the
  inner radii of stars with inner shells; `BCO_INFO` has a virtual destructor; `delete []` for arrays; the second
  star's shell count of `Space_bin_ns`; a bound check in `xx_to_ders`; a sign in the Galerkin basis; `Ope_mode` for
  a zero target value.

### Build
* Dependencies are found once, in `Cmake/KadathDependencies.cmake`, and collected in imported targets with one link
  order (MUMPS, GSL, FFTW3, GRHayL, ScaLAPACK/LAPACK or MKL, MPI). MPI, GSL, Boost and LAPACK are found by CMake's
  own modules; MKL by its CMake package (`MKLConfig.cmake`, oneMKL 2021.3 or newer), otherwise ScaLAPACK + LAPACK
  is used or the link line is given in `Cmake/CMakeLocal.cmake`. `cmake` checks that the FFTW3 transforms work with
  the final link line.
* The library build records its dependencies in `$HOME_KADATH/lib/cmake/Kadath`; the codes reuse them
  (`Cmake/CMakeExec.cmake`, `find_package(Kadath)`), so library and codes always agree. CMake 3.16 or newer.
* Static MUMPS: the orderings from `METIS_ROOT`, `PARMETIS_ROOT`, `SCOTCH_ROOT`, the Fortran runtime from CMake's
  Fortran detection or `KADATH_FORTRAN_RUNTIME`; `gfortran` is no longer linked for a shared MUMPS.
* `GSL_INCLUDE_DIR` is searched for (or set) when `GSL_LIBRARIES` is given.
* New library options: `-DMUMPS=ON|OFF` with `MUMPS_ROOT` (default ON; used when MUMPS is found);
  `-DKADATH_LINALG=MKL|SCALAPACK`, `-DKADATH_MKL_THREADING`, `-DKADATH_MKL_MPI`; `-DKADATH_SKIP_FFTW_CHECK=ON` skips the
  FFTW3 link check (see `installation.md`).
* `build_release/compile` passes its arguments to `cmake` (e.g. `. compile -DKADATH_EXPORTER_ONLY=ON`).
* `Cmake/CMakeLocal.cmake.example`, exporter-only library, sequential library removed: see above.

### CI
* `.hpc_ci_runs/compare_ci_runs.py` compares the `.info` files of a new tree with a reference tree to a relative
  tolerance. A file fails when a parameter differs, is NaN in one tree only, or is missing from the new file, and
  when it has no partner in the other tree; `--map-v2` maps v2.x file names for the comparison with a v2.4.5 tree.
* New runs: `ns_third_run` (an APR4 star above `M_TOV`) and a third NS_DIFFROT run (a uniformly rotating star).
* The reference tree is regenerated as v3.0.0 (see `.hpc_ci_runs/README.md`).

### Documentation
* READMEs for NS_DIFFROT, NS_isotropic, BNS_headon, `.hpc_ci_runs`, `codes/tests/newton_sparse` and
  `codes/tests/fuka_solvers`; the FUKA README sections on errors, Newton solvers / memory / number of nodes and
  refinement; `installation.md` sections on MUMPS, FFTW plans, the exporter-only library and `CMakeLocal.cmake`.
* Implementation references: `include/Linear_solvers/newton_solvers_theory.md` (Newton, MUMPS, Newton-Krylov),
  `include/FUKA_Solvers/utilities/grid_layout_theory.md` (domains, orders, regrids, stars above `M_TOV`),
  `include/FUKA_Solvers/utilities/refinement_theory.md` (adaptive refinement) and
  `include/FUKA_Solvers/utilities/pn_orbit_theory.md` (PN orbit of the eccentricity reduction).

### Known limitations
* A rotating star very close to the maximum mass for its spin may converge at one resolution and not the next: the
  maximum moves with resolution. Togashi `madm` 2.42 at `chi` 0.52 converges at resolution 11 (maximum 2.4203) but
  not at 13 or 17 (maximum 2.414-2.417); `mb_fixed` at that star's baryonic mass behaves the same. Keep such stars
  a few 1e-3 below the maximum for their spin.
* Refinement does not run in NS_isotropic, and not for BNS / BHNS stars with `n_inner_shells > 0` (rejected, see
  Behaviour changes).

## v2.4.5
### Bug Fixes
* The top theta coefficient of axisymmetric (m = 0) `COS_EVEN` fields is no longer an
  unknown or a condition of `System_of_eqs` ([#14](https://github.com/FUKA-ID/fuka/issues/14)).
  Its theta derivative vanishes at every collocation point, so the mode is in the kernel of
  the discrete Laplacian and was set by aliased source terms. This affected rotating and
  high-spin ID.
    * Applies to the spherical (`Domain_nucleus`, `Domain_shell`, `Domain_compact`), adapted,
      polar and adapted polar domains, including the surface mapping of adapted domains.
      Other upstream Kadath domain families are unchanged.
    * Each `COS_EVEN` m = 0 field has one fewer theta mode per domain, so solutions differ
      from v2.4.4 at the level of the removed coefficient (round-off for non-rotating
      objects).
    * The mode is removed from the variables at the start of every Newton step, so
      solutions from earlier versions still load and resume.
    * The point-based matching `System_of_eqs::add_eq_matching_non_std` does not account
      for the removed mode on shells. FUKA does not use it.

## v2.4
### New Features
* Metadata related to FUKA version, commit, and build date is now part of
  the INFO file for each solution.

## v2.3
### Removed Features
* FUKAv1 Codes have been removed.
    * FUKA solvers are now stored in `codes/FUKA`
### New Features
* More robust algorithm for determining grid structure for BHNS and BBH systems
* Added support for GRHaYLEOS
    * Needs to be installed separately and the base root set as GRHAYL_ROOT environment variable
    * FUKA needs to be compiled with GRHAYL_EOS macro defined, e.g.
    `cmake -DCMAKE_BUILD_TYPE=Release -DGRHAYL_EOS=ON ..`
    * GRHaYLEOS support enables native support for stellar collapse 3D tables
* (beta) Multi-threaded support for **export only**
    * `include/memory.hpp`: Need to define `#define DEFAULT_KAD_MEM` (since v3.0.0: build the library with
      `-DKADATH_EXPORTER_ONLY=ON` instead; do not define it by hand)
### Solvers in development
* (beta) Support for differentially rotating neutron star solutions in XCTS coordinates
* (beta) Support for differentially rotating neutron star solutions in Quasi-isotropic coordinates
* (alpha) Head-on initial data for BNS and BHNS
    * Black holes can be boosted

## v2.2
* With this release, user demanded shells around compact objects have been removed.
In its place is a significantly more robust solution
which determines an optimal configuration of spherical grids around each compact object in binary spaces.
* A minimal Config file has been introduced and is now the default for all solvers. In this way the user is only
concerned with the parameters necessary to generate initial data.
    * The "full" Config file must still be used for the ID solutions
    * The "full" Config file can be obtained by running `solve full` if desired for a new sequence
* (Beta) A 1D sequences are now supported such that a series of initial data solutions can be automated

## v2.1
This release includes a rewrite and reorganization of the Python readers for FUKA initial data among many bug fixes and quality of life changes.
The old python readers have thus been removed from the solvers and are now centrally located in the [codes/PythonTools](https://github.com/FUKA-ID/fuka/tree/fuka/codes/PythonTools) directory.

Along side of the FUKAv2.1 release is the official inclusion of the thorns to import FUKA initial data into the Einstein Toolkit - [ticket](https://bitbucket.org/einsteintoolkit/tickets/issues/2692/inclusion-of-fuka-importer-thorns). Please note the import thorns are not activated by default due to the need for Boost libraries.  For an example thorn to provide Boost libraries within the Einstein Toolkit, see [https://github.com/dradice/Boost](https://github.com/dradice/Boost).

## v2.0
The release of FUKAv2 is considerable step forward in reliable generation of extremal spinning, asymmetric
binary initial data using the KADATH spectral software.  The v2 solvers aim to maximize convergence by using super-imposed
isolated solutions to setup the initial guess for binary ID.  Additionally, v2 aims to automate the generation of ID by minimizing
the workflow for the user.  Finally, v2 allows quite for considerable flexibility in setting up the config file to make ID generation
as efficient as possible within the KADATH framework including reusing previously solved implicit isolated solutions.  For more details,
please see the documentation in the [FUKA](https://github.com/FUKA-ID/fuka/tree/fuka/codes/FUKA).

  - FUKAv1 Specific: There have been some core changes to various utilities used when constructing ID that have required some refactoring of the v1 solvers.  Spot testing has been done to ensure these codes function as originally intended - however - these codes, overall, remain unchanged.

## v1.0
The first release of the FUKA codes were released in 2021 alongside the code paper which can be found here https://arxiv.org/abs/2103.09911

The original codes can be found in [FUKAv1](https://github.com/FUKA-ID/fuka/tree/v2.2/codes/FUKAv1_Solvers) (removed after v2.2) and exist primarily
for historical purposes and should not be used by new users.  However, those that wish to develop more complicated codes within
KADATH may find them useful as their structure is less abstract.

**NOTE: After the v2.0 release, these codes are no longer modified or maintained.**