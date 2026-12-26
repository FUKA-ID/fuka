# HPC CI runs

Regression runs of the FUKA solvers on an HPC system (SLURM), compared with a reference tree of earlier results.

| file | purpose |
|---|---|
| `generate_ci_runs.sh` | writes the CI runs of every solver (first and second run; NS and NS_DIFFROT also a third: NS an APR4 star above M_TOV, NS_DIFFROT a uniformly rotating Togashi star) under `$HOME_KADATH/.hpc_ci_runs/CIs/<SOLVER>/` and submits them (`slurm_submission_template.sh`, `env_template.sh`) |
| `compare_ci_runs.py` | compares the `.info` files of a new tree with a reference tree |

## Comparing with the reference

```
python3 compare_ci_runs.py CIs <reference_tree> [--tol 1e-6] [--atol 0] [--map-v2] [--out report.md]
```

Python 3.9 or newer. Every `.info` file is paired with the file of the same relative path in the other tree and the
numerical parameters of its object sections (`bh`, `ns`, `binary`, `bh1`, ...) are compared to the relative
tolerance; the sections `fields`, `stages`, `sequence_controls`, `sequence_settings`, `metadata` and
`differential_rotation` are skipped. The exit code is the number of failed files. A file fails when a parameter
differs by more than the tolerance or is NaN in one tree only, when it has no partner in the other tree (a solution
that is new, renamed or no longer written), when it lacks a numerical parameter of its reference (a parameter the new
file has in addition is fine), when the pair has no numerical parameter in common, or when neither tree has a
`.info` file.

## Regenerating the reference tree for a new major version

Converged file names changed in v3.0.0: isolated solutions end in `.s<nshells>.r<res>` (was `.<nshells>.<res>`),
binaries in `.q<q>.r<res>` (was `.q<q>.<nshells1>.<nshells2>.<res>`), and there is no `converged_` prefix. `ECC_RED`
names also carry the orbit (`.o<ecc_omega>.a<adot>` before `.r<res>`). When it pairs files, the comparison ignores this
orbit and the orbital frequency in the names of boosted companions (`BIN_BOOST_<distance>_<global_omega>`). Without
`--map-v2` a v3 tree has no partner in a v2.x reference. To make the v3.0.0 reference tree:

1. Build the library and the solvers at the release commit and run `generate_ci_runs.sh`; wait for all runs.
2. Check the new tree against the v2.4.5 reference with the one-off name mapping:
   `python3 compare_ci_runs.py CIs <v2.4.5_tree> --map-v2 --out v3_vs_v2.4.5.md`.
   Every pair must be `ok`, except the solutions whose change the 3.0.0 release notes document (e.g. stars solved
   at a single resolution, whose outer radius is now fitted at the golden ratio; the BHNS companion radii; `ecc_omega`, `adot` and
   the quantities that follow from them in ECC_RED solutions, whose PN estimate is new; `comy` of ECC_RED solutions,
   now the centre of mass; stars near or above `M_TOV`): check each such row against the documented size of the
   change. A row "no reference" or "missing in the new tree" is a solution only one version
   writes (e.g. a stage or resolution step that was added or removed), a row "missing in the new file" a parameter
   only v2.x writes; check each such row by hand.
3. Keep the new tree as the v3.0.0 reference (version scheme as for v2.4.5) and compare later runs with it without
   `--map-v2`.
