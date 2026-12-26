# fuka_solvers tests

Unit and integration tests of the FUKA solver utilities (`include/FUKA_Solvers/utilities`) and of the domain layouts
of the adaptive refinement, and of the field operations of the library they rely on. Each test is a standalone
executable that prints `PASS` / `FAIL` per check and returns 0 on success and 1 on failure. Design of what is tested: `include/FUKA_Solvers/utilities/grid_layout_theory.md` and
`include/FUKA_Solvers/utilities/refinement_theory.md`.

| Test | Ranks | Checks |
|---|---|---|
| `test_refinement_layout` | 1 | isolated layouts: the layout of a BH space, fields carried over to higher orders, split shells, an added outer shell and per-domain orders, save / load of a per-domain space, the angular and radial rules of the refinement, the resolution floor of a space and the FFTW3 admissibility of orders |
| `test_tov_setup` | 1 | TOV setup of a new star (`setup_ns_config_from_TOV`): a star fixed by its baryonic mass, the setup star of a mass near or above the maximum TOV mass, and the odd-resolution check of resolution sequences (reads `APR4.lorene` and `gam2.polytrope` from the EOS directory) |
| `test_solution_snapshot` | any | revert snapshot of a solution (isolated BH): take it, load a regridded solution, restore, and check space, fields and config; takes an optional scratch directory |
| `test_collective_errors` | any | failures every rank detects end as one `Collective_error`: non-finite Newton residual, iteration limit (termination checkpoint written first), failures inside `run_on_root` / `run_on_every_rank` |
| `test_bin_bh_layout` | any | `Space_bin_bh` with per-domain orders: constructors, save / load, rejected inconsistent orders, a Laplace problem on an import-matched layout, layout rebuild and field transfer, binary refinement on synthetic spectra, sampled constraints, copies with unequal numbers of shells around the holes |
| `test_bin_ns_layout` | any | the same for `Space_bin_ns` (with and without shells inside a star), adapted surfaces, the initial binary layout from isolated stars, binary configs keeping the stars' shell counts |
| `test_bco_sequence` | 1 | mass and spin fixing values of compact objects (`bco_sequence.hpp`): BH and NS defaults, `<key>_fixed` entries, a mass or spin fixed twice or not at all, binary companions, a sequence converted from `Parameter_sequence` and its printout |
| `test_rotation_law` | 1 | differential rotation laws (`rotation_law_theory.md`): the uryu8 profile (ratios, maximum, derivative, first integral against quadrature and its elementary form), the derivative of the integral, its operators on a field against the law written out and finite differences, uniform limit, laws read from a config and their errors |
| `test_scaled_derivatives` | 1 | derivatives of `-f`, `x f`, `n f` and `f / x` (constant factor) taken after those of `f`: the scaled field must not keep the derivatives of `f` |
| `test_pn_orbit` | 1 | PN orbit of a binary (`pn_orbit.hpp`): reference values, leading orders, exchange of the objects, scaling with the mass, separation matched to an ADM angular momentum (theory: `include/FUKA_Solvers/utilities/pn_orbit_theory.md`) |
| `test_bhns_layout` | any | the same for `Space_bhns`, including the star nucleus following its adapted pair |

## Build and run

```bash
# library first, then
cd $HOME_KADATH/codes/tests/fuka_solvers && . compile
cd bin/Release
mpirun -np 1 ./test_refinement_layout
mpirun -np 1 ./test_tov_setup
mpirun -np 1 ./test_bco_sequence
mpirun -np 1 ./test_rotation_law
mpirun -np 1 ./test_scaled_derivatives
mpirun -np 1 ./test_pn_orbit
for t in test_solution_snapshot test_collective_errors test_bin_bh_layout test_bin_ns_layout test_bhns_layout; do
    mpirun -np 2 ./$t
done
```

On a cluster, run them inside a job, not on a login node.
