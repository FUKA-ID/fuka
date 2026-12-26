\page gridlayouttheory Grid layout: domains, spectral orders and regrids
# Grid layout: domains, spectral orders and regrids

This is the implementation reference for how FUKA 3.0.0 lays out its spectral domains. It covers:

- the orders of each domain and the counts FFTW admits;
- how domains with different orders are matched;
- the domain layout of every solver;
- the regrids: resolution steps, the uniform regrid, the raised-layout regrid and the same-resolution regrid;
- the setup of stars above the maximum TOV mass;
- the layout tables the codes print.

It is written for developers and for users who want to know what a run does and why.

Related documents:

- [refinement_theory.md](refinement_theory.md) (sister document) explains how the adaptive refinement chooses,
  judges and stops changing these layouts.
- [newton_solvers_theory.md](../../Linear_solvers/newton_solvers_theory.md) describes the Newton, MUMPS and
  Newton-Krylov solvers. The cost and memory of a layout (§1.5) enter through them.
- `codes/FUKA/README.md` §6 is the user guide (§5 for memory and the number of nodes).

Equations cite an arXiv ID and equation number, or are marked "derived" and derived here. Section [8](#8-bibliography)
lists the sources. Notation follows the code: `N_r`, `N_theta`, `N_phi` are the numbers of collocation points in a
domain's three directions; `res` is the resolution of a config; "order" means a number of points.

## 1. Spectral orders per domain

### 1.1 Bases and collocation points

FUKA solves on Kadath spaces: a set of domains, each with its own spectral expansion (arXiv:0909.1228 Secs. 2-3).

**Spherical domains** (nucleus, shells, adapted shells, compactified domain; arXiv:0909.1228 Sec. 3.2.1):

- Radius: Chebyshev polynomials on Gauss-Lobatto points. The nucleus uses one parity only, which makes the fields
  regular at the origin.
- Theta: cosines or sines of a parity set by the field's symmetry and by m.
- Phi: a Fourier series on the `N_phi` equidistant points `phi_i = 2 pi i / N_phi`.

**Bispheric domains** (arXiv:0909.1228 Sec. 3.2.2):

- chi and eta: Chebyshev polynomials.
- phi: cosines for symmetric fields and sines for antisymmetric ones. The phi points include both ends of
  `[0, pi]`, so phi is not periodic here.

**Why domains are placed at surfaces.** For a C-infinity function the interpolant converges faster than any power of
the order. For a function that is not smooth, convergence drops to a power law, and a discontinuity gives the Gibbs
phenomenon (arXiv:0909.1228 Sec. 3.1). The remedy is to put the domain boundaries on the non-smooth surfaces (a
stellar surface, an excision surface), so that every field is smooth inside each domain (arXiv:0909.1228 Sec. 2.1;
LORENE, arXiv:astro-ph/9803086). FUKA's adapted domains do exactly this.

### 1.2 Point counts FFTW admits (derived)

Kadath computes coefficients with FFTW3 real transforms:

- The Chebyshev and cosine transforms of `n` points (`coef_1d_cheb`, `coef_1d_cos` in
  `include/implementation/coef_1d.cpp`) fold the data into a real-to-halfcomplex transform of length `n - 1`.
- The Fourier transform in a periodic phi has length `N_phi`.

The FFTW manual (section "Real-to-Real Transforms") states that FFTW is generally best at sizes of the form
`2^a 3^b 5^c 7^d 11^e 13^f` with `e + f` equal to 0 or 1. For the cosine-type transform (REDFT00) it is `n - 1` that
should factor this way. FUKA's check (`bco_utils`) restricts this further to the primes 2, 3 and 5. Kadath's folding
also needs parity: `coef_1d_cheb` / `coef_1d_cos` fold `n` points around `(n - 1) / 2` and assume an odd `n`, and the
cos/sin phi transform (`coef_1d_cossin`) assumes an even `N_phi`. Hence the rule, implemented in
`bco_utils::admissible_points` (`include/bco_utilities.hpp`):

    non-periodic direction (r, theta, all bispheric directions):  n odd,       n - 1 = 2^a 3^b 5^c
    periodic phi of spherical domains:                            N_phi even,  N_phi = 2^a 3^b 5^c

The helper `fftw_friendly(m)` tests that `m` has no prime factor other than 2, 3 and 5.

> **Why parity matters.** For an even `n` (e.g. 10, where 9 = 3^2 passes the factorisation test) the folded
> Chebyshev / cosine transform of length 9 leaves one entry of the FFTW buffer unset, so the coefficients are wrong
> at O(1) (a replay of `coef_1d_cheb` on a known polynomial gave errors of 0.27-0.50), and with `N_phi = 9` the Fourier
> transform drops the m = 4 sine. Nothing would fail visibly: the solve would run on wrong spectra. FUKA therefore
> rejects an even `res` (and one below 5) up front: `require_odd_resolution` (`utilities/sequences`) throws a
> `Collective_error`, "the resolution must be odd and at least 5", from the check of the resolution sequence
> (`verify_resolution_sequence`, every solver) and again at every regrid. `admissible_points` rejects even
> non-periodic counts and odd periodic ones as well. Refinement never produces even orders.

### 1.3 The resolution ladder

Every order that FUKA chooses itself comes from one list, `bco_utils::approved_resolutions`:

    9, 11, 13, 17, 21, 25, 33        (N_r, N_theta, bispheric directions)
    N_phi = ladder - 1 in spherical domains: 8, 10, 12, 16, 20, 24, 32

Every entry satisfies §1.2:

- `n - 1` is 8, 10, 12, 16, 20, 24, 32, all of the form `2^a 3^b 5^c`;
- `n - 1` is also the `N_phi` of a spherical domain.

The rule admits other counts too (e.g. 19, 31, 37). No recorded run asked for them, so the ladder is kept short.
`smallest_order = 7` is the smallest order the refinement considers, below the ladder.

The ladder is used in the following places:

- `bco_utils::next_resolution(res, cap)` returns the smallest ladder order above `res` that is at most `cap`.
  Without one it returns `res`.
- Resolution sequences (`init_res` to `final_res`) step with `step_resolution`
  (`utilities/solver/solver_utilities.hpp`). Each step goes from the measured floor of the current space to the next
  ladder order not above `final_res`; if there is none, it goes to `final_res` itself, which may be off the ladder
  (`final_res 23` steps 21 to 23, and the regrid check then stops the run, since 22 is not admissible).
- A refinement cap that is not on the ladder (e.g. `max_resolution 23`) stops at the largest ladder order below it.
- Every regrid of the XCTS solvers calls `FUKA_XCTS_Solver_base::require_admissible_resolution`. It throws a
  `Collective_error` (every rank checks the same config) for an even `res` (`require_odd_resolution`, above) and,
  naming the ladder, if `res` (or `res - 1` for phi) is not admissible.
- A refinement starting from a layout off the ladder (e.g. a user's `res 15`, whose `N_phi` 14 is not admissible)
  prints a warning. The refinement moves such a domain onto the ladder only if it refines it.
- A refinement that would make an admissible layout inadmissible throws `std::logic_error`
  (`require_admissible_refinement`).

The caps (refinement settings, refinement_theory.md §11) are:

| cap | default | applies to |
|---|---|---|
| `max_resolution` | 25 | every refined order |
| `max_angular_resolution` | 25 | `N_theta`; `N_phi` is one below |
| `max_shell_resolution` | 17 | radial order of a shell; a shell that needs more is split (§1.6) |
| `refine_strict_from` | 17 | also the cap of Gibbs-limited angular groups and of a star's interior shell |

### 1.4 Per-domain orders and their constraints

These spaces take a `std::vector<Dim_array>` with the orders of each domain:

- `Space_adapted_bh`, `Space_spheric_adapted`;
- `Space_bin_bh`, `Space_bin_ns`, `Space_bhns`.

`include/space_orders.hpp` holds the rules that every constructor checks (`std::invalid_argument` otherwise):

- `check_orders_per_domain`: one `Dim_array` per domain, of the space's dimension.
- `check_surface_pair_orders`: the two domains on either side of an adapted surface (the star's surface, or the
  horizon of a hole) must have the same angular orders. The surface `r(theta, phi)` is one set of unknowns that both
  domains share (`affecte_coef_to_variable_domains`).
- `check_bispheric_orders`: the 5 bispheric domains (`bispheric_domains = 5`) share their orders, with
  `N_chi = N_eta`. Independent orders in these two directions gave NaN solutions in tests.
- `binary_uniform_orders(n_object1, n_object2, n_outer, nr)` gives the uniform layout of a binary space:
  - `(nr, nr, nr - 1)` in spherical domains;
  - `(nr, nr, nr)` in bispheric domains, whose phi is not periodic.
- `is_concentric_interface` and `radial_neighbour` tell which interfaces are concentric spheres. Only those may
  differ in angular orders (§2).

### 1.5 Cost of a layout (derived)

A layout has two measures:

- **Points:** `npts = sum_d N_r N_theta N_phi`, summed over the domains `d`. This is the number of unknowns per field.
- **Dense-block cost:** `cost = sum_d (N_r N_theta N_phi)^2`.

Why the dense-block cost: Kadath's spectral operators couple every coefficient of a domain with every other one in
that domain. The Jacobian (arXiv:0909.1228 Sec. 5) is therefore made of dense blocks, one per domain, linked by sparse
matching rows. Its number of non-zeros, and to first order the factor size and the memory of the sparse direct solver,
grow with the sum of the squared block sizes, not with the number of points. Two domains of `n` points each cost
`2 n^2`; one domain of `2n` points costs `4 n^2`.

`Spherical_layout::cost()`, `Binary_layout::cost()` and the layout tables (§7) use this measure. It drives two
things:

- the split rule (§1.6);
- the memory prediction of the refinement (refinement_theory.md §8). The MUMPS memory itself is described in
  newton_solvers_theory.md.

### 1.6 Splitting a shell vs raising its radial order (derived; prior work: SpEC)

A shell (from the first adapted or homothetic shell outward) whose radial order must rise is either raised or split
at the geometric mean of its radii, `r_s = sqrt(r_in r_out)`. Each half keeps the shell's order.

- **Split when** either of these holds (`refine_chain` in `spherical_layout.hpp`):
  - the order it needs is above `max_shell_resolution` (17);
  - its tails ask for the order and two halves cost less than one raised shell. With `n_ang = N_theta N_phi`, the
    cost condition is `2 (N_r n_ang)^2 < (N_needed n_ang)^2`, i.e. `N_needed > sqrt(2) N_r`.
- **Why the geometric mean:** it gives both halves the same radius ratio, `sqrt(r_out / r_in)`. A field that varies on
  the scale `r` (such as `1/r`) then needs the same order in both halves.
- **Thin shells:** each half must keep a radius ratio of at least `refine_min_split_ratio` (1.25). A shell thinner than
  `1.25^2 = 1.5625` is always raised.
- **The compactified domain** (variable `u = 1/r` from `1/r` to 0) is not split. Instead a shell `[r, 2r]` is inserted
  in front of it, and the compactified domain then starts at `2r`. In `u` this removes the half of its range next to
  the shell, `[1/(2r), 1/r]`. See `outer_shell_ratio = 2`.
- **A star's interior shell** (Kadath's `Domain_shell_outer_adapted`, from the nucleus to the surface) is never split.
  Its radial order stops at `refine_strict_from` (17), because its matter fields converge only algebraically
  (refinement_theory.md §5.4).

**Prior work.** SpEC's spectral AMR limits the radial points of any spherical shell to 20 and splits the shell when
more are needed (arXiv:1405.3693 Sec. 6.2). The cap of 17 and the split follow that practice. The cost criterion and
the geometric-mean split point are derived above.

## 2. Matching domains with different orders

Kadath imposes continuity between neighbouring domains in one of two ways:

- **Coefficient space** (`Eq_matching`): used when the two sides have the same angular bases.
- **Configuration space:** a non-standard matching that interpolates one side at the other's points. The user must
  keep the number of conditions equal to the number of unknowns (arXiv:0909.1228 Sec. 4.2).

The binary spaces match the bispheric domains to the spherical ones by import. Concentric spherical shells of
different angular orders are matched by import too.

**`System_of_eqs::add_eq_matching_interface(dom, rac, rac_der)`** (`src/System_of_eqs/add_eq.cpp`) chooses the method:

- If the shells on both sides of an interface have the same `(N_theta, N_phi)`, it uses the standard
  `add_eq_matching`: value and radial derivative, mode by mode. Every uniform layout takes this path.
- Otherwise it calls:
  - `add_eq_matching_import(dom, OUTER_BC, rac)`: the value is imposed at the outer boundary of `dom`;
  - `add_eq_matching_import(dom + 1, INNER_BC, rac_der)`: the normal derivative is imposed at the inner boundary of
    `dom + 1`.

**What `Eq_matching_import` imposes.** The equation is this side's field minus `Ope_import`, which sums the
neighbour's expansion at this side's boundary collocation points (`Domain_shell::import`). The difference is
projected on this side's boundary modes. Each side carries exactly its own number of boundary conditions, so the
condition count closes. All isolated domain types implement `import`: nucleus, shell, compactified, inner and outer
adapted, and the homothetic shells through the inner and outer adapted shells.

The same technique, interpolation to common boundary points before the difference is projected on the tau rows, is
used by Celephais (arXiv:2608.07653 Sec. IV) for domains of different angular orders; import matching is not claimed
here.

**Consequence (derived).** Each condition holds exactly in the boundary modes of the side that carries it (the value
on the inner side, the derivative on the outer side). Modes that only the finer side resolves are matched by at most one
of the two conditions, so the interface keeps a jump of the size of the coarser side's truncation error. This jump is
inevitable. Validation therefore judges it against the solution's own error (refinement_theory.md §12.3), not against
zero.

**Assembly cost.** `Ope_import` takes part in the Jacobian shortcuts of `Ope_eq::action` (newton_solvers_theory.md
§3.3), so an import interface is not recomputed in the Jacobian columns that do not affect it. For the NS CI2 import
layout (nucleus and compactified domain at `N_theta / N_phi` = `11 / 10`, the adapted pair at `13 / 10`) this lowers
the Jacobian assembly from 446 s to 184 s, with the same non-zeros; a uniform `13 / 10` layout needs 190 s. The import
matching of the binary spaces benefits in the same way.

**First integral.** `Eq_first_integral::do_nbr_conditions` counts the conditions of each domain on that domain's own
spectral base, so the domains of a star may differ in angular orders.

## 3. Domain layouts of the solvers

Each layout below is the uniform one (every domain at `res`) that a run builds from its config. The refinement then
changes the orders and may split shells (refinement_theory.md).

### 3.1 Isolated black hole (BH_XCTS)

`Space_adapted_bh` has these domains:

- 0: nucleus (excised);
- 1: outer homothetic shell, whose outer boundary is the horizon (excised);
- 2: inner homothetic shell, whose inner boundary is the horizon (first solved domain, `first_solved_dom`);
- then `NSHELLS` shells;
- then the compactified domain.

Domains 1-2 share the horizon surface and form the adapted pair.

Setup bounds (`BH_XCTS_setup.hpp`, unless `USE_CONFIG_VARS`), with `psi = 1.55` a typical conformal factor on the
horizon (`bco_utils::psi`):

    RIN = MCH / psi^2,  RMID = 2 RIN,  ROUT = 4 RMID

The shells are equally spaced in `[RMID, ROUT]` (`set_isolated_BH_bounds`).

**Excision radius (derived).** The conformal metric is flat, `gamma_ij = Psi^4 f_ij` (arXiv:2103.09911 eq. (6)). A
coordinate sphere of radius `r` with nearly constant `Psi` therefore has area `4 pi Psi^4 r^2`, i.e. areal radius
`R = Psi^2 r` (arXiv:0805.4192 eq. (64)). A horizon of irreducible mass `M_irr` has `R = 2 M_irr`. For moderate spins
`M_irr` is close to the Christodoulou mass `M`, so `r_h ~ 2 M / Psi^2` and `RIN = M / Psi^2 ~ r_h / 2`.

The uniform regrid (`BH_XCTS_base::write_uniform_regrid`) sets the bounds from the solution:

- `RMID` = the current horizon radius;
- `RIN = MCH / Psi_h^2`, with `Psi_h` the conformal factor on the horizon shell's inner boundary;
- `ROUT = 8 RIN`.

The fields are extended from the horizon shell into the excised domains before the import, so that interpolation
near the new excision surface never picks up the zero excised values.

### 3.2 Isolated neutron star (NS_XCTS, NS_DIFFROT)

`Space_spheric_adapted` has these domains:

- 0: nucleus;
- 1: `Domain_shell_outer_adapted`, from the nucleus to the surface (the star's interior shell);
- 2: `Domain_shell_inner_adapted`, from the surface outward;
- then `NSHELLS` shells;
- then the compactified domain.

Domains 1-2 are the adapted pair. Inner shells between the nucleus and domain 1 (`n_inner_shells`) are a binary
setting (§3.4).

**Setup** (`NS_XCTS_setup.hpp`, `setup_ns_config_from_TOV.hpp`). A TOV star of the requested ADM mass
(or baryonic mass, central density or central enthalpy) gives the radius `R`, and

    RMID = R,  RIN = R / 2,  ROUT = 2 R

For a mass above 0.99 `M_TOV`, `RIN` and `ROUT` follow the bounds star of §5 instead. `set_NS_bounds` places:

- inner shells, if any, in the outer 20 % of `[RIN, RMID]`;
- the outer shells equally in `[RMID, ROUT]`.

**Uniform regrid** (`NS_XCTS_regrid.cpp`, `update_config_NS_radii`). The bounds come from the solved surface
`r(theta, phi)`:

    RIN = r_min / 2,  RMID = r_max,  ROUT = golden ratio x r_max

The golden-ratio outer bound is the "fitted" `R_OUT` of §4.2.

NS_DIFFROT (arXiv:2601.05176) uses the NS_XCTS spaces, regrids and refinement. It adds a stage for differential
rotation.

### 3.3 NS_isotropic

The quasi-isotropic 2D solver (arXiv:2601.05176) uses `Space_polar_adapted`:

- `N_r = N_theta = res`, no phi;
- `NSHELLS` shells outside `ROUT`, each with twice the outer radius of the one before (the regrid of the
  differential-rotation stage uses the golden ratio instead of 2).

Its resolution steps also follow the ladder. It is not refined. Its setup puts `ROUT` at the golden ratio times the
TOV radius (NS_XCTS: 2 times), or, above 0.99 `M_TOV`, at the golden ratio times the radius of the bounds star of §5.

### 3.4 Binaries (BBH, BNS, BHNS, BNS head-on)

All binary spaces have:

- per companion, a chain of concentric domains;
- 5 bispheric domains (`chi_first, rect, eta_first, rect, chi_first`) between the two excision spheres and an outer
  sphere (arXiv:0909.1228 Sec. 2.3);
- outer shells;
- a compactified domain.

| space | companion chain (inner to outer) |
|---|---|
| `Space_bin_bh` (BBH) | per hole: nucleus, outer homothetic, inner homothetic (horizon pair), shells |
| `Space_bin_ns` (BNS, BNS head-on) | per star: nucleus, inner shells, outer adapted, inner adapted (surface pair), shells |
| `Space_bhns` (BHNS) | the star's chain first, then the hole's |

Under per-domain orders:

- each companion's surface pair shares its angular orders;
- the bispheric block has one order set (§1.4);
- concentric shells may differ in angular order (import matching, §2).

**Binary bounds**, one rule for every binary (`binary_setup.hpp`):

- `REXT = 2 DIST`: the outer bispheric sphere.
- Companion outer radius `ROUT = (DIST / 2 - r_max) / 3 + r_max`, with `r_max` the larger `RMID` of the two. This
  leaves two thirds of the gap to half the separation to the bispheric domains.
- Minimum shell thickness factor `MIN_SHELL_DR = 1.7 x 2^(shell_factor / q)`, with
  `shell_factor = ln 1.855 / (100 ln 2)` and `q <= 1` the mass ratio.
- Companion shells (`set_arb_boundsv3`):
  - inner shells of a star split `[RIN, RMID]` evenly (with the outer-20 % placement of `set_NS_bounds`, the surface
    shell was too thin for the first free-surface binary stage, which diverged);
  - outside the surface, the shells are placed from the radial derivative `f = dPsi/dr` of the conformal factor on
    the x axis: `r_{i+1} = r_i (2 - exp f(r_i)) MIN_SHELL_DR`, starting from the equatorial surface radius. The
    placement stops when `|f| <= 1e-5` or when `ROUT / r` falls below the golden ratio.

  This is an empirical rule, not derived. `Psi` falls outward (`f < 0`), so the ratio of successive radii is
  `MIN_SHELL_DR` where `Psi` is flat and grows, to at most twice that, where `Psi` falls steeply.
- Outer shells at `REXT (1 + e / 4)`, `e = 0 .. OUTER_SHELLS`.

**Initial binary layout with refinement on** (`initial_layout_from_isolated`, `orders_from_isolated`). The isolated
companions are solved and refined first. Each companion chain of the binary then takes the orders of the isolated
domains it overlaps:

- holes are compared in units of their horizon radius, stars at their own radii;
- a star's adapted pair takes the larger angular orders of the two;
- its nucleus takes at least the angular orders of the pair and of the isolated nucleus;
- everything is raised to at least the binary's `res` (`raise_to`).

The bispheric and outer domains start at `res`.

A BNS or BHNS star with inner shells has no layout: `has_layout()` is false, and the binary keeps the uniform space.
Refinement does not support it: with `refine on` such a config is rejected at start-up, before any solve
(`require_refinable_companions`, a `Collective_error`).

**Coordinates of a binary.** The spaces are centred at the Kadath origin, with the companions on the x axis. The
centre of mass is the Kadath point `(-com, comy)` (`com`, `comy` in the `binary` section): the eccentricity-reduction
stage measures its radial expansion `adot r` from there, and every binary exporter puts the evolution origin there
(evolution point `(x, y, z)` = Kadath point `(x - com, y + comy, z)`). Up to v2.4 the expansion used the mirror point
`(-com, -comy)` and the exporters' y shift had the wrong sign (the BBH exporter did not shift outside the horizons).

## 4. Regrids

A regrid writes the current solution onto a new space and reloads it (`regrid_to`). Rank 0 writes and every rank
reads. A failure on rank 0 is raised on every rank. `write_regridded_solution` chooses between two regrids:

- **Uniform regrid** (`write_uniform_regrid`) for a space that is not refined. It rebuilds the space at the target's
  `res`, with bounds from the solution (§3).
- **Raised-layout regrid** (`write_raised_layout`) for a refined space (`refined_layout on`, `is_refined`). It keeps
  the domains and raises every measured domain to at least the target `res`, keeping higher orders (`raise_to`).

The fields are carried over by Kadath's `import` (uniform) or by pointwise spectral summation (`transfer_fields`,
layout regrids). Both print a layout table (§7).

### 4.1 One uniform regrid for all binaries

BBH, BNS and BHNS share one helper, `FUKA_XCTS_Binary_base::write_uniform_regrid`, with the BBH rule:

- unless `USE_CONFIG_VARS`, the companions' radii come from the solution (`update_config_BH_radii`,
  `update_config_NS_radii`);
- then `REXT = 2 DIST`, the companion `ROUT` and `MIN_SHELL_DR` of §3.4;
- shells from `set_arb_boundsv3` on the solution's own `dPsi/dr`.

Every regrid runs the admissibility check of §1.3 first.

**One resolution-stepping rule.** `FUKA_XCTS_Binary_base::solve_stages` solves the enabled stages in their order. After
each enabled *stepping stage* it steps the resolution (`step_resolution_or_fit`: regrid and solve that stage again at
each step). The stepping stages of a solver (`Binary_resolution_stepping`) are:

| solver | stepping stages | if none of them is enabled |
|---|---|---|
| BBH | the last enabled stage | - |
| BNS | `TOTAL`, `HEADON` (with the same-resolution fit of §4.2) | no steps |
| BHNS | `TOTAL_BC` | no steps |

The BNS and BHNS stepping stages are those that solve hydrostatic equilibrium. The later stages (BNS `TOTAL_BC` and
`ECC_RED`, BHNS `ECC_RED`) only rescale the matter and never step. Without an enabled stepping stage, a run whose
resolution is below the final one stops with a `Collective_error`, and refinement is skipped with a warning.

Stages before the first stepping stage are solved at the initial resolution only, stages after the last one on its
final (refined) grid.

### 4.2 Same-resolution regrid and the fitted outer radius

`FUKA_XCTS_Solver_base::step_resolution_or_fit(fit)`:

- If a resolution step follows, it regrids and solves at every step (each regrid fits the bounds).
- Otherwise, if `fit` is set and the space is not refined, it regrids once at the same resolution and solves the
  regridded space with `solve_current_space`.

`solve_current_space` sets up and solves without looking for a converged file. This matters: the converged file of
that resolution has the same name and holds the space before the regrid. Before 3.0.0 the
`FUKA_Solvers` NS solver (v2.4: NS_DIFFROT, BNS stars) reloaded that file and discarded the regrid, keeping
`ROUT = 2 R`; the legacy NS solver of v2.4 (NS, BHNS stars) regridded with `ROUT = 1.5 R`.

When the fit applies:

- **NS** (also NS_DIFFROT and the BNS / BHNS star companions): only in the last enabled stage, only when no resolution
  step follows, once per stage launcher. In a sequence, the first element fits and the next ones do not.
- **BNS**: TOTAL and HEADON fit after a solve, but not when a converged solution was reused. TOTAL_BC and ECC_RED keep
  the decomposition they start from.
- **BH, BBH, BHNS**: no same-resolution regrid. In a BHNS only the isolated star is fitted this way.

Recorded effect (single-resolution runs below `M_TOV`):

- default NS star (Togashi, `M_ADM` 1.4): `R_OUT` 12.68332 to 10.24701;
- `t210r9`: rest mass changes by 5.4e-5, `Omega` by 2.3e-3. Both are within the res-9 truncation.

Runs with a resolution step, and all stars above `M_TOV`, were unchanged to the printed digits. The fit costs one
more solve of 2-3 Newton iterations.

## 5. Stars above the maximum TOV mass

A star above `M_TOV` (a supramassive star, held up by rotation) has no TOV counterpart to start from.
`setup_ns_config_from_TOV` and `NS_XCTS_sequence` (`ITERATIVE_M`) do the following for a requested mass above
`supramassive_setup_fraction` (0.99) times the TOV maximum, ADM mass for `madm`, baryonic mass for `mb_fixed`
(`tov_setup_star_t`: `NEAR_MAXIMUM` below the maximum, `ABOVE_MAXIMUM` above it):

1. **Setup below `0.99 M_TOV`.** The domain bounds follow the *bounds star*, the TOV star with
   `supramassive_bounds_density_fraction` (0.99) times the central density of the maximum-mass star: `RIN = R / 2`,
   `ROUT = rout_factor R` (`rout_factor` 2 for NS, the golden ratio for the 2D isotropic setup). The static star is
   set up at 0.99 times the mass of the bounds star, spun up, and its mass is then raised to the target in the last
   stage. Targets between 0.99 `M_TOV` and `M_TOV` take this path too: APR4 at 0.999 `M_TOV` diverged when set up
   at its own mass and converges this way. A target above the maximum without a rotating stage is a
   `Collective_error`.

   Why not `M_TOV` itself (derived): at the maximum, `dM / d rho_c = 0`. The static star of fixed ADM mass is
   therefore ill-conditioned there, with the central enthalpy as the unknown, and the spectral maximum differs from
   the TOV one at finite resolution. The v2.x setup used a star just below `M_TOV` (1e-4 in mass for SFHo, 2.6e-4
   for APR4). It stalled at residuals of 1e-4 to 3e-2 (cases `xs0`, `xa0`), while stars 0.3-1.3 % lower converged in
   6-8 iterations (`xs3`, `xa1`).

2. **TOV scan inside the EOS table.** `MargheritaTOV::solve_for_mass` scans the central density up to
   `min(1e-2, rho_max)`, with `rho_max` the largest density of the table. Past the last entry the cold table saturates,
   the TOV integration builds a constant-density core, and the mass rises again.

   Example, BHBlp table (`rho_max` 3.23e-3): a scan to 1e-2 finds a spurious maximum of 2.13805 outside the table. The
   setup star then has `h_c` 5.0, while the table ends at 2.06, and the solve produces NaN. The `M_TOV` inside the
   table is 2.10082.

3. **Minimum resolution 11** (`supramassive_min_resolution`, `NS_XCTS_driver.cpp`). A requested final resolution
   below 11 is raised to 11, and rank 0 prints `Note: the mass lies near or above the maximum TOV mass, final
   resolution raised from 9 to 11`. At res 9 the step to the target mass converged only for some choices of `RIN` /
   `ROUT`. The regrid of the step to 11 fits the bounds to the solution as in §4.2.

4. **Setup at resolution 9** (`supramassive_setup_resolution`). A star requested without a resolution step at a
   resolution above 9 (initial = final, e.g. 11) is set up at 9 and steps to the requested resolution (a note is
   printed): the res-9 path converges for every supramassive star tested, while Togashi 2.42 / chi 0.52 set up at
   res 11 on the setup bounds did not.

Known limit: Togashi 2.42 / chi 0.52 lies on the maximum mass of the chi 0.52 sequence (the turning point). The
maximum is 2.4203 at resolution 11, where the star converges, and 2.414-2.417 at resolutions 13 and 17, where no such
star exists and the step from 11 diverges, whatever the setup, `R_OUT` or linear solver. Stars a few 1e-3 below the
maximum for their spin converge at every resolution tested.

Recorded results, against the setup of v2.x:

- `s215`, `s225`, `a235`, `b220` (SFHo, APR4, BHBlp above `M_TOV`) failed before and converge now; the other stars are
  identical to the printed digits;
- `u242r9` (Togashi 2.42, chi 0.52, requested at res 9) now steps 9 to 11: `R_OUT` 8.80942 to 7.68808, rest mass
  changes by 1.2e-3;
- the BNS case with that star as companion agrees with the res-11 request to 1.3e-8.

## 6. The refined layout in the config

A refined solution's config has `refined_layout on` (`sequence_controls`), written by the refinement:

- `BCO_RES` / `BIN_RES` is the measured floor order;
- `NSHELLS = ndom - 4` for an isolated object (`isolated_fixed_domains` = nucleus, adapted pair, compactified domain);
- the bounds are those of the layout (`write_layout_to_config`, `set_layout_config`).

A later run that raises the resolution only raises orders (§4). A refined solution is reused as a previous solution
whatever its number of shells. Do not set `refined_layout` by hand.

## 7. Layout tables

Every regrid and every refinement pass prints a table (`print_layout_table`):

- per domain:
  - index and type;
  - for a refined binary layout, the region (`object 1`, `object 2`, `bispheric`, `outer`);
  - `r_in`, `r_out` (a uniform regrid that moves `r_out` shows the old and the new value);
  - the orders before and after;
  - `split of d<i>` for the pieces of a split domain, `new domain` for a domain a uniform regrid adds;
- then the points (§1.5) and the dense-block cost `sum points^2`, before and after.

Each MUMPS solve prints its own block (newton_solvers_theory.md).

Recorded layouts (points per field):

| case | layout | points |
|---|---|---|
| test-matrix S1 (BH, refinement on, final rules) | 4 passes accepted, final `(9,9,8)(9,9,8)(17,9,8)(17,9,8)(13,9,8)` | 4680 |
| NS CI2, import-matching test layout (not a refinement output) | adapted pair 13 / 10, nucleus and compactified 11 / 10 | 6020 (shared angular orders: 6500) |

## 8. Bibliography

- **[Kadath]** P. Grandclément, "Kadath: a spectral solver for theoretical physics", J. Comput. Phys. 229, 3334
  (2010), arXiv:0909.1228. Secs. 2.1, 2.3 (domains), 3.1 (spectral convergence, power law and Gibbs), 3.2 (bases),
  4.2 (matching), 5 (Jacobian).
- **[FUKA]** L. J. Papenfort, S. D. Tootle, P. Grandclément, E. R. Most, L. Rezzolla, "A new public code for initial
  data of unequal-mass, spinning compact-object binaries", Phys. Rev. D 104, 024057 (2021), arXiv:2103.09911. Eq. (6)
  (conformal flatness).
- **[FUKA-DR]** S. D. Tootle, T. P. Jacques, M. Cassing, "A new code for computing differentially rotating neutron
  stars", arXiv:2601.05176 (2026). The NS_isotropic and NS_DIFFROT solvers.
- **[LORENE]** S. Bonazzola, E. Gourgoulhon, J.-A. Marck, "Numerical approach for high precision 3-D relativistic star
  models", Phys. Rev. D 58, 104020 (1998), arXiv:astro-ph/9803086. Domain boundaries at the stellar surface, no Gibbs
  phenomenon.
- **[SpEC-AMR]** B. Szilágyi, "Key elements of robustness in binary black hole evolutions using spectral methods",
  Int. J. Mod. Phys. D 23, 1430014 (2014), arXiv:1405.3693. Sec. 6.2 (at most 20 radial points per shell, split).
- **[LOPC]** G. Lovelace, R. Owen, H. P. Pfeiffer, T. Chu, "Binary-black-hole initial data with nearly-extremal
  spins", Phys. Rev. D 78, 084017 (2008), arXiv:0805.4192. Eq. (64) (`R = psi^2 r`).
- **[Celephais]** H.-J. Kuan, "Celephais: efficient spectral initial data code for precessing compact binaries",
  arXiv:2608.07653v2 (2026). Sec. IV (matching of different angular orders).
- **[FFTW]** M. Frigo, S. G. Johnson, FFTW 3 manual, section "Real-to-Real Transforms" (preferred sizes
  `2^a 3^b 5^c 7^d 11^e 13^f`; `n - 1` for REDFT00), https://www.fftw.org/fftw3_doc/.
