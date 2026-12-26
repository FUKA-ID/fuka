\page refinementtheory Adaptive refinement: measures, judge and stopping
# Adaptive refinement: measures, judge and stopping

This is the implementation reference for the solution-driven refinement of FUKA 3.0.0
(`utilities/refinement/`). It covers what the refinement measures, how it chooses new orders, how it judges each pass
on the solved solution and when it stops. It also lists every setting, the files a run writes and how the refinement
was validated.

Related documents:

- [grid_layout_theory.md](grid_layout_theory.md) (sister document) covers the domains, the orders FFTW admits, the
  resolution ladder, import matching, the layout of each solver, the regrids and stars above `M_TOV`. Section numbers
  below written "layout §n" point there.
- [newton_solvers_theory.md](../../Linear_solvers/newton_solvers_theory.md) describes the Newton, MUMPS and
  Newton-Krylov solvers, whose memory report the refinement uses (§8).
- `codes/FUKA/README.md` §6 is the user guide.

**Code.** The implementation lives in `utilities/refinement/`:

| file | contents |
|---|---|
| `sampled_constraints.hpp` | constraint measure |
| `spectral_refinement.hpp` | tail indicators, order choice |
| `spherical_layout.hpp` | isolated layouts, splits, transfer |
| `binary_layout.hpp` (with `bbh_` / `bns_` / `bhns_layout.hpp`) | binary layouts |
| `refinement_driver.hpp` | passes, judge, stopping, memory |
| `utilities/solver/solution_snapshot.hpp` | revert |

Equations cite an arXiv ID and equation number, or are marked "derived" and derived here. Design decisions that
follow earlier work cite it. Decisions for which we found no precedent are marked **Not found in prior work** and
collected in §13. The searches behind them are summarised there.

**Scope.** Refinement runs on the converged solution of a run's last stage in BH, NS, NS_DIFFROT, BBH, BNS (with BNS
head-on) and BHNS, when `refine` is on. In BNS and BHNS it runs after the last stage that solves hydrostatic
equilibrium (BNS `total` / `headon`, BHNS `total_bc`), the stage that also carries the resolution steps; the later
stages (`total_bc`, `ecc_red`) only rescale the matter and are solved on the refined grid.

- Every element of a parameter sequence is refined.
- In a binary run, the isolated companions are refined first.

It does not run in these cases:

- NS_isotropic;
- a BNS or BHNS run without a stage that solves hydrostatic equilibrium, e.g. `ecc_red` alone (skipped with a warning);
- a boosted NS (`binary_boost`): only the stationary star it starts from is refined;
- a BNS / BHNS star with inner shells (`n_inner_shells > 0`): `refine on` with such a star is rejected at start-up
  with a `Collective_error` (`require_refinable_companions`), before anything is solved (layout §3.4).

**One pass:**

1. Measure the solution: spectral tails (§4) and sampled constraints (§3).
2. Plan a new layout from the tails and the constraint requests, group by group (§5).
3. Take a revert snapshot, write the new layout, and solve it again to convergence (§6).
4. Judge the pass on the sampled constraints of the new solution. Keep or revert it (§6).
5. Update each group's stall and freeze state (§7).
6. Stop when no unfrozen group asks for more, after `refine_max_passes`, when a pass does not fit in memory (§8), or
   when a refined layout cannot be written (§7).

## 1. Constraints

The solution-based measure of the refinement (`refinement/sampled_constraints.hpp`) is the Hamiltonian and momentum
constraints of a conformally flat, maximally sliced XCTS solution. They are evaluated pointwise between the
collocation points.

Source: arXiv:2103.09911 (FUKA), Sec. II. Notation as in the code:

- conformal factor `P` (the paper's Psi);
- lapse `N` (the paper's alpha);
- shift `beta^i`;
- flat conformal metric `f_ij` (Cartesian components, indices moved with `delta_ij`);
- `D_i`, the flat (Cartesian) derivative;
- `G`, Newton's constant (`qpig = 4 pi G` of the config).

Conformal flatness: `gamma_ij = P^4 f_ij` (arXiv:2103.09911 eq. (6)). Maximal slicing: `K = 0` (arXiv:2103.09911
Sec. II, stated in the text without an equation number).

Conformal longitudinal operator and traceless extrinsic curvature (arXiv:2103.09911 eqs. (11)-(13)):

    (L beta)^ij = D^i beta^j + D^j beta^i - 2/3 delta^ij D_k beta^k
    A^ij        = P^6 / (2 N) (L beta)^ij

Hamiltonian constraint (arXiv:2103.09911 eq. (8)), written as a residual:

    Ham = D^i D_i P + A_ij A^ij / (8 P^7) + 2 pi G P^5 E

Momentum constraint (arXiv:2103.09911 eq. (10)), written as a residual:

    Mom^i = D_j D^j beta^i + 1/3 D^i D_j beta^j - 2 A^ij D_j (N / P^6)
            - 16 pi G N P^4 j^i

Perfect-fluid sources (arXiv:2103.09911 eqs. (37), (39), (40)):

    E   = rho h W^2 - p
    j^i = rho h W^2 U^i
    W^2 = 1 / (1 - P^4 f_ij U^i U^j)

Here `rho` is the rest-mass density, `p` the pressure and `h` the specific enthalpy, all from the equation of state.
The code stores the log-enthalpy `H = ln h`.

### 1.1 Velocity of a rotating isolated star (derived)

Without a velocity field, the matter terms take the Eulerian velocity of a star rotating about the z axis with
angular velocity `Omega` (uniform, or a field for differential rotation):

    U^i = (beta^i + Omega m^i) / N,   m^i = (-y, x, 0).

Derivation:

1. The 3+1 form of the metric (arXiv:2103.09911 eq. (1)) gives the normal `n^mu = (1, -beta^i) / N`.
2. The fluid four-velocity splits as `u^mu = W (n^mu + U^mu)` with `U^mu = (0, U^i)`.
3. Hence `u^t = W / N` and `u^i = W (U^i - beta^i / N)`, so that

       U^i = (u^i / u^t + beta^i) / N.

4. A fluid rotating about the z axis moves along `t^mu + Omega phi^mu`, i.e. `u^i / u^t = Omega m^i`, with `m^i` the
   Cartesian components of `phi^mu`.

## 2. Relative norms (derived)

The constraints are compared between domains whose terms differ by orders of magnitude (star interior and exterior,
near and far zone). Each residual is therefore also divided by the magnitude of its terms, with the flat Laplacians
taken term by term:

    |Ham|_scale   = sum_j |D_j D_j P| + |A_ij A^ij / (8 P^7)| + |2 pi G P^5 E|
    |Mom^i|_scale = sum_j ( |D_j D_j beta^i| + |D_i D_j beta^j| / 3
                            + 2 |A^ij D_j (N / P^6)| ) + |16 pi G N P^4 j^i|

Why split the Laplacian into its three second derivatives: `D^i D_i P` itself vanishes to leading order in vacuum
(`P - 1 ~ M / (2 r)`). An unsplit scale would make the ratio about 1 regardless of the error.

For `Mom`, the largest scale of the three components is used. The relative rms of a region is the rms of
`Ham / |Ham|_scale` (or of the `Mom` components over the `Mom` scale) over its sample points.

## 3. Sampling between the collocation points

The constraints are evaluated with Kadath's `val_point` at fixed pseudo-random points, not at collocation points. At a
collocation point the residual is close to the Newton residual that the solver has already driven to its tolerance. In
between, it measures the truncation error of the solution.

**Points per domain** (`make_sample_points`; binaries: `make_binary_sample_points`):

- `refine_samples` (1600) bulk points per domain;
- one edge set of 1600 / 4 = 400 points next to each boundary, within 2 % (`sample_edge_width`) of the radial numerical
  range, because the interfaces carry the matching error. The nucleus has only an outer edge set. For the bispheric
  domains the edge points lie in shells of relative width 2 % around each object and inside the outer sphere;
- the points of the compactified domain stop at a margin of 1e-3 before infinity, in its numerical coordinate;
- bispheric bulk points are drawn from three proposals: uniform in a ball, and log-uniform in radius about each
  object, so that the small bispheric domains next to a small object are filled too. At most 1000 proposals per point
  are drawn (`bispheric_tries_per_point`); a domain with fewer than half its points gets a warning.

**Same points before and after.** The seed is fixed (`sample_seed`, with a stride per domain). Before and after a
pass, the points are the same physical points. A split domain's points stay where they were and are evaluated in
whichever half now holds them.

**Regions and their norms:**

- Each domain's bulk and edge sets form the regions (e.g. "domain 2 outer edge").
- For each region and each constraint component the code records the maximum, the rms and the relative rms (§2).
- A point that was in a matter domain of the layout it was drawn in and now lies outside the matter domains, or the
  reverse, is skipped. The stellar surface moves between resolutions, and the matter terms would otherwise mix into
  the vacuum norms.
- A point that lies in an excised domain of the evaluated space (the solver's `excised_domains()`: inside a horizon,
  where the metric fields are held at zero) is skipped. The excision radius is an unknown of the BH systems and moves
  between layouts; a horizon that moved outwards would otherwise take in edge points next to it, where P = N = 0
  makes the constraints 0 / 0.
- Non-finite values are counted per region and left out of the norms.

**MPI.** The points are dealt out over the ranks (every `nproc`-th point per rank). The norms are combined with
`MPI_Allreduce`, so every rank holds the same metrics (§9).

**Floors (derived).** The norms are compared above `max(residual_floor, residual_relative_floor x largest norm
before)`:

- `residual_floor = 1e-10`: second derivatives of a degree-`N` Chebyshev expansion amplify round-off by about `N^4`.
  At `N = 25`, `25^4 x 2.2e-16 = 8.6e-11`.
- `residual_relative_floor = 1e-6`: chosen from a test. With 1e-7, `Mom` round-off in the compactified domain that
  moved from 1e-10 to 2e-10 was enough to revert a pass of the rapidly rotating NS case `rapid`.

## 4. Spectral tails: indicators only

The spectra of the refined fields (`refinement_fields`) tell which direction of which domain is under-resolved:

| solver | fields | scale groups |
|---|---|---|
| BH, BBH | `P, N, beta^1..3` | `{0, 1, 2, 2, 2}` (shift components share a scale) |
| NS | `P, N, beta^1..3, H` | `{0, 1, 2, 2, 2, 3}` |
| BNS, BHNS | `P, N, beta^1..3, H, phi` (velocity potential) | `{0, 1, 2, 2, 2, 3, 4}` |

**Spectra and tail** (`spectral_refinement.hpp`):

- `field_scales` normalises each field (group) by its largest value over the measured domains. Vector components share
  one scale, so a component that vanishes analytically is not normalised by its own round-off.
- `accumulate_spectra` gives the spectrum of each direction: per mode index `n`, the largest normalised `|c_n|` over
  all fields.
- `spectral_tail` estimates from this spectrum the largest coefficient a domain would drop at `n` points. Beyond the
  available modes, it extrapolates the last three modes geometrically.
- `spectrum_envelope` is the largest `|c_k|` at or above mode `n`. Only the smoothness measures below use this envelope;
  the tails use the spectrum itself.
- The top theta mode is skipped (`theta_skip_top = 1`): it is a null mode of Kadath's discrete angular Laplacian and
  does not decay.
- Phi uses the amplitude per azimuthal number `m` (`per_m_amplitude`).
- An envelope below 1e-13 (`spectrum_roundoff`) is at round-off: its decay is not measured.

**Smoothness of a spectrum:**

- `decay_ratio`: decay rate of the upper half of the envelope over that of the lower half. Below `refine_slow_decay`
  (0.7) the spectrum is "slow": its direction takes single ladder steps, never an extrapolated jump.
- `algebraic_exponent` `q`: least-squares slope of `log env` against `log n` over the upper half of the modes, with
  `radial_q_skip_top = 1`.
- Below `refine_q_gibbs` (6) the domain is Gibbs-limited. Its coefficients decay algebraically, as for a function that
  is not smooth (arXiv:0909.1228 Sec. 3.1). Recorded exponents: NS interior shells 3.3-5.5, BH shells 6-10.

**Why tails do not decide.** An extrapolated tail promises a gain that an algebraic spectrum does not deliver. In the
NS cases `CI1` and `CI2`, one radial step lowered the star shell's tail from 1.4e-5 to 7.9e-7, while its sampled `Ham`
stayed at 1.7e-4. Tails therefore only say where to refine. Whether a pass is kept is decided on the solution (§6).

**Prior work:**

- Using the highest retained coefficients, or an exponential fit to them, as a truncation-error indicator is standard:
  - Mavriplis, ICASE Report 92-36 Sec. 2.1, Eqs. (2)-(3) (published as CMAME 116 (1994)): last coefficient plus the
    integral of an exponential fit `a(n) = c exp(-sigma n)` to the last four coefficients;
  - SpEC power monitors, arXiv:1405.3693 Eqs. (51)-(58);
  - the SpEC elliptic solver, arXiv:1506.01689 Sec. 2.2;
  - bamps, arXiv:2302.00575 Sec. III B 3;
  - Celephais, arXiv:2608.07653 Sec. IV A (top two modes).
- Choosing between `h` and `p` from the decay of the spectrum is known from Mavriplis (decay rate `sigma` of the fit:
  `sigma < 1` gives h, `sigma > 1` gives p; ICASE Report 92-36 Sec. 2.1) and from Houston and Süli (local smoothness
  from a Legendre expansion; CMAME 194, 229 (2005)).

FUKA's slope fit `q` measures the same smoothness but is used differently: it only selects the stall thresholds (§7)
and caps (§5.4), not `h` vs `p`.

## 5. Choosing new orders

### 5.1 Groups

A **group** is the unit that is refined, judged, stalled and frozen. Each group has its own state:

- **Radial group:** one sampled domain together with the halves it was split into.
- **Angular group** (`angular_group_of`): a domain and its split pieces. An adapted pair (domains 1-2 of an isolated
  object, the surface pair of a companion) is one angular group, since both domains must share `(N_theta, N_phi)`
  (layout §1.4).
- **The bispheric block:** one group for all three of its directions.

Domains below the first sampled domain (the excised domains of a hole) take the orders of their neighbours.

### 5.2 Order per group (`refine_group_orders`)

For each direction of a group:

1. If the tail at the current order is at or below `refine_tolerance` (1e-7), nothing changes.
2. Otherwise, take the smallest ladder order at or below the cap whose estimated tail is at or below the tolerance.
3. If none qualifies, take the best candidate if its tail is at least `refine_min_gain` (4) times below the current
   one.
4. Otherwise, take one ladder step.

A slow spectrum (`decay_ratio < 0.7`) always takes one step.

Angular orders always take one ladder step per pass (`refine_chain`). The cap is `max_angular_resolution` (25), or
`refine_strict_from` (17) for a group whose worst domain has a theta exponent `q < refine_q_gibbs` (Gibbs-limited).

### 5.3 Constraint requests

Before planning, the sampled constraints are checked. A sampled domain whose worst relative rms exceeds
`refine_constraint_tol` (1e-7) is raised one radial ladder step, even if its tails are resolved. Only regions above
`residual_floor` count. The compactified domain is included, since the asymptotic values (ADM mass, angular momentum)
are read there.

The bispheric block steps on its tails only. Its requests are logged.

**Prior work.** SpEC combines a constraint-based error with its truncation-error AMR and always applies the stricter
of the two (arXiv:1405.3693 Sec. 6.1.4). The constraint requests follow that practice.

### 5.4 Splits, floors and caps

- **Shell split or raise:** layout §1.6. The cap is `max_shell_resolution` 17 (prior work: arXiv:1405.3693 Sec. 6.2,
  at most 20 radial points per shell). The cost rule is derived in layout §1.5-1.6.
- **Compactified domain:** a shell `[r, 2r]` is added in front of it (layout §1.6).
- **A star's interior shell** (nucleus to surface) cannot split. Its radial order is capped at `refine_strict_from`
  (17), like the star's angular orders.

  Evidence: in the cases `I6`, `N4`, `H7` and `HO2` this shell reached 25, gaining only 1.2-1.9x per step (algebraic
  convergence of the matter fields at the surface). With the cap, the star-interior constraints end about 2x higher
  (`I6` `Ham` max 2.3e-4 vs 1.1e-4; `H7` 2.9e-4 vs 1.2e-4) at about half the points.
- **Nucleus floor:** a star's nucleus keeps at least the angular orders of its adapted pair. With import matching
  (layout §2), a coarser nucleus would be matched one-sidedly onto the finer pair.
- **Bispheric floor:** the domains next to the bispheric block keep `N_theta >= n` and `N_phi >= n - 1`, with `n` the
  block's order.
- **Look-ahead** (`tried`): after a single lenient failure at some order, the next pass of that group tries the
  ladder order beyond it (§7).
- **Admissibility:** every planned layout is checked (layout §1.3).

### 5.5 Binary layouts

`Binary_layout` holds three chains (`binary_chains`) and the 5 bispheric domains:

| chain | `{dom_min, split_min, split_max}` |
|---|---|
| hole (`hole_chain`) | `{2, 2, ndom - 1}`: the horizon shell is the first measured domain |
| star (`star_chain`) | `{0, 2, ndom - 1}`, with nucleus floor |
| outer (`outer_chain`) | `{0, 0, -1}`: outer shells and the compactified domain |

Each chain is refined as an isolated chain (`refine_chain`).

The bispheric block steps once per pass in all three directions, with `N_chi = N_eta`. Its cap is
`min(max_resolution, max_angular_resolution)`. Constraint requests do not move it (they are logged).

The bispheric block is never split: only its orders change, and `map_domains` requires its geometry to be the same
before and after a pass. The companions' chains and the outer chain may split.

## 6. Solving and judging a pass

**Revert snapshot.** Before a pass, `Solution_snapshot` (`utilities/solver/solution_snapshot.hpp`) moves the solver's
space, fields and config out of the solver, so that it can restore them exactly. Owned members are moved; observed
ones are copied and assigned back.

The new layout's solution is written by rank 0:

- `write_layout_solution` with pointwise spectral transfer (`transfer_fields`). This is exact for unchanged and
  refined domains; split domains are summed at their new points; a compactified-to-compactified map goes through
  `1/r`.
- The stellar surfaces are mapped onto the new adapted pairs, and the excised domains are zeroed.
- `require_finite` checks the carried-over values.

The solution is then reloaded on every rank and solved to the solver's tolerance: the same Newton solver and stage as
the solution being refined (newton_solvers_theory.md). On a revert the snapshot is restored, and the reverted file is
kept as `<base>.ref<p>.reverted`.

**Judge** (`judge_refinement`). Each norm is floored at
`max(constraint_floor, harm_significance x worst rms before)`, with `harm_significance` = 0.1, so that regions far
below the worst one do not count. The pass is reverted when any of these holds:

| rule | revert when | log tag |
|---|---|---|
| non-finite | a region has more non-finite constraint values than before | that region |
| harm | any region's max or rms of any component grew by more than `refine_accept_factor` (2) | that region |
| value | no norm improved by at least `keep_gain` (1.1) | `no_gain` |
| trade-off | a norm grew by `g > 1.1` and no norm improved by `g^2` or more (`trade_exponent` 2) | the grown region |

**Why `g^2`.** On a log scale, the rule asks that the best improvement be at least twice the worst growth. A pass that
buys a 1.4x loss somewhere must buy at least 2x somewhere else. It was introduced after test-matrix cases (`B6`, `B7`,
`H4`, `H6`, `H8`) kept passes that made the worst region of the binary slightly worse while gaining modestly
elsewhere. Recorded effect:

- `H8_tr` pass 1 is reverted (growth 1.42, gain only 1.69);
- `H2_tr` pass 2 is kept (gain 10.9, growth 1.05).

> **Not found in prior work (N1, N2).** A refinement pass that re-solves the converged initial data and is accepted or
> reverted from a snapshot, judged on the true Hamiltonian and momentum constraints sampled between the collocation
> points, with the `g^2` trade-off between the best gain and the worst growth.
>
> We did not find this in:
>
> - Celephais (arXiv:2608.07653 Sec. IV B), a Kadath-based initial-data code with tail-driven hp refinement, which
>   tests an accepted shell subdivision afterwards on its tail demand (it must drop by 2x, else further subdivision is
>   closed) but neither measures the constraints nor reverts the step;
> - the SpEC truncation-error and constraint AMR (arXiv:1405.3693), which combines the two errors but never reverts;
> - the SpEC elliptic initial-data solver (arXiv:1506.01689), which uses p-refinement on truncation error (normally
>   without lowering a resolution, Sec. 2.2), and uses the constraints only to show convergence;
> - the hp-adaptive DG elliptic solver for numerical relativity (arXiv:1907.01572), which has a residual estimator and
>   no rollback;
> - bamps hp-refinement (arXiv:2302.00575), which coarsens by indicator, not by rejecting a pass;
> - Houston and Süli (2005) and Mitchell (2008) on hp strategies;
> - the hp strategy of Bammer, Schröder and Wihler (arXiv:2311.13255), which chooses each enrichment by its predicted
>   error reduction at a comparable number of degrees of freedom, before the solve, and does not check or undo it
>   afterwards.
>
> The residual between mesh points as an error measure is not new: MATLAB's `bvp4c` bases mesh selection and error
> control on the residual of the continuous solution (Kierzenka and Shampine, ACM TOMS 27, 299 (2001)). What we did
> not find is its use as an accept / revert judge of a spectral refinement pass.

## 7. Per-group stopping: gain, stall, freeze

After the judge, `apply_stall_rules` gives each refined group a gain and decides whether it stays open.

**Gain of a group:**

- A radial group's gain is the drop of its domain's worst sampled rms (best before over after).
- An angular group's gain is that of its **limiting domain**: the domain with the largest worst relative rms before
  the pass.

  Evidence for the limiting-domain rule: in the NS case `rapid`, theta went 13 to 17 to 25 because the exterior shell
  gained 2.2x, while the star shell, 10x above it, gained 1.8x.

**Value rule.** At least one refined group must gain 1.1; otherwise the pass is reverted for no gain (`no_gain`).

**Stall thresholds:**

- **Strict:** a group gaining less than `refine_stall_gain` (2) over the best solution so far is frozen. This applies
  from order `refine_strict_from` (17) on, or in a smooth domain. A pass that still gained 1.1 is kept.
- **Lenient:** a Gibbs-limited group (`q < refine_q_gibbs`) below order `refine_strict_from` fails a pass if it gains
  less than `refine_stall_low` (1.5). It is frozen only after two consecutive failures. After a first failure in a
  reverted pass, the next pass tries the ladder order beyond the failed one (look-ahead), or none if no ladder order
  fits under the cap.

**Blame in a reverted pass.** The growth is blamed on the radial group of the grown region, else on its angular group
if that changed, else on all refined groups. Groups not blamed that gained enough are retried.

**Freezing.** A group is frozen when:

- it stalls (above);
- the pass is reverted for no gain (`Refine_verdict::no_gain`): all its refined groups are frozen. Without this, the
  same groups were retried unchanged for the remaining passes (test-matrix cases `N2_tr`, `H4_tr`, `H8_tr`, `B6_tr`:
  4-5 identical passes with gain 1);
- the refined solve fails (exception or non-convergence): the groups it changed are frozen and the pass is reverted;
- its step does not fit in memory and `refine_memory_retry` is 1 (§8);
- its gain was unmeasured (its worst rms at the floor before and after) in a reverted pass. In an accepted pass such a
  group stays open.

**Stopping.** Refinement ends when:

- no unfrozen group asks for more;
- `refine_max_passes` (6) passes are done (default: five ladder steps 9 to 25 plus a split);
- a pass does not fit in memory, predicted or refused by MUMPS (§8; with `refine_memory_retry 1` it continues with
  fewer steps instead);
- writing a refined layout fails.

> **Not found in prior work (N2, continued).** Per-group stopping on the measured constraint gain with two thresholds:
> a strict one, and a lenient one with a second chance and look-ahead for groups whose spectrum decays algebraically
> (Gibbs-limited, chosen by the spectral slope); the gain of an angular group is that of its limiting domain.
>
> Related work: Celephais (arXiv:2608.07653 Sec. IV B) closes further shell subdivision when a subdivision does not
> lower its tail demand by 2x; Liu et al. (arXiv:1701.06920) choose h or p from the realised against the expected
> error reduction; Mavriplis (ICASE Report 92-36 Sec. 2.1) chooses h or p from the spectral decay rate. We did not
> find two-threshold freezing on the solution's constraints, or the limiting-domain gain, in these or in:
>
> - Mitchell 2008 surveys strategies for choosing `h` vs `p`, not for stopping;
> - arXiv:2311.13255 compares predicted error reductions of candidate enrichments of equal cost, before the solve;
> - Houston and Süli 2005 and arXiv:1907.01572 choose `h` vs `p` from smoothness but always refine marked elements;
> - arXiv:2302.00575 uses indicator bounds.

## 8. Memory

The MUMPS factorization of a refined system can exceed the memory of the job (newton_solvers_theory.md). The
refinement predicts the need of a pass (1), handles a refusal by MUMPS (2) and prints an estimate before the first
binary solve (3). By default (`refine_memory_retry 0`), a pass that does not fit ends the refinement with the last
accepted solution. With `refine_memory_retry 1` the refinement continues with fewer steps, as described below.

1. **Prediction.** Once a refined system has been solved, its MUMPS analysis gives the need `M` (MB, fullest node) at
   dense-block cost `C` (layout §1.5). A planned layout of cost `C'` is predicted to need `M C' / C`. If that exceeds
   the usable memory, the refinement stops before the solve; with `refine_memory_retry 1`, the step that adds the most
   cost is dropped and its group frozen (`freeze_costliest_step`), and the layout is re-planned until it fits.

   Recorded (with retries): in case `M1`, three steps were dropped (145.7 GB predicted, 104 GB usable).
2. **Refusal.** If MUMPS refuses the pass, the previous solution is restored and the refinement stops; with
   `refine_memory_retry 1` the pass is retried once without the costliest step (that group is frozen), and if the
   retry is refused too, all its groups are frozen.
3. **Binary estimate** (`print_binary_memory_estimate`). Before the first binary solve, the code prints the expected
   MUMPS need on the fullest node of the initial binary layout and of a fully refined one, calibrated on the
   companions' own refined solves in the same job (`Memory_calibration`: MB per unit cost):
   - initial: `1.5 x (MB per cost) x C_initial` (`binary_memory_margin` 1.5);
   - fully refined: 12 times that (`refined_binary_cost_growth`: the largest cost growth seen in the binary tests was
     1.5-12x).

   If an estimate exceeds the usable memory, a warning names the factor of memory to request. The solve is attempted
   anyway. Recorded: `H7_mem` estimated 19.7 GB and needed 14.9 GB; `B4_mem` estimated 13.3 GB and needed 15.4 GB. The
   margin of 1.5 was added after `B4_mem`, whose estimate was too low.

## 9. MPI agreement

Every rank must take the same decision, or the collective solves deadlock:

- Rank 0 plans the layout and writes the files. The plan is broadcast (`from_root`, `broadcast_layout`).
- Sampled norms are reduced with `MPI_Allreduce` (§3), so the judge sees the same numbers on every rank.
- Rank-local checks are combined with `all_true`.
- A failure on rank 0 is raised on every rank (`Collective_error`).

## 10. Angular orders: findings

- **Per-domain angular orders** (import matching, layout §2) let the nucleus and the compactified domain stay coarser
  than the adapted pair. NS `CI2`: 6020 instead of 6500 points per field.
- **Gibbs-limited angular groups** (stars) stop at 17. Above that, the star surface's algebraic convergence makes
  steps worth less than their cost (NS `rapid`, §7).
- **Single angular steps:** angular orders take one ladder step per pass and never jump, so that each step is judged
  (§6-7) before the next one; an angular step multiplies the cost of every radial order of the group.
- **Nucleus floor** (§5.4): a nucleus coarser in angle than its pair would leave a one-sided matched interface where
  the matter fields are largest.
- **Interface jumps grow where angular orders differ inside one object:**
  - `B4`: a coarser angular layer between finer shells of one hole raised the hole-1 `P` jump to 2.5e-7. Re-solving
    with the hole's largest angular orders everywhere gave 3.6e-8.
  - `B3`: 1.6e-8 against 1.9e-9 at uniform 13.
  - `B4` re-solved at solver precision 1e-9 gives identical jumps: they come from truncation, not from the solver.

  These jumps stay far below the solution's own constraint error (§12.3), so making the angular orders equal per hole
  (+2 % to +14 % points) would buy nothing.

## 11. Configuration keys

| key | section | default | code |
|---|---|---|---|
| `refine` | `sequence_controls` | off | `CONTROLS::REFINE` |
| `refined_layout` | `sequence_controls` | written by the refinement (layout §6) | `REFINED_LAYOUT` |
| `max_resolution` | `sequence_settings` | 25 | `default_cap` |
| `max_angular_resolution` | `sequence_settings` | 25 | `default_angular_cap` |
| `max_shell_resolution` | `sequence_settings` | 17 | `default_shell_cap` |
| `refine_min_split_ratio` | `sequence_settings` | 1.25 | `default_min_split_ratio` |
| `refine_tolerance` | `sequence_settings` | 1e-7 | `default_tolerance` |
| `refine_constraint_tol` | `sequence_settings` | 1e-7 | `default_constraint_tol` |
| `refine_memory_retry` | `sequence_settings` | 0 | `Refinement_config::memory_retry` |
| `refine_max_passes` | `sequence_settings` | 6 | `default_max_passes` |
| `refine_min_gain` | `sequence_settings` | 4 | `default_min_gain` |
| `refine_slow_decay` | `sequence_settings` | 0.7 | `default_slow_decay_ratio` |
| `refine_accept_factor` | `sequence_settings` | 2 | `default_accept_factor` |
| `refine_samples` | `sequence_settings` | 1600 | `default_sample_points` |
| `refine_stall_gain` | `sequence_settings` | 2 | `default_stall_gain` |
| `refine_stall_low` | `sequence_settings` | 1.5 | `default_stall_low` |
| `refine_strict_from` | `sequence_settings` | 17 | `default_strict_from` |
| `refine_q_gibbs` | `sequence_settings` | 6 | `default_q_gibbs` |

`read_refinement_config` reads them. A missing or non-positive value keeps its default.
`refine_q_gibbs` and `refine_strict_from` also set the angular Gibbs exponent and cap.

**Fixed constants** (not settings):

| constant | value |
|---|---|
| `residual_floor` | 1e-10 |
| `residual_relative_floor` | 1e-6 |
| `harm_significance` | 0.1 |
| `keep_gain` | 1.1 |
| `trade_exponent` | 2 |
| `radial_q_skip_top` | 1 |
| `theta_skip_top` | 1 |
| `outer_shell_ratio` | 2 |
| sample edge width | 2 % |
| sample edge divisor | 4 |
| compactified margin | 1e-3 |
| `refined_binary_cost_growth` | 12 |
| `binary_memory_margin` | 1.5 |

## 12. Files, output and validation

### 12.1 Files

`<base>` is the converged solution of the refined stage, as written without refinement:

- `refinement_log.txt`: every pass with the following:
  - tails;
  - sampled constraints before and after, per region;
  - globals;
  - layout tables (layout §7);
  - the verdict and its reason;
  - group freezes;
  - memory decisions.
- `refinement/`:
  - the starting `<base>`;
  - `<base>.ref<p>` per pass, `<base>.ref<p>.reverted` for a reverted pass;
  - the setups `refine_setup<p>`;
  - the Newton checkpoints.
- The final refined solution replaces `<base>` in the output directory, with `refined_layout on`.

### 12.2 Unit tests

`codes/tests/fuka_solvers/` holds the unit tests:

- `test_refinement_layout`: isolated layouts. It checks:
  - transfer exact to round-off;
  - per-domain angular orders;
  - the pair guard;
  - groups;
  - admissibility;
  - verdicts;
  - memory freezes.
- `test_bin_bh_layout`, `test_bin_ns_layout`, `test_bhns_layout`: binary layouts and transfer.
- `test_solution_snapshot`: snapshot and restore.

### 12.3 Test matrix (52 runs)

The design uses one L9 orthogonal array per binary, over 4 factors with 3 levels. Every pair of levels appears
together. The fourth factor is the mode: `off`, on from res 9 (`on9`), on from res 11 (`on11`). All runs use the
default settings.

| set | runs | varied |
|---|---|---|
| BBH | B1-B9, Q1 | q 1 / 0.25 / 0.11 (Q1: 0.01), spins 0 / +-0.84 |
| BNS | N1-N9 | masses, EOS (polytrope, two tables), spins |
| BHNS | H1-H9, M1 | mass ratio 1 / 2 / 5, BH spin 0 / +-0.8, three stars; M1 a memory-limited rerun |
| BNS head-on | HO1-HO2 | off / on |
| isolated | I1-I8 | BH chi 0 / 0.5 / 0.85; NS L4 over EOS x mass x spin; NS_DIFFROT |
| regression | R1-R7 | the CI configs, refinement off, against the previous release |
| memory safety | S1-S6 | AddressSanitizer build, refinement on / off |

A suffix (`_gc`, `_tr`, `_tr2`, `_mem`) marks a rerun of a case with later refinement rules or for the memory estimate.

**Criteria:**

1. Exit 0 with the last stage's solution written.
2. No AddressSanitizer report.
3. Every pass is accepted, reverted with a reason, or memory-refused.
4. The final sampled constraints are at most the starting ones.
5. Caps: no group at 25, and Gibbs-limited star angular groups at most 17.
6. The interface jump criterion (below), and no nucleus coarser in angle than its pair.
7. Globals are logged per pass. Changes above 1e-5 are flagged, but this is not a pass condition.
8. Q1: no failed-solve revert, and split hole shells end at `N_r <= 17` unless unsplittable.
9. Memory: after a skip or refusal, the other groups keep refining, and predictions are logged.
10. The R rows match their references to tolerance.
11. Memory: the MUMPS peak per node stays below the usable memory, or the pass is refused and handled as in 9.

**Interface criterion (derived scaling):**

- On each hole / bispheric, star / bispheric and nucleus / pair interface, compute the largest jump of the first
  normal derivative of each metric field (`P`, `N`, `beta^i`).
- Divide it by that field's largest `|normal derivative|` on the interface.
- The result must not exceed the worst relative rms constraint of the final binary solution (§2, compactified domain
  excluded).

Rationale: import matching leaves a truncation-level jump wherever angular orders differ (layout §2). So the right
question is whether the interface error is as large as the solution's own error, not whether it grew.

An earlier growth rule (fail if a jump grows by more than 2x) failed `B3` and `B4` at relative jumps of 2e-7 and 1e-5,
while their constraints were 3e-4 and 8e-4.

> **Not found in prior work (N3).** An acceptance test that scales the derivative jump at spectral domain interfaces by
> the solution's own worst relative constraint violation. We did not find this in:
>
> - the DG estimators that include interface (mortar) jumps in the error indicator (arXiv:1907.01572 Sec. II E 2);
> - the matching conditions of Kadath (arXiv:0909.1228 Sec. 4.2).
>
> In FUKA it is a validation criterion of the test suite, not a run-time rule.

**Results** (case names as above):

- **Every run.** All 52 runs exit cleanly. S1-S6 have 0 AddressSanitizer reports. Example, S1 (BH): 4 passes
  accepted, `Ham` max 4.95e-3 to 2.91e-9, `Mom` max 1.11e-2 to 3.55e-9, 4680 points.
- **Regression:**
  - R1 BH agrees to 3.7e-14 and R2 NS to 1.0e-10;
  - R3 NS_DIFFROT agrees to 1.4e-10 (ci2, ci3) and 4e-8 (ci1 companions), except chi / Omega of the nearly
    non-rotating case, which differ by no more than they do between identical runs;
  - R4 NS_isotropic agrees to 1.8e-9, R5 BBH to 1.2e-10 and R7 BHNS to 4.3e-10;
  - R6 BNS differs, as intended: the previous release swapped the stars of an unequal-mass pair.
- **Changes driven by the matrix:**
  - criterion 5 failed in `I6`, `N4`, `H7` and `HO2` (star interior shell at 25), which led to the star-shell cap of
    §5.4;
  - criterion 4 failed in `H4`, `H6` and `H8`, and `B6` / `B7` kept passes without real gain, which led to the
    trade-off rule of §6 and the no-gain freeze of §7;
  - the growth form of criterion 6 failed `B3` / `B4`, which led to the scaled criterion above.

  The reruns under these rules (`*_gc`, `*_tr`, `N2_tr2`, `H8_tr2`) pass criteria 3-5. `H2` keeps hole shells at 25:
  they are too thin to split (radius ratio 1.42, halves 1.19 < 1.25) and still gained 8.9x, which is left as is.
- **Interface criterion.** Under the scaled criterion every matrix run passes. The smallest margins (jump against
  bound) are:

  | case | jump | bound |
  |---|---|---|
  | `N2_tr`, star 2 nucleus, `beta^1` | 1.2e-2 | 2.8e-2 |
  | `H6_tr` | 2.8e-3 | 1.5e-2 |
  | `B6` | 8.6e-4 | 1.1e-2 |

### 12.4 Continuous integration

`.hpc_ci_runs/` runs every solver's CI configs on a SLURM system: a first and a second run, plus, for NS, an APR4 star
above `M_TOV` (2.35, chi 0.6, res 11) for the setup of layout §5. `compare_ci_runs.py` compares the `.info` files with
a reference tree to a relative tolerance (default 1e-6). These runs use refinement off: they guard the layouts,
regrids and solvers. Refinement itself is covered by the unit tests and the test matrix above.

## 13. Not found in prior work

Searches covered:

- arXiv and the web for spectral and hp-adaptive refinement in numerical-relativity initial data: SpEC, SpECTRE,
  Elliptica, SGRID, COCAL, bamps, Celephais, LORENE, Kadath, FUKA;
- general hp-adaptivity (Mavriplis, Houston-Süli, Mitchell, Liu et al., Bammer-Schröder-Wihler);
- residual control (`bvp4c`).

Elliptica (arXiv:2109.14511), SGRID (arXiv:1910.09690) and COCAL (arXiv:1108.3065) describe fixed or user-set
resolutions, with no adaptive refinement in their abstracts. The SpECTRE elliptic solver papers (arXiv:2111.06767)
describe no AMR in their abstracts.

| item | what | closest prior work | difference |
|---|---|---|---|
| N1 (§6) | accept / revert of a refinement pass from a snapshot, judged on true constraints sampled between collocation points of the re-solved initial data | Celephais arXiv:2608.07653 (tail check after a subdivision); arXiv:1405.3693 (constraint + truncation AMR); arXiv:1506.01689 (ID p-AMR); arXiv:1907.01572 (hp DG, residual estimator); `bvp4c` (residual control between mesh points) | prior codes change resolution by indicator (some also coarsen, and Celephais checks a subdivision afterwards on its tails); none re-solves and reverts a refinement on the measured constraints |
| N2 (§6-7) | `g^2` trade-off between best gain and worst growth; per-group strict / lenient stall with look-ahead, the lenient rule chosen by the spectral slope; angular value from the limiting domain | Celephais arXiv:2608.07653; arXiv:1701.06920; Mavriplis ICASE 92-36; Houston-Süli 2005; Mitchell 2008; arXiv:2311.13255 (predicted reduction at equal cost); arXiv:2302.00575 | those strategies choose where and how to refine, or close a gate on a tail check; none weighs best gain against worst growth on the constraints or freezes groups with two slope-chosen thresholds |
| N3 (§12.3) | interface-jump test scaled by the solution's worst relative constraint | arXiv:1907.01572 (jump terms in the estimator); arXiv:0909.1228 Sec. 4.2 | a validation criterion against the solution's own error, not an estimator term |

Not claimed as new:

- the shell cap and split (SpEC, arXiv:1405.3693 Sec. 6.2);
- constraint-driven requests (arXiv:1405.3693 Sec. 6.1.4);
- tail indicators (Mavriplis; arXiv:1405.3693);
- the setup of stars above 0.99 `M_TOV` from a star below that mass, and the minimum resolution 11 (layout §5): these
  are engineering choices, explained there, and we did not search for precedents.

## 14. Bibliography

- **[Kadath]** P. Grandclément, "Kadath: a spectral solver for theoretical physics", J. Comput. Phys. 229, 3334
  (2010), arXiv:0909.1228, doi:10.1016/j.jcp.2010.01.005.
- **[FUKA]** L. J. Papenfort, S. D. Tootle, P. Grandclément, E. R. Most, L. Rezzolla, "A new public code for initial
  data of unequal-mass, spinning compact-object binaries", Phys. Rev. D 104, 024057 (2021), arXiv:2103.09911. Eqs.
  (1), (6), (8), (10)-(13), (37), (39), (40).
- **[FUKA-DR]** S. D. Tootle, T. P. Jacques, M. Cassing, "A new code for computing differentially rotating neutron
  stars", arXiv:2601.05176 (2026).
- **[SpEC-AMR]** B. Szilágyi, "Key elements of robustness in binary black hole evolutions using spectral methods",
  Int. J. Mod. Phys. D 23, 1430014 (2014), arXiv:1405.3693. Eqs. (51)-(58), Secs. 6.1, 6.1.4, 6.2.
- **[SpEC-ID]** S. Ossokine, F. Foucart, H. P. Pfeiffer, M. Boyle, B. Szilágyi, "Improvements to the construction of
  binary black hole initial data", Class. Quantum Grav. 32, 245010 (2015), arXiv:1506.01689. Sec. 2.2.
- **[DG-hp]** T. Vincent, H. P. Pfeiffer, N. L. Fischer, "A hp-adaptive discontinuous Galerkin solver for elliptic
  equations in numerical relativity", Phys. Rev. D 100, 084052 (2019), arXiv:1907.01572. Sec. II E 2.
- **[SpECTRE-ell]** N. L. Vu et al., "A scalable elliptic solver with task-based parallelism for the SpECTRE
  numerical relativity code", Phys. Rev. D 105, 084027 (2022), arXiv:2111.06767.
- **[bamps]** S. Renkhoff, D. Cors, D. Hilditch, B. Brügmann, "Adaptive hp-refinement for spectral elements in
  numerical relativity", Phys. Rev. D 107, 104043 (2023), arXiv:2302.00575. Sec. III B.
- **[Elliptica]** A. Rashti et al., "Elliptica: a new pseudo-spectral code for the construction of initial data",
  Phys. Rev. D 105, 104027 (2022), arXiv:2109.14511.
- **[SGRID]** W. Tichy, A. Rashti, T. Dietrich, R. Dudi, B. Brügmann, "Constructing binary neutron star initial data
  with high spins, high compactness, and high mass ratios", Phys. Rev. D 100, 124046 (2019), arXiv:1910.09690.
- **[COCAL]** K. Uryu, A. Tsokaros, "A new code for equilibriums and quasiequilibrium initial data of compact
  objects", Phys. Rev. D 85, 064014 (2012), arXiv:1108.3065.
- **[Mavriplis]** C. Mavriplis, "Adaptive mesh strategies for the spectral element method", ICASE Report 92-36 /
  NASA CR-189686 (1992), Sec. 2.1, Eqs. (2)-(3); published in Comput. Methods Appl. Mech. Engrg. 116, 77 (1994),
  doi:10.1016/S0045-7825(94)80010-3.
- **[Celephais]** H.-J. Kuan, "Celephais: efficient spectral initial data code for precessing compact binaries",
  arXiv:2608.07653v2 (2026). Secs. IV A (indicators), IV B (execution policy).
- **[LCLZ]** H. Liu, T. Cui, W. Leng, L. Zhang, "An hp-adaptive strategy for elliptic problems", arXiv:1701.06920
  (2017).
- **[HS]** P. Houston, E. Süli, "A note on the design of hp-adaptive finite element methods for elliptic partial
  differential equations", Comput. Methods Appl. Mech. Engrg. 194, 229 (2005), doi:10.1016/j.cma.2004.04.009.
- **[BSW]** P. Bammer, A. Schröder, T. P. Wihler, "An hp-adaptive strategy based on locally predicted error
  reductions", arXiv:2311.13255 (2023). Algorithm 1.
- **[Mitchell]** W. F. Mitchell, "Strategies for hp-adaptive refinement", AIP Conf. Proc. 1048 (ICNAAM 2008).
- **[bvp4c]** J. Kierzenka, L. F. Shampine, "A BVP solver based on residual control and the MATLAB PSE", ACM Trans.
  Math. Softw. 27, 299 (2001), doi:10.1145/502800.502801. As summarised in the MATLAB `bvp4c` documentation: "Mesh
  selection and error control are based on the residual of the continuous solution".
