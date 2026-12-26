\page nsdiffrot Differentially Rotating Neutron Star
# Differentially Rotating Neutron Star (NS_DIFFROT) Initial Data (beta)

# 1. Overview

The NS_DIFFROT code generates isolated neutron stars in the same
conformally flat, maximally sliced XCTS formulation as the NS solver, but
the stars can be differentially rotating. The solver here is described in
[Tootle et al, 2026](https://arxiv.org/abs/2601.05176). By default,
differential rotation follows the KEH "j-constant" law (Komatsu, Eriguchi
& Hachisu 1989, MNRAS 239, 153; in the form used here arXiv:2601.05176
eq. (46))

    Omega = Omega_c - j / A^2

where `j = u^t u_phi` is the specific angular momentum.  The angular velocity therefore decreases from its central
value `Omega_c` towards the surface over a length scale `A`: `A -> infinity` is uniform rotation, while `A` comparable
to the equatorial radius is strong differential rotation.  The hydrostatic equilibrium is given by the
corresponding first integral (arXiv:2601.05176 eq. (47), from the general first integral eq. (41) with this law)

    H + ln(N) - ln(W) - j^2 / (2 A^2) = const

with the log-enthalpy `H`, lapse `N` and Lorentz factor `W` (XCTS form of `j`: arXiv:2601.05176 eq. (44); FUKA
formulation: arXiv:2103.09911).

Differentially rotating stars can be strongly deformed, therefore they are not fixed by the spin but by their shape:

- the mass (`madm`, or the baryonic mass with `mb_fixed`)
- the axis ratio `R_ratio = R_p / R_e` (polar over equatorial coordinate radius of the surface)
- the degree of differential rotation `A_ratio = A / R_e`

The law `uryu8`, whose angular velocity has its maximum inside the star, is described in
[Rotation laws](#rotation-laws).

The solver then determines `Omega_c`, `A`, `R_e` and the angular velocity field `Omega`.  The resulting spin,
angular momentum, masses and radii can be obtained from the reader.

# 2. Organization

1. `CMakeLists.txt` is the file needed by CMake to compile the codes
2. `compile` is a symbolic link to the script stored in `$HOME_KADATH/build_release` to ease compiling
3. `src` directory contains the relevant source files:
    - `solve.cpp`: the one and done solve code
    - `reader.cpp`: the reader can provide diagnostics from ID solutions that are computed from the ID
    - `setup_from_iso.cpp`: converts a solution of the quasi-isotropic solver ([NS_isotropic](../NS_isotropic/README.md)) into an XCTS initial guess

# 3. Base Usage

1. Generate the initial config file by running `solve` for the first time
2. Modify the initial config file based on ID characteristics you are interested in
3. Rerun (using parallelization) using this config file, e.g. `mpirun ./bin/Release/solve initial_ns.info`

# 4. Your first run!

1. Generate the initial config file by running `solve` for the first time
2. Rerun (using parallelization) using this config file, e.g. `mpirun ./bin/Release/solve initial_ns.info`
3. This will result in the generation of a pair of files containing the solution: `NS_DIFF_ROT.togashi.keh.madm.1.4.Ar.1e+06.Rr.1.s0.r09.<info/dat>`

We can deconstruct the name to make it understandable:

- `NS_DIFF_ROT.` denotes a converged NS solution after the `DIFF_ROT` stage
- `togashi` denotes the eosfile used in the ID construction
- `keh` denotes the differential rotation law
- `madm.1.4.`: the solution is fixed by an ADM mass of 1.4M
- `Ar.1e+06.Rr.1.`: `A_ratio = 1e6` and `R_ratio = 1`
- `s0`: the number of shells outside the star (`nshells`); solutions with another shell count are never reused
- `r09`: the base resolution, `9` collocation points in the radial and theta direction with `8` points in the phi direction (with refinement on, domains may have more; the reader prints the orders of each domain)
- `info`: The info file contains all the steering parameters, values used in creating the domain decomposition, EOS parameters, stored fields, stages, settings, and controls
- `dat`: The dat file is a binary file that contains the numerical space and the variable fields

The default configuration has `A_ratio = 1e6` and `R_ratio = 1`, i.e. a star rotating uniformly with a
spherical surface, which is a (nearly) non-rotating star (`chi` about 1e-4).  Aside from the diagnostics observed during the solver
stage, we can use the reader to verify the ID.  This can be done by running:

`./bin/Release/reader NS_DIFF_ROT.togashi.keh.madm.1.4.Ar.1e+06.Rr.1.s0.r09.info`

Which results in the following:

```
            Coord R_IN = +3.16650
               Coord R = [+6.33300, +6.33300]
           Coord R_OUT = +10.24700

               Areal R = +7.81037 [+11.53592km]
     Circumferential R = +7.81037 [+11.53592km]
         Mass Shedding = +1.00000
         Baryonic Mass = +1.55247
              ADM Mass = +1.40000 [+1.40000]
          ADM Momentum = +0.00027
                   Chi = +0.00014 [+0.00014]
                 Omega = +0.00001
       Central Density = +1.37465e-03
        Central log(h) = +2.31923e-01
      Central Pressure = +2.34621e-04
    Central dlog(h)/dx = +1.30445e-12
Central Euler Constant = -2.22178e-01
     Integrated log(h) = +186.26222
                  Beta = +0.00000

                    Mk = +1.40116, Diff: +8.30718e-04
                    Px = -0.00000
                    Py = -0.00000
                    Pz = -0.00000
```

<b>
Note: brackets denote the values stored in the config file that the solution was fixed by.
</b>

# 5. Understanding the NS_DIFFROT INFO file

Using your favorite text editor, you can open up the `initial_ns.info`.  We will go through the file,
but we'll discuss only the details relevant to differential rotation.  The EOS parameters, fields and sequence
settings are the same as for the [NS solver](../NS/README.md).

## NS Fixing parameters

```
ns
{
    chi 0
    madm 1.3999999999999999
    res 9
    eosfile togashi.lorene
    eostype Cold_Table
    differential_rotation
    {
        A_ratio 1000000
        R_ratio 1
        law keh
    }
}
```

- `madm`: the ADM mass of the star (`mb_fixed <value>` fixes the baryonic mass instead, see the
  [NS README](../NS/README.md))
- `chi`: the dimensionless spin, only used by the `uniform_rotation` stage
- `res`: the final global resolution of interest
- `differential_rotation`:
    - `law`: the rotation law, `keh` or `uryu8` (see [Rotation laws](#rotation-laws))
    - `R_ratio`: `R_p / R_e`, the axis ratio of the surface (`< 1`)
    - `A_ratio` (`keh`): `A / R_e`; `1e6` is uniform rotation, `~1` is strong differential rotation
    - `lambda1`, `lambda2`, `p`, `q` (`uryu8`): see [Rotation laws](#rotation-laws)

## Rotation laws

Both laws give the angular velocity as a function of the specific angular momentum `j = u^t u_phi`. Equations, sources
and derivations: `include/FUKA_Solvers/utilities/rotation_law/rotation_law_theory.md`.

- `keh` (default): `Omega = Omega_c - j / A^2`; `Omega` falls from the axis outwards. Parameter: `A_ratio`.
- `uryu8`: `Omega = Omega_c [1 + (j / (B^2 Omega_c))^p] / [1 + (j / (A^2 Omega_c))^(p+q)]` (arXiv:1709.02643 eq. (8));
  `Omega` rises to a maximum inside the star and falls towards the surface, as in the remnants of binary neutron star
  mergers. Parameters:
    - `lambda1`: `Omega_max / Omega_c` (`>= 1`)
    - `lambda2`: `Omega_eq / Omega_c` at the equator of the surface (`0 < lambda2 <= lambda1`)
    - `p`, `q`: integer exponents, `1` and `3` if they are not given

  The solver determines `A` and `B` and writes them to the config of the solution. `lambda1 = lambda2 = 1` is uniform
  rotation.

  Starting from a uniformly rotating star, the quasi-isotropic solver first raises the two ratios in steps at the first
  axis ratio; every step is kept as a solution file.  The 3D stage has no such steps, see
  [Large ratios in 3D](#large-ratios-in-3d).

  The maximum of `Omega` lies close to the axis and needs angular resolution.  Tested for a polytrope with `Gamma = 2`:

  | `p` | `q` | `lambda1` | `lambda2` | Use |
  |---|---|---|---|---|
  | 1 | 3 | 1.25 | 0.875 | 17 to 21 angular points |
  | 1 | 3 | 1.5 | 0.75 | masses, spin and `Omega_c` to about `1e-3` from `res 13`; the constraints need 21 (`2e-3`) to 25 (`8e-4`) angular points |
  | 1 | 3 | 2 | 0.5 | exploratory only: `Omega_c` to about `3e-2` at `res 21`, in 3D only by [stepped restarts](#large-ratios-in-3d) |
  | 1 | 3 | 3 | 0.5 | not usable: fails at `res 13` |
  | 2 | 3 | 2 | 0.5 | not usable: fails at some resolutions, `Omega_c` does not converge |

  Errors do not fall uniformly with `res` (theory §4.2): compare at least three resolutions.  The published model with
  `lambda1 2`, `lambda2 0.5` and `R_ratio 0.25` (arXiv:1709.02643, Model IV) has not been reproduced: its `Omega_c` still
  changes by 2 % between `res 33` and `res 41` of the quasi-isotropic solver.

For example

```
    differential_rotation
    {
        R_ratio 0.6
        law uryu8
        lambda1 1.5
        lambda2 0.75
    }
```

## Stages

```
stages
{
    differential_rotation on
    norot_bc on
    uniform_rotation on
}
```

- `norot_bc`: the non-rotating (TOV) solution
- `uniform_rotation`: a uniformly rotating solution fixed by `chi`
- `differential_rotation`: a differentially rotating solution fixed by `R_ratio` and the rotation law
- `total_bc`: accepted for configs from earlier versions and read as `uniform_rotation`

The last enabled stage is the one that is solved for.

## Relevant Controls

```
sequence_controls
{
    checkpoint off
    sequences on
    use_iso_solver on
}
```

- `checkpoint`: this will result in checkpoints being saved to file during each solving iteration
- `sequences`: this toggle is enabled by default and essentially tells the driver routine to start from scratch
- `use_iso_solver`: construct the initial guess with the 2D quasi-isotropic solver (recommended, see below)
- `refine`: refine the final solution from the solution itself (off by default); see the Refinement section of the
[FUKA README](../README.md) for its settings and output

# 6. Your Second run!

Now that you've generated the simplest case and we have a better understanding of the config file, we can try
something more interesting: a strongly differentially rotating star.

1. Open the initial config file in your favorite editor
2. Set
    - `madm 1.6`
    - `res 13`
    - `A_ratio 1`
    - `R_ratio 0.6`
3. Run (using parallelization) using this config file, e.g. `mpirun -np 40 ./bin/Release/solve initial_ns.info`

The steps of the quasi-isotropic solver (`R_ratio = 0.9 ... 0.6`), the conversion to XCTS and the XCTS solutions at
the resolutions 9, 11 and 13 take about 5 minutes on one 40-core node.  This results in the converged dataset of
`NS_DIFF_ROT.togashi.keh.madm.1.6.Ar.1.Rr.0.6.s0.r13.info/dat`.

We can of course verify that the ID matches our expectation using

`./bin/Release/reader NS_DIFF_ROT.togashi.keh.madm.1.6.Ar.1.Rr.0.6.s0.r13.info`

```
            Coord R_IN = +2.26125
               Coord R = [+4.52691, +7.54485]
           Coord R_OUT = +12.19594

               Areal R = +8.57376 [+12.66344km]
     Circumferential R = +9.30371 [+13.74157km]
         Mass Shedding = +0.54481
         Baryonic Mass = +1.75670
              ADM Mass = +1.60000 [+1.60000]
          ADM Momentum = +1.82151
                   Chi = +0.71153 [+0.71153]
                 Omega = +0.06535
       Central Density = +1.16317e-03
        Central log(h) = +1.67141e-01
      Central Pressure = +1.34110e-04
    Central dlog(h)/dx = +1.44034e-14
Central Euler Constant = -2.95147e-01
     Integrated log(h) = +193.95601
                  Beta = +0.11879

                    Mk = +1.59972, Diff: +1.74204e-04
                    Px = -0.00000
                    Py = -0.00000
                    Pz = -0.00000
```

`Coord R` is the [polar, equatorial] coordinate radius of the surface (`4.527 / 7.545 = 0.6`), and the resulting
spin is `chi = 0.71`.  `Mass Shedding` is the ratio of the radial log-enthalpy gradients at the equator and the
pole: 1 for a spherical star and 0 at the mass-shedding limit, where the equatorial surface forms a cusp.

# 7. How NS_DIFFROT ID is Generated

## Initial Setup with the quasi-isotropic solver

With `use_iso_solver on` (the default), the star is first solved with the 2D (axisymmetric) quasi-isotropic
solver of [NS_isotropic](../NS_isotropic/README.md):

1. the non-rotating (TOV) solution
2. a slowly, uniformly rotating solution (`chi = 0.1`)
3. the differentially rotating solution

These solutions are inexpensive (2D) and are kept as `NS_ISO_*` files.

### Automated iterative axis ratio

Large changes of the shape do not converge.  Therefore, if `R_ratio < 0.9`, the axis ratio starts at `0.9` and
is decreased in steps of `0.05` to the requested value.  Each step is solved, the grid is re-adapted to the new
surface, and the step is solved again, therefore there are two `NS_ISO_DIFF_ROT` files per axis ratio.  The number
before the resolution in their names is `Omega_c`.

## DIFF_ROT Stage

The final quasi-isotropic solution is interpolated onto the XCTS variables (conformal factor, lapse, shift,
log-enthalpy and `Omega`) of an adapted 3D grid, and the `DIFF_ROT` stage is solved.

### Automated resolution increase

Once the above procedures are completed and the input `res` is higher than the `initial_resolution`, the
solution is interpolated onto the higher resolution numerical grid(s) and the stage is solved again.

## Without the quasi-isotropic solver

With `use_iso_solver off`, the XCTS solver first computes a TOV and a slowly rotating (`chi = 0.1`) solution and
then solves the `DIFF_ROT` stage directly at the requested `R_ratio`.  There is no automated iterative axis ratio
in 3D, so this only converges for mildly deformed stars.

Existing quasi-isotropic solutions can also be converted by hand using

    ./bin/Release/setup_from_iso NS_ISO_DIFF_ROT.<...>.info

which writes `initns_xcts.info/dat`, an XCTS initial guess that `solve` accepts.

## Stars near the maximum mass

Fix the central enthalpy (`hc_fixed`) instead of the ADM mass: at fixed `R_ratio` the mass has a maximum along the
sequence, and no solution exists for a larger mass.

The 3D solver is conformally flat, NS_isotropic solves the full metric.  Near the maximum mass the two differ by a few
percent.  Example: Model DR of arXiv:1709.02643 (Table III; conformally flat, `keh`, `A_ratio 1`, `R_ratio 0.25`,
`Gamma = 2`), scaled to `K = 100` and compared at its maximum rest-mass density `1.0e-3`:

| | `Omega_c` | `M_ADM` | `M_0` | `J / M_ADM^2` |
|---|---|---|---|---|
| published | 0.0850 | 3.163 | 3.502 | 0.952 |
| NS_DIFFROT, `res 13` | 0.0845 | 3.165 | 3.502 | 0.952 |
| NS_isotropic, `res 21` | 0.0860 | 3.091 | 3.461 | 0.981 |

Compare with conformally flat publications through NS_DIFFROT only.  At `M_ADM 1.4` and `R_ratio 0.6` the difference is
below `1e-3` in `M_0` and about `3e-3` in the spin.

## Large ratios in 3D

With the `uryu8` law and `lambda1 2`, `lambda2 0.5` the first 3D solve does not converge (the residual becomes NaN) from the
quasi-isotropic solution.  Solve a weaker law first and restart from its solution:

1. solve with `lambda1 1.5`, `lambda2 0.75`
2. in the config of the solution (`NS_DIFF_ROT.<...>.info`, which has `sequences off`) raise `lambda1` by `0.125` and lower
   `lambda2` by `0.0625`
3. run `solve` on that config, and repeat from 2. with the new solution

## Refinement of the uryu8 law

The [adaptive refinement](../README.md) keeps the angular order of the star at `refine_strict_from` (17), which is
too low for the constraints of the `uryu8` law.  Raise the limit in the `sequence_settings`, up to `max_angular_resolution`:

```
sequence_settings
{
    refine_strict_from 25
}
```

For `lambda1 1.5`, `lambda2 0.75`, starting from a converged `res 17`, the pass from 17 to 21 angular points lowers the
largest relative constraint from `6.7e-3` to `1.9e-3`.  Its solve took 28 minutes on 160 cores of 5 nodes.  The memory
of all processes peaked at 428 GB, 123 GB of it on the fullest node; the MUMPS estimate in the output (196 GB) covers
the linear solver only.

The next pass from 21 to 25 angular points lowers it to `8.0e-4`, in 35 minutes on 120 cores of 10 nodes (12 ranks per
node, about 550 GB in total and 67 GB on the fullest node).  It was run with `refine_constraint_tol 1`, which raises only
the orders that the spectral tails ask for: the constraints of this law are limited by the angular order, and more
radial points would only add to the cost.

Spread the MPI ranks evenly over the nodes, e.g. with `--ntasks-per-node` in SLURM.  With only the numbers of nodes and
tasks given, SLURM may fill the first nodes and leave one rank on each of the others.  The fullest node then decides
whether a pass fits, and the refinement ends with the last accepted solution although the job has enough memory.

## Uniformly rotating stars

Disabling `differential_rotation` and enabling `uniform_rotation` computes uniformly rotating stars fixed by `chi`
in the same way as the [NS solver](../NS/README.md), including the automated iterative spin and mass (a star above
0.99 of the maximum TOV mass ends at resolution 11 or more, see the NS README).

<b>
Notes:

1. The Newton steps use the sparse solvers described in the [FUKA README](../README.md) (section 5); run with
`OMP_NUM_THREADS=1`.
</b>
