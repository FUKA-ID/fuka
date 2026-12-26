\page configreadme Configurator
# Configurator

## Author(s) : Samuel D. Tootle

Maintainer(s):
Samuel D. Tootle - tootle@itp.uni-frankfurt.de
License      : GPLv3+
--------------------------------------------------------------------------

# 1. Purpose

The Configurator (config) code was originally written to store a few variable scalars (e.g. `omega`) and fixing
parameters (e.g. `mch`, `chi`). It has since become the central interface for controlling the construction of initial
data (ID).

The config code is based on the [Boost](https://www.boost.org/) property tree library (`ptree`), which creates, stores
and reads a tree structure. The files use Boost's own `info` format, which allows comments after a semicolon `;`. Boost
property trees can also be read from and written to XML and JSON, so another format could be supported within the
current framework.

The data are stored in arrays. `$HOME_KADATH/include/Configurator/config_enums.hpp` contains the enums, named after
the physical quantities, that index these arrays. The maps between each enum and the key written to the file are in
`$HOME_KADATH/src/Utilities/Configurator/config_enums.cpp`. A new parameter therefore only needs a new enum entry and a
new map entry, without changes to existing code, and the code that uses it stays readable. For example, accessing the
spin of a neutron star is as simple as `bconfig(FUKA_Config::BCO_PARAMS::CHI)` (or `bconfig(CHI)` after
`using namespace Kadath::FUKA_Config;`) once the config file has been read.

Besides scalar quantities and bookkeeping data, the config holds controls (on/off switches) and sequence settings
(numerical values). They determine how the ID is generated and are the basis for the automated construction of extreme
binary ID.

# 2. Parameter Details

## Binary Parameters

The main binary parameters in the config file are:

```
  {"res",BIN_RES},              ///< Resolution
  {"distance",DIST},            ///< Separation distance
  {"global_omega",GOMEGA},      ///< Orbital angular frequency
  {"com",COM},                  ///< Center of mass shift along X axis
  {"comy",COMY},                ///< COM along y axis
  {"rext", REXT},               ///< fixed exterior radius (~2*DIST)
  {"q", Q},                     ///< Mass ratio
  {"adot", ADOT},               ///< Radial infall velocity (for eccentricity reduction)
  {"ecc_omega", ECC_OMEGA},     ///< Fixed omega used for eccentricity reduction
  {"outer_shells", OUTER_SHELLS}, ///< Number of shells before compactified domain
```

## Compact Object Parameters

The main compact object parameters are:

```
  {"res",BCO_RES},              ///< Resolution
  {"nshells",NSHELLS},          ///< Number of spherical shells that can be added around the compact object for additional local resolution
  {"omega",OMEGA},              ///< Angular frequency
  {"chi",CHI},                  ///< Dimensionless spin
  {"mirr",MIRR},                ///< Irreducible Mass
  {"mch",MCH},                  ///< Christodoulou Mass
  {"mb",MB},                    ///< Baryonic Mass
  {"nc",NC},                    ///< Central Density
  {"hc",HC},                    ///< Central specific Enthalpy
  {"fixed_lapse",FIXED_LAPSE},  ///< fixed lapse on the BH horizon
  {"madm",MADM},                ///< MADM of the isolated NS
  {"ql_madm",QLMADM},           ///< quasi-local MADM from the BNS solver
  {"dim",DIM},                  ///< Dimension of the grid (2D/3D)
  {"fixed_omega", FIXED_BCOMEGA},///< fixed Angular frequency - chi is ignored
  {"velx",BVELX},               ///< Boost along X - Fix Px
  {"vely",BVELY},               ///< Boost along Y - Fix Py
  {"decay_limit", DECAY},       ///< Decay limit to use when importing BCOs into binary
  {"n_inner_shells",NINSHELLS}, ///< Shells inside a NS - binary only
```

## EOS Parameters

```
  {"eostype",EOSTYPE}, ///< Options are currently: Cold_PWPoly, Cold_Table
  {"eosfile",EOSFILE}, ///< Polytrope or Tabulated EOS file
  {"h_cut",HCUT}, ///< value to cut the specific enthalpy (0 is default)
  {"interpolation_pts", INTERP_PTS} ///< number of points to use for interpolating the table
```

## Controls

```
  {"use_pn", USE_PN},                 ///< Use 3.5PN eccentricity parameters - replaces ADOT and ECC_OMEGA once per run
  {"sequences", SEQUENCES},           ///< Generate ID from scratch (new setup)
  {"checkpoint", CHECKPOINT},         ///< Save checkpoints during each Newton iteration
  {"corot_binary", COROT_BIN},        ///< Purely corotating binary
  {"fixed_lapse", USE_FIXED_LAPSE},   ///< Fixed lapse boundary condition on black holes
  {"resolve", RESOLVE},               ///< Solve again even if a converged solution exists
  {"centralized_cos", SAVE_COS},      ///< Save compact object solutions to a central location for reuse
  {"use_iso_solver", USE_ISO_SOLVER}, ///< Isolated NS (NS_DIFFROT): quasi-isotropic initial guess; ignored by binaries
  {"refine", REFINE},                 ///< Solution-driven refinement (BNS, BHNS: before the rescaling stages)
  {"refined_layout", REFINED_LAYOUT}, ///< Written by the refinement; do not set by hand
```

`new_initial_data` (`NEW_ID`) tells the BNS reader which file format a solution has. It is no longer written. For a
config with a `metadata` section the code sets it from `fuka_version` (off for versions older than v2.2, on otherwise)
and ignores the key; only a config without that section uses the key.

For an isolated NS, `mb_fixed <value>` in the `ns` section fixes the baryonic mass instead of `madm` (see the NS
README).

In general, a `<key>_fixed <value>` entry of a compact object chooses the parameter that fixes its mass (`mch`, `mirr`;
`hc`, `nc`, `madm`, `mb`) or spin (`omega`, `chi`, `jadm`); only one of each is allowed, and the defaults are `mch` or
`madm`, and `chi`. `bco_sequence.hpp` (`FUKA_Solvers/utilities/sequences`) reads them for an isolated object or a binary
companion. In 3.0.0 only the isolated NS solvers act on them (through `ns_sequence`); the BH and binary solvers ignore
them.

## Stages

Each solver writes and reads its own stage keys in `stages` (a binary solver ignores a stage it does not have, with a
warning):

| Solver | Stages |
|---|---|
| BH | `total_bc`, `linboost` |
| NS | `norot_bc`, `uniform_rotation` (older configs: `total_bc`, read as `uniform_rotation`) |
| NS_DIFFROT, NS_isotropic | `norot_bc`, `uniform_rotation`, `differential_rotation` |
| BBH, BHNS | `total_bc`, `ecc_red` |
| BNS | `total`, `total_bc`, `ecc_red` (`preconditioning` is set by a new setup) |
| BNS_headon | `headon` |

## Sequence settings

`sequence_settings` holds (defaults in parentheses):

- `solver_precision` (1e-8)
- `solver_max_iterations` (15; 20 in new NS_isotropic configs)
- `initial_resolution` (9)
- adaptive refinement settings (`max_resolution`, `refine_tolerance`, ...), listed in section 6 of the FUKA README
  (`codes/FUKA/README.md`).

