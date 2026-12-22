\page configreadme Configurator
# Configurator

## Author(s) : Samuel D. Tootle

Maintainer(s):  
Samuel D. Tootle - tootle@itp.uni-frankfurt.de
License      : GPLv3+ for all other code 
--------------------------------------------------------------------------

# 1. Purpose

The Configurator (config) code was originally created to manage save a few variable scalars (`omega`) and fixing parameters (e.g. `mch`, `chi`), however, it has evolved to being an integral interface code to manage the construction of initial data.

The config code is based on [Boost](https://www.boost.org/) `ptree` library which allows for the creation, storage, and retrieval of a "tree" structure.  Currently, the used format is the proprietary `info` format which allows the use of comments using a semi-colon `;`.  With that said, they also support the use of XML and JSON, therefore, this change is in principle possible within the current framework.

However, storage of data requires some form of mapping in order to store and retrieve useful data quickly and in a meaningful way.  To this end the `$HOME_KADATH/include/Configurator/config_enums.hpp` repository was created to contain enums of physically motivated indicies which can be used for accessing array elements storing the related data.  But this information must also be written to file which means a meaningful map between an enum and string is required.  Such maps are then stored in `$HOME_KADATH/src/Utilities/Configurator/config_enums.cpp`.  This combination allows for easily extending the enum and map dictionaries very easily and without needing to refactor old code while, at the same time, providing physically motivated storage access making code more readable.  For example, accessing the spin of a neutron star is as simple as `bconfig(FUKA_Config::BCO_PARAMS::CHI)` (or `bconfig(CHI)` after `using namespace Kadath::FUKA_Config;`) once the config file has been ingested.

Finally, aside from storing scalar quantities and keeping tabs on book keeping elements, the config also includes various controls (on/off switches) and sequence settings (important values) that allow considerable control over how ID is generated and is the basis for how extreme binary ID has become automated.

# 2. Parameter Details

## Binary Parameters

Here we list the relevant binary parameters that can be tuned by the user within the config file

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

Here we list the relevant compact object parameters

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
  {"refine", REFINE},                 ///< Solution-driven refinement after the last stage
  {"refined_layout", REFINED_LAYOUT}, ///< Written by the refinement; do not set by hand
```

`new_initial_data` (`NEW_ID`) is still read, to distinguish BNS solutions older than v2.3, but no longer written.

For an isolated NS, `mb_fixed <value>` in the `ns` section fixes the baryonic mass instead of `madm` (see the NS
README).
In general a `<key>_fixed <value>` entry of a compact object chooses the parameter that fixes its mass (`mch`, `mirr`;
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

`sequence_settings` holds `solver_precision`, `solver_max_iterations` (20), `initial_resolution` (9) and the settings
of the adaptive refinement (`max_resolution`, `refine_tolerance`, ...), listed in section 6 of the FUKA README
(`codes/FUKA/README.md`).

