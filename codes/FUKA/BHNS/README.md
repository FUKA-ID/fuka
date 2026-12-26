\page bhnsxcts Black Hole - Neutron Star
# Neutron Star - Black Hole (BHNS)

# Overview

A considerable amount of the effort that went into the FUKAv2 solvers for the isolated objects (BH, NS) along with
the BBH and BNS solvers built up to constructing this solver.  The BHNS has the benefit of suffering from the sensitivity
of introducing a NS to a binary setup along with the resolution issues inherent to BH ID.  It has presented quite a challenge
even with a fairly abundant basis of literature on the topic, but, in the end, has become a work horse within my group.

With that said, if you have taken the time to work through the BBH and BNS v2 solvers, using the BHNS solver will feel quite familiar.

**Note:  When referring to `Mtot` below, we will be referring to the sum of the ADM mass of the TOV solution as measured
at infinite separation with that of the Christodoulou mass of the companion BH - `Mtot := (MADM_MINUS + MCH_PLUS)`
where plus and minus simply refer to their location on the x-axis.**

# Organization

1. `CMakeLists.txt` is the file needed by CMake to compile the codes
2. `compile` is a symbolic link to the script stored in `$HOME_KADATH/build_release` to ease compiling
3. `src` directory contains the relevant source files:
    - `solve.cpp`: the one and done solve code
    - `reader.cpp`: the reader can provide diagnostics from ID solutions that are computed from the ID

# Basic Usage

1. Generate the initial config file by running `solve` for the first time
2. Modify the initial config file based on ID characteristics you are interested in
3. Rerun (using parallelization) using this config file, e.g. `mpirun ./bin/Release/solve initial_bhns.info`

# Your first run!

1. Generate the initial config file by running `solve` for the first time
2. Rerun (using parallelization) using this config file, e.g. `mpirun ./bin/Release/solve initial_bhns.info`
3. This will result in the generation of a pair of files containing the solution: `BHNS_ECC_RED.togashi.35.0.0.2.8.q1.o<ecc_omega>.a<adot>.r09.<info/dat>`

**Note: In the event you have learned about generating FUKA ID in the recommended order as discussed in the
[FUKA README](../README.md) and
you have not disabled `centralized_cos`; you can look into the solver output to find that the solution of the 1.4M NS generated
in the previous runs has been reused.**

We can deconstruct the name to make it understandable:

- `BHNS_ECC_RED.` denotes a converged BHNS solution after the eccentricity reduction stage is completed which uses
3.5th order PN estimates for the orbital frequency and radial infall velocity. This is meant to distinguish the solution
from earlier stages which will be discussed later. This also distinguishes it from checkpoints that can be turned on which
are saved to file during each iteration of the solver
- `togashi`: the leading name of the eosfile
- `35`: separation distance in geometric units!
- `0.0.`: In this case, both objects are not spinning
- `2.8.q1`: the total mass is `2.8` with mass ratio `1`
- `o<ecc_omega>.a<adot>`: the orbital frequency and radial velocity parameter used in the stage (six significant
digits), so solutions with a different orbit are kept side by side. Only the `ECC_RED` names have this part
- `r09`: the base resolution, `9` collocation points in the radial and theta direction with `8` points in the phi direction (with refinement on, domains may have more; the reader prints the orders of each domain)
- `info`: The info file contains all the steering parameters, values used in creating the domain decomposition, stored fields, stages, settings, and controls
- `dat`: The dat file is a binary file that contains the numerical space and the variable fields

The default configuration for BHNS has a total mass of 2.8M and is non-spinning.
Aside from the diagnostics observed during the solver stage, we can use the reader
to verify the ID.  This can be done by running:

`./bin/Release/reader BHNS_ECC_RED.togashi.35.0.0.2.8.q1.o*.r09.info`

Which results in the following:

```
###################### Neutron Star ######################
            Center_COM = (-17.49047, 0, 0)
            Coord R_IN = +3.17083
               Coord R = [+6.01366,+6.13651] ([+8.88217,+9.06363] km)
           Coord R_OUT = +10.05533
               Areal R = +7.79369 [+11.51127km]
     Circumferential R = +7.90919e+00 [+1.16819e+01km]
         Mass Shedding = +9.70740e-01
                 NS Mb = +1.55245 (+0.51779,+1.03467,)
     Isolated ADM Mass = +1.40000
      Quasi-local Madm = +1.38018 Diff:+0.01416
         Quasi-local S = -0.00000
                   Chi = -0.00000 [+0.00000]
                 Omega = +0.00003
             Local P_y = -0.07270
             Local P_x = +0.00864
       Central Density = +1.37442e-03
        Central log(h) = +2.31849e-01
      Central Pressure = +2.34492e-04
    Central dlog(h)/dx = -1.06690e-19
Central Euler Constant = +7.60029e-01
     Integrated log(h) = +186.24450

###################### Black Hole ######################
            Center_COM = (+17.50953, 0, 0)
            Coord R_IN = +0.58273
               Coord R = +1.15114 [+1.70023km]
                SHELL1 = +2.67859
                SHELL2 = +4.98071
           Coord R_OUT = +10.05533
               Areal R = +2.80000 [+4.13560km]
                LAPSE = [+0.39858, +0.42687]
                  PSI = [+1.55731, +1.56188]
                  Mirr = +1.40000
                   Mch = +1.40000 [+1.40000]
                   Chi = +0.00000 [+0.00000]
                     S = +0.00000
             Local P_y = +0.00977
             Local P_x = +0.00241
                 Omega = +0.00679

###################### Binary ######################
                     Q = +1.00000
            Separation = +35.00 [+12.50] (+51.69km)
         Orbital Omega = +0.00732
            Komar mass = +2.77793
              Adm mass = +2.77619, Diff: +0.00063
            Total Mass = +2.80000 [+2.80000]
           Adm moment. = +8.13643
        Binding energy = -0.02381
            Minf * Ome = +0.02051
            E_b / Minf = -0.00850
               ADM P_x = +2.47860e-16
               ADM P_y = +1.43181e-15
               ADM P_z = +0.00000e+00
                  COMx = +0.00953, A-COMx = +0.00081
                  COMy = -0.06490, A-COMy = -0.06540
                A-COMz = +0.00000
```

The first two blocks contain information related to the component objects.
These details are covered in the
[NS README](../NS/README.md) and the
[BH README](../BH/README.md).
The only additional parameter is the `Center_COM`.
This is the coordinate center of each object when shifted by the
"center-of-mass" of the binary or, more specifically, the location of the axis of rotation
for the binary that can approximate a quasi-stationary solution.

The third block contains information specifically related to the binary
- `q`: mass ratio such that `q <= 1`
- `Separation`: coordinate separation `d [d/Mtot] (d in km)`
- `Orbital Omega`: orbital frequency of the binary
- Komar mass
- ADM quantities
- `E_b / mu`: Binding energy normalized by the reduced mass
- `COM<x/y>`: shift in the coordinates to find a helical killing vector
- `A-COM<x/y/z>`: A numerical calculation of the COM based on the analytical prescription of Ossokine et al. (arXiv:1506.01689)

**Note: The `Diff` noted by the ADM mass is the symmetric difference between the ADM and Komar mass.**

# Understanding the BHNS INFO file

Using your favorite text editor, you can open up the `initial_bhns.info`.  We will go through the file,
but we'll discuss only the details relevant to the BHNS case.  For details on all the parameters you can
read more in the [Configurator README](../../../include/Configurator/).

<b>
Notes:

1. It is always best practice to generate new ID using the `initial_bhns.info`.  Using old initial
data unless for very small changes in `chi` is inefficient.

2. In FUKAv2.2 a minimal Config file was introduced such that only the basic fixing parameters most
relevant to users are shown.  This minimal Config file can be bypassed by running:

    solve full

to obtain the full Config file. Although useful for development, there is little advantage to using
the full Config.

</b>

## BHNS Fixing parameters

```
binary
{
    distance 35
    outer_shells 0
    res 9
    ns1
    {
        chi 0
        madm 1.3999999999999999
        res 9
        eosfile togashi.lorene
        eostype Cold_Table
    }
    bh2
    {
        chi 0
        mch 1.3999999999999999
        res 9
    }
}
```

During the various steps to construct the initial binary guess
the parameters for each object are copied to construct the isolated solutions as discussed
in detail in the respective readmes ([NS README](../NS/README.md),
[BH README](../BH/README.md)) -
the same fixing parameters also apply for the BHNS.  The relevant parameters to discuss are

- `res` The resolution shown for the individual compact objects is the highest resolution the *isolated* dataset will be solved at.  This can be important for TOV solutions as the total baryonic mass is sensitive to the resolution.  `res 11` is recommended for
production runs for neutron stars.
- `n_inner_shells` (NS only, default `0`): shells inside the star, splitting the star's interior evenly between the
nucleus radius `rin` and the surface. With inner shells the binary starts from the uniform space (not from the refined
isolated layouts), and refinement (`refine on`) is not supported: such a config is rejected before anything is solved.

The fixing parameters most relevant to the binary are

- `distance`: this is in geometric units! It is important to pick something reasonable.  A general rule for a binary with
a few orbits is `distance = 10 * Mtot`, however this strongly depends on `q` and the spins of component objects
- `outer_shells`: This allows for additional shells to be placed near the compactified domain.  This can be helpful
for more accurate quasi-equilibrium ID at lower resolution, but otherwise can be ignored and left to `0`
- `q`: this parameter is computed.  Changing it by hand does nothing
- `res`: global resolution of the binary!
- `adot`: (optional) This is the radial infall velocity parameter when performing eccentricity reduction.  This will be discussed more in the eccentricity reduction section below
- `ecc_omega`: (optional) This is the fixed orbital velocity parameter used when performing eccentricity reduction.  This will be discussed more in the eccentricity reduction section below

## Fields

```
fields
{
    conf on
    lapse on
    shift on
    logh on  ; log specific enthalpy
    phi on   ; fluid velocity potential
}
```

Within the full Config or the output solutions, `Fields` document the fields that are used in the solver and stored in the `dat` file.  Changing this has no impact.

## Stages

```
stages
{
    total_bc on     ; hydrostatic-equilibrium stage
    ecc_red on      ; eccentricity reduction stage - hydro-rescaling with fixed `global_omega` and `adot`
}
```

The BHNS solver has only these two stages. Other stage keys (e.g. `total` from older configs) are ignored with a
warning that names the supported stages; a config without `total_bc` or `ecc_red` is rejected.

## Relevant Controls

```
sequence_controls
{
    centralized_cos off
    checkpoint off
    corot_binary off
    fixed_lapse off
    resolve off
    sequences on
    use_pn off
}
```

- `checkpoint`: this will result in checkpoints being saved to file during each solving iteration - mainly helpful for high
resolution binary ID where walltimes or server failures are a concern prior to a converged solution being obtained
- `corot_binary`: the objects are no longer fixed based on `chi` and instead provide a corotating ID solution
- `fixed_lapse`: toggling this control enables a fixed lapse on the horizon - not recommended
- `sequences`: this toggle is enabled by default and essentially tells the driver routine to start from scratch.
If this is enabled when attempting to use a previous solution, the previous fields and numerical space (i.e. the `dat` file) is ignored
- `use_pn`: toggle whether to always use 3.5PN estimates.  It is important to ensure this is off if the user wants to specify their own `adot` and `ecc_omega` parameters by hand (e.g. for iterative eccentricity reduction)
- `resolve`: solve every stage of the binary and of its isolated compact objects again instead of reusing previous solutions. `ecc_red` is always solved again
- `centralized_cos`: stores all implicit COs into `$HOME_KADATH/COs`
- `refine`: refine the final solution from the solution itself (off by default); see the Refinement section of the
[FUKA README](../README.md) for its settings and output

## Sequence Settings

```
sequence_settings
{
    solver_max_iterations 15
    solver_precision 1e-08
    initial_resolution 9
}
```

- `solver_max_iterations`: set the number of iterations not to be exceeded
- `solver_precision`: Determines what is the maximum precision allowed by the solver that determines whether or not the solution has converged
- `initial_resolution`: the resolution to use when solving the binary initially before regridding to a higher
resolution

# Your Second run!

Now that you've generated the simplest case and we have a better understanding of the Config file, we can try something more interesting

1. Open the initial config file in your favorite editor
1. Set `distance 35`
1. (optional) set `res 11`
1. For `ns1` set:
    - `madm 1.18`
    - `chi 0`
    - `res 11`
1. For `bh2` set:
    - `mch 2.42`
    - `chi 0.52`
1. Run (using parallelization) using this config file, e.g. `mpirun ./bin/Release/solve initial_bhns.info`

This time around we see the iterative `chi` increase being done for the NS and BH, but overall the only changes
observed are related to the isolated solvers.  The binary solver itself is consistent.

This results in the converged dataset of `BHNS_ECC_RED.togashi.35.0.0.52.3.6.q0.487603.o<ecc_omega>.a<adot>.r11.info/dat`, however, the other implicit solutions have been saved as well:

1. `BHNS_TOTAL_BC_FIXED_OMEGA.`: is the initial solution after the import of the two isolated solutions have been solved in the binary space for a fixed COM and orbital frequency.
The hydro fields are simply rescaled to enforce the
specified baryonic mass, but the fluid is not in hydrostatic equilibrium
2. `BHNS_TOTAL_BC.`: this is the quasi-equilibrium solution in hydrostatic equilibrium with the ADM linear momenta and the orbital frequency being fixed by the force-balance equation for the NS and varying the COM
3. `BHNS_ECC_RED.`:  The final solution is one where the orbital frequency and radial infall velocity is fixed to either 3.5th order PN estimates matched to the ADM angular momentum of the `TOTAL_BC` stage or the values for `adot` and `ecc_omega` are used in the case of iterative eccentricity reduction

We can of course verify that the ID matches our expectation using

`./bin/Release/reader BHNS_ECC_RED.togashi.35.0.0.52.3.6.q0.487603.o*.r11.info`

```
###################### Neutron Star ######################
            Center_COM = (-23.58367, 0, 0)
            Coord R_IN = +2.97660
               Coord R = [+5.96194,+6.22697] ([+8.80578,+9.19723] km)
           Coord R_OUT = +9.98109
               Areal R = +7.74450 [+11.43862km]
     Circumferential R = +7.98989e+00 [+1.18011e+01km]
         Mass Shedding = +9.33739e-01
                 NS Mb = +1.28557 (+0.36425,+0.92132,)
     Isolated ADM Mass = +1.18000
      Quasi-local Madm = +1.15772 Diff:+0.01889
         Quasi-local S = +0.00000
                   Chi = +0.00000 [+0.00000]
                 Omega = +0.00007
             Local P_y = -0.10622
             Local P_x = +0.02195
       Central Density = +1.22236e-03
        Central log(h) = +1.84261e-01
      Central Pressure = +1.58415e-04
    Central dlog(h)/dx = +8.07874e-22
Central Euler Constant = +7.57844e-01
     Integrated log(h) = +141.97212

###################### Black Hole ######################
            Center_COM = (+11.41633, 0, 0)
            Coord R_IN = +0.94393
               Coord R = +1.79588 [+2.65251km]
                SHELL1 = +3.79279
           Coord R_OUT = +9.98109
               Areal R = +4.66020 [+6.88312km]
                LAPSE = [+0.37045, +0.39455]
                  PSI = [+1.60049, +1.62200]
                  Mirr = +2.33010
                   Mch = +2.42000 [+2.42000]
                   Chi = +0.52000 [+0.52000]
                     S = +3.04533
             Local P_y = +0.01717
             Local P_x = -0.00002
                 Omega = -0.04982

###################### Binary ######################
                     Q = +0.48760
            Separation = +35.00 [+9.72] (+51.69km)
         Orbital Omega = +0.00807
            Komar mass = +3.57132
              Adm mass = +3.56819, Diff: +0.00088
            Total Mass = +3.60000 [+3.60000]
           Adm moment. = +13.79017
        Binding energy = -0.03181
            Minf * Ome = +0.02906
            E_b / Minf = -0.00884
               ADM P_x = -1.01529e-14
               ADM P_y = +5.15238e-15
               ADM P_z = +0.00000e+00
                  COMx = -6.08367, A-COMx = -6.05688
                  COMy = -0.03278, A-COMy = -0.10290
                A-COMz = +0.00000
```

# How BHNS ID is Generated

## Initial Setup

To generate the initial setup for the binary ID, we first need to make some guesses based on the input
ADM masses and the coordinate separation

  1. `COM` - An estimate of the center-of-mass: this is purely Newtonian
  2. `global_omega` - An estimate of the orbital frequency: 3.5th PN estimate

Once these estimates are computed an interface code is ran
which

- solves each component configuration in isolation.
- obtains boosted isolated solutions using the estimated `global_omega` (each star with the [NS solver](../NS/README.md): `norot_bc`, `uniform_rotation`, then the boost)

At this point, the binary numerical space and fields are constructed and the isolated
solutions are interpolated onto
the new grid using the idea of superimposed solutions.  Specifically:

- a decay parameter `decay_limit := w` is chosen such that `w = distance / 2`
- the fields are interpolated such that the solutions decay exponentially away from each object as, e.g.
`decay_rate = exp(-(r_NS / w)^4)`, where `r_NS` is the coordinate distance from the NS
- The resulting value at a given point is then simply the sum of the background with the deviations from the background from the isolated solutions

For example, if we wanted to compute the initial guess for the lapse at a given point `x`, it would be

`lapse(x) = 1. + decay_rate_NS * (lapse_NS(x) - 1.) + decay_rate_BH * (lapse_BH(x) - 1.)`

This is then repeated for all fields in all numerical domains, with the compactified domain set to the asymptotic
values of the fields, i.e. `lapse = psi = 1`, `log(h) = shift^i = 0`.

## Initial Solution

Once the initial guess has been setup for the BHNS, the first solver stage solves the full XCTS
system of equations consistently and all at once using a fixed orbital velocity, however,
with regards to a NS source,
the matter is simply rescaled to achieve the desired baryonic mass.  The reason for this is two fold:

  1. The spacetime fields need to settle to a more accurate estimate before resolving the matter consistently
  2. The fluid velocity potential field `phi` needs to be initialized to the binary configuration

The output file from this stage, `BHNS_TOTAL_BC_FIXED_OMEGA.`, can readily be
discarded once a solution from a later stage is obtained.

## Hydrostatic Equilibrium

Now with a more stable background, the matter becomes a variable field and is allowed to be solved for
consistently in order to obtain a solution in hydrostatic equilibrium. Now
`global_omega` is determined by- and the ADM linear momenta are minimized by- using the force-balance equation
and varying the COM.

**Note: in the event one wants to later increase the resolution or make iterative changes
(e.g. make small changes to the MADM, MB, CHI of one or both stars),
it can only be done using the solution from this stage, `BHNS_TOTAL_BC.*<info/dat>`,
as the initial starting point.  Reusing the solutions from the hydro-rescaling stage
will more often than not cause the solution to diverge or lead to unphysical results in the numerical
evolution.  Therefore, these solutions can be useful to retain.**

### Automated resolution increase

In the event the binary resolution was set to something higher than the sequence_setting `initial_resolution`,
the automated increase resolution will take place here and resolve the binary in hydro-static equilibrium.
This is very important as increasing the resolution from a solution from a matter-rescaling stage will result
in a very inconsistent description of the fluid as it will include numerical errors from the interpolated solution at lower resolution.
`TOTAL_BC` is solved at every resolution, `ECC_RED` at the final one only. If `total_bc` is not enabled, the
resolution cannot be increased: a run whose resolution is below `res` stops with an error.

## Eccentricity Reduction

Using either 3.5PN estimates (with spin-orbit and spin-spin terms, matched to the ADM angular momentum of the previous
stage, see `include/FUKA_Solvers/utilities/pn_orbit_theory.md`) or, in the case of iterative eccentricity reduction,
`ecc_omega` and `adot` from the config file,
a final stage of matter rescaling is performed based on the changes introduced by
`ecc_omega` and `adot`.  This is the recommended
solution to use for evolutions and it is stored with a filename title of `BHNS_ECC_RED.*<info/dat>`
