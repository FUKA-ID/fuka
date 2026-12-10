\page bnsheadon Head-on Binary Neutron Star
# BNS_headon (alpha)

Head-on collision of two neutron stars from rest, solved by the BNS solver (`BNS_XCTS`) with only its `headon`
stage. The code shares the BNS reader (`src/reader.cpp` links to `../BNS/src/reader.cpp`); see the
[BNS README](../BNS/README.md) for the config parameters, the isolated stars and the reader output.

1. Running `./bin/Release/solve` without arguments writes the initial config `initial_bns.info` (distance 50, stage
   `headon` only).
2. `mpirun ./bin/Release/solve initial_bns.info` solves the isolated stars, superposes them without orbital motion
   and solves the `HEADON` stage: the matter is rescaled to keep the baryonic masses, the center-of-mass shifts stay
   fixed, and the resolution is stepped up to the final `res`.
3. The solution is written as `BNS_HEAD_ON.<eos>.<distance>.<chi1>.<chi2>.<Mtot>.q<q>.r<res>.info/dat`.

With `refine on` in `sequence_controls`, the `HEADON` solution is refined after the last resolution step; see the
Refinement section of the [FUKA README](../README.md).
