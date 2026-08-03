# Gaussian input files

This directory contains the Gaussian input files for every calculation stage.

## Production dynamic-SHG inputs

- `gaussian/dynamic_shg/1064nm/`: 30 M1–M30 inputs for `Polar=DCSHG CPHF=RdFreq` at a 1064 nm fundamental (`0.0428226997` a.u.).
- `gaussian/dynamic_shg/532nm_selected/`: seven selected inputs at a 532 nm fundamental (`0.0856453995` a.u.).

The route section, charge/multiplicity, and final Cartesian geometry were recovered from the deposited Gaussian output archive records. The read-in frequencies are the exact values documented for the completed calculations.

## Reconstructed restart inputs for the earlier stages

The original pre-optimization starting geometries and original text input files for the first 90 jobs were not present in the active working bundle. To make the repository operational, reproducibility/restart inputs were generated from the final optimized geometries recovered from the dynamic-SHG outputs:

- `gaussian/optimization_restart/`: geometry re-optimization/restart inputs.
- `gaussian/static_nlo/`: gas-phase B3PW91/6-31G(d,p) `Polar` inputs.
- `gaussian/td_dft_cyclohexane/`: TD-B3PW91/6-31G(d,p), IEFPCM cyclohexane, 10 singlet-state inputs.
- `geometries/optimized_xyz/`: M1–M30 final geometries.

These restart files reproduce the reported computational protocol from the deposited final structures, but they are not claimed to be byte-identical copies of the unavailable original starting-input files. This distinction is recorded in `input_manifest.csv`.

## Running a Gaussian input

```bash
g16 < inputs/gaussian/dynamic_shg/1064nm/M1_1064nm.gjf > M1_1064nm.out
```

Generic SLURM templates are provided in `slurm_templates/` and should be adapted to the local cluster module and Gaussian installation.
