# Gaussian input files

Every input in `gaussian/` is reconstructed from the Gaussian output it produced. Gaussian echoes the Link 0 directives, the route section, the title card, the charge state and the input geometry of each job, so the input tree is rebuilt by `scripts/05_regenerate_inputs.py` rather than retyped.

## Layout

The tree mirrors `data/raw/`, with a path-safe method slug in place of the basis-set notation:

```
gaussian/optimization/B3PW91_6-31Gdp/M1.gjf
gaussian/frequency/B3PW91_6-31Gdp/M1.gjf
gaussian/static/B3PW91_6-31Gdp/M1.gjf
gaussian/static/CAM-B3LYP_6-31Gdp/M1.gjf
gaussian/static/CAM-B3LYP_6-31plusGdp/M1.gjf
gaussian/static/M06-2X_6-31Gdp/M1.gjf
gaussian/td_dft/CAM-B3LYP_6-31plusGdp/M1.gjf
gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf
```

Thirty inputs per directory, 240 in total. `input_manifest.csv` records the stage, the level of theory, the route written, the archived output each input was recovered from, and the provenance note.

## Geometries

`geometries/optimized_xyz/` carries the converged structure of the B3PW91/6-31G(d,p) frequency stage, taken from the final standard orientation of `data/raw/frequency/B3PW91_6-31G(d,p)/M*.out`. That stage re-optimizes at the tight convergence criterion before computing the Hessian, and it is the structure the static, TD-DFT and SHG jobs were run on: their echoed input geometries agree with it to 10⁻⁵ Å, the printed precision.

The preceding plain optimization stops at the default criterion and is a different structure. Over the library its global plane RMSD differs from the tight structure by up to 0.23 Å, so the deposited geometry is the tight one, and the geometric descriptors in `data/processed/` are computed from it.

Each regenerated input nevertheless carries the geometry echoed in its own output, so every input reproduces the job that produced it exactly.

## Two recorded deviations

1. **`geom=connectivity` is dropped from the optimization inputs.** The keyword makes Gaussian read a bond-order block after the geometry, and that block is not echoed in the output, so it cannot be recovered. The regenerated inputs carry the Cartesian geometry alone, which drives the same optimization. The manifest records the drop for all 29 inputs affected.

2. **M22 was optimized with a different route.** Its archived optimization output ran `Opt=(VeryTight,CalcFC,MaxCycles=512,MaxStep=5) Freq` under `SCF=(QC,MaxCycle=512)` rather than the plain `opt` route used for the other 29 molecules. The regenerated input carries M22's own route; `data/raw/file_manifest.csv` shows the difference.

## The read-in frequency

The dynamic SHG inputs end with the fundamental frequency that `CPHF=RdFreq` reads, `0.0428226997` a.u., obtained from 45.56335252 / 1064. Gaussian echoes the value it used to six decimals as `0.042823`, which agrees.

## Running a Gaussian input

```bash
g16 < inputs/gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf > M1.out
```

`slurm_templates/gaussian_single_job.slurm` submits one input; `slurm_templates/submit_all_inputs.sh` walks every stage in dependency order. Both should be adapted to the local cluster module and Gaussian installation.
