# NLO multidescriptor screening workflow

Reproducible analysis of static and frequency-dependent first hyperpolarizability in thirty π-conjugated organic molecules (M1–M30), by two response measures: the contracted vector Gaussian reports, and the hyper-Rayleigh scattering amplitude and depolarization ratio obtained from the full Cartesian tensor.

Every number and every figure in this repository is derived from the deposited Gaussian 16 outputs under `data/raw/`. One run re-parses all 240 outputs, rebuilds the processed descriptor tables, regenerates the Gaussian input files from the routes the outputs echo, recomputes the statistics and redraws every figure. No processed value is carried forward from a previous run.

Scatter plots use a single marker size so that point area never encodes a second variable, and molecule labels are positioned by a fixed algorithm rather than by hand. Each figure is written as a 600 dpi PNG and an LZW-compressed TIFF alongside editable PDF and SVG versions.

## Archived calculations

| Stage | Level of theory | Route |
|---|---|---|
| Geometry optimization | B3PW91/6-31G(d,p) | `opt` |
| Frequency | B3PW91/6-31G(d,p) | `Opt=(Tight,MaxCycle=200) Freq` |
| Static polarizability and hyperpolarizability | B3PW91/6-31G(d,p) | `Polar Int=UltraFine SCF=(Tight,XQC,MaxCycle=512) NoSymm` |
| Static polarizability and hyperpolarizability | CAM-B3LYP/6-31G(d,p) | as above |
| Static polarizability and hyperpolarizability | CAM-B3LYP/6-31+G(d,p) | as above |
| Static polarizability and hyperpolarizability | M06-2X/6-31G(d,p) | as above |
| TD-DFT, 10 singlet states, IEFPCM cyclohexane | CAM-B3LYP/6-31+G(d,p) | `TD=(NStates=10,Singlets) SCRF=(IEFPCM,Solvent=Cyclohexane)` |
| Frequency-dependent SHG, 1064 nm fundamental | CAM-B3LYP/6-31+G(d,p) | `Polar=DCSHG CPHF=RdFreq` |

Thirty molecules per stage, 240 outputs in total. `data/raw/file_manifest.csv` indexes all of them with the route each one ran.

The raw outputs are committed in the repository on purpose, about 200 MB in total, with the largest single file near 17 MB. Every descriptor is parsed from them in one pass, so keeping them in-tree is what lets a fresh clone reproduce the analysis without a separate download.

**Reference level of theory.** The TD-DFT and the dynamic SHG calculations were run at CAM-B3LYP/6-31+G(d,p). The ranked analysis therefore uses the static results at that same level, so the dispersion factor `Fdisp_1064` compares a dynamic and a static response computed with the same functional and basis set. The other three static levels enter the analysis as a cross-functional rank comparison.

## Contents

- `data/raw/`: the 240 deposited Gaussian outputs, their manifest, grouped by stage and level of theory.
- `data/processed/master_molecular_descriptors.csv`: the single analysis table, with one column set per static level of theory plus the reference-level columns used for ranking.
- `data/processed/static_electronic_nlo.csv`: frontier orbitals, dipole, polarizability and static hyperpolarizability, one row per molecule and level of theory.
- `data/processed/td_dft_states_M1-M30.csv`: all ten calculated singlet states per molecule.
- `data/processed/geometry_td_summary.csv`, `geometric_descriptors_M1-M30.csv`: orientation-independent shape descriptors from the converged geometries.
- `data/processed/dynamic_SHG_1064nm_M1-M30.csv`: full-precision β(-2ω;ω,ω) results at the 1064 nm fundamental, with the hyper-Rayleigh amplitude, depolarization ratio and Kleinman asymmetry of that tensor.
- `data/processed/frequency_check_M1-M30.csv`: imaginary-mode count and lowest harmonic frequency per molecule.
- `inputs/`: Gaussian inputs regenerated from the archived outputs, the M1–M30 optimized geometries, the input provenance manifest and SLURM templates.
- `src/nlo_screening/`: Gaussian parsers, the extraction layer, geometry descriptors, hyper-Rayleigh averaging, statistics, label placement, figure generation and the pipeline.
- `master_nlo_workflow.py`: single-file entry point.
- `results/`: regenerated figures, ranked tables, statistical matrices, the output-validation report and the hyper-Rayleigh averaging cross-check. PNG files are written to `results/figures/`; TIFF, PDF and SVG counterparts go to the `tiff_600dpi`, `pdf_vector` and `svg_vector` subfolders.

## Reproduce the analysis

Python 3.10 or newer.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python master_nlo_workflow.py
```

Alternative editable installation:

```bash
pip install -e .
nlo-screening --repo-root .
```

One run parses the 240 archived outputs, writes the seven processed tables, writes the 240 Gaussian inputs and both manifests, recomputes the Spearman matrices, the cross-functional rank comparisons for both response measures, the family-resolved descriptor associations, the family comparisons, the partial-rank analysis, the PCA and the exploratory ridge model, writes the ranked tables, and redraws all sixteen figures. The individual stages are also available separately under `scripts/`.

Run the test suite with `pytest`.

## Main definitions

- `beta_static_au`: total static first hyperpolarizability, the norm of the β(0;0,0) vector printed in the input orientation. Gaussian reports `β_i = Σ_j (β_ijj + β_jij + β_jji)`, so this is three times the conventional static trace contraction; the convention is kept throughout.
- `beta_SHG_1064_au`: the same contraction of β(-2ω;ω,ω) at a 1064 nm fundamental, corresponding to a 532 nm second harmonic.
- `beta_HRS_au`, `beta_HRS_1064_au`: the hyper-Rayleigh scattering amplitude, `sqrt(⟨β_ZZZ²⟩ + ⟨β_XZZ²⟩)`, from isotropic orientational averages of the full Cartesian tensor.
- `depolarization_ratio`, `depolarization_ratio_1064`: `⟨β_ZZZ²⟩ / ⟨β_XZZ²⟩` from the same averages.
- `Fdisp_1064 = beta_SHG_1064_au / beta_static_au` and `F_HRS_1064 = beta_HRS_1064_au / beta_HRS_au`, both at CAM-B3LYP/6-31+G(d,p).
- `1 a.u. = 8.6393 × 10⁻³³ esu` for first hyperpolarizability.

A per-column description of every processed table is in `docs/DATA_DICTIONARY.md`.

## Hyper-Rayleigh averaging

The vector contraction and the HRS amplitude reduce the same tensor in different ways, and they do not order the library the same way. The HRS quantities are therefore built from the full Cartesian tensor rather than from the printed vector:

- The static tensor is reconstructed from the ten printed `Beta(0;0,0)` components under full permutation symmetry.
- The 1064 nm tensor is reconstructed from the eighteen printed `Beta(-2ω;ω,ω)` components under interchange of the two equal-frequency input indices alone. Full Kleinman symmetry is not imposed; the measured departure from it reaches 2.1 % of the tensor norm.
- For a unit incident-polarization direction `n`, `A_i = Σ_jk β_ijk n_j n_k`. The parallel intensity is the spherical average of `(n·A)²`; the perpendicular intensity is half the spherical average of `|A|² - (n·A)²`.
- `src/nlo_screening/hyper_rayleigh.py` evaluates both averages in closed form, by contraction with the isotropic fourth- and sixth-rank averages of `n`, and independently by product quadrature with 12 Gauss-Legendre nodes in cos θ and 24 equally spaced azimuths. `results/tables/hrs_averaging_validation.csv` records the agreement of the two routes, the agreement between the input-orientation and dipole-orientation tensors, and the recovery of Gaussian's own printed vector from the component rows, for every molecule and response block.

## Release workflow

1. Confirm that `python master_nlo_workflow.py` runs in a fresh environment.
2. Create a tagged release, for example `v1.0.0`.
3. Connect the repository to Zenodo and enable archiving.
4. Publish the release; Zenodo mints a version DOI and a concept DOI.

## Citation

Seyitdanlıoğlu, P. NLO multidescriptor screening workflow, version 1.0.0.

Once the archive is deposited, cite the version DOI Zenodo mints for the release.

## Licenses

- Source code: GNU General Public License v3.0 only (`LICENSE`).
- Deposited processed data: Creative Commons Attribution 4.0 International
  (<https://creativecommons.org/licenses/by/4.0/>).
