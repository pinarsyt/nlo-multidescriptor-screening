# NLO multidescriptor screening workflow

Reproducible analysis of static and frequency-dependent first hyperpolarizability in thirty π-conjugated organic molecules (M1–M30).

The workflow re-parses the deposited Gaussian outputs, recomputes every descriptor table and statistic, and redraws every figure from the processed data. Scatter plots use a single marker size so that point area never encodes a second variable, and molecule labels are positioned by a fixed algorithm rather than by hand. Each run writes a 600 dpi PNG and an LZW-compressed TIFF alongside editable PDF and SVG versions.

## Contents

- `data/processed/master_molecular_descriptors.csv`: combined electronic, NLO, geometric, TD-DFT-summary, 1064 nm SHG and selected 532 nm SHG descriptors.
- `data/processed/dynamic_SHG_1064nm_M1-M30.csv`: full-precision dynamic SHG results for M1–M30.
- `data/processed/dynamic_SHG_532nm_selected.csv`: full-precision 532 nm results for M5, M12, M15, M22, M27, M28 and M29.
- `data/raw/dynamic_shg/`: the 37 deposited Gaussian outputs used for the frequency-dependent analyses.
- `inputs/`: Gaussian input files, M1–M30 optimized XYZ geometries, the input provenance manifest and SLURM templates.
- `src/nlo_screening/`: Gaussian parsers, geometry descriptors, statistics, label placement, figure generation and the pipeline.
- `master_nlo_workflow.py`: single-file entry point.
- `results/`: regenerated figures, tables, statistical matrices and the output-validation report. PNG files are written to `results/figures/`; TIFF, PDF and SVG counterparts go to the `tiff_600dpi`, `pdf_vector` and `svg_vector` subfolders.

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

One run re-parses the 30 archived outputs at a 1064 nm fundamental and the seven at 532 nm, compares each against the processed table, recomputes the Spearman matrices, family comparisons, partial-rank analysis, PCA and the exploratory ridge model, writes the ranked static, 1064 nm and selected 532 nm tables, and redraws all twelve figures. The individual stages are also available separately under `scripts/`.

## Raw-data scope

The archive contains every frequency-dependent Gaussian output used for the 1064 and 532 nm analyses, together with a complete `inputs/` directory. The 37 production dynamic-SHG inputs were reconstructed from their Gaussian archive records and the documented read-in frequencies. The optimization, static-NLO and TD-DFT input sets are restart inputs generated from the recovered final optimized geometries, because the original pre-optimization starting-input text was not part of the active bundle. The first-90 output files are referenced by name in `data/raw/file_manifest.csv` and their processed values are preserved in the master CSV; the output files themselves are not deposited here, so those descriptors cannot be re-parsed from raw output in this release. Provenance is recorded in `inputs/input_manifest.csv`.

## Main definitions

- `beta_static_au`: total static first hyperpolarizability.
- `beta_SHG_1064_au`: \(\beta(-2\omega;\omega,\omega)\) at a 1064 nm fundamental, corresponding to a 532 nm second harmonic.
- `beta_SHG_532_au`: \(\beta(-2\omega;\omega,\omega)\) at a 532 nm fundamental, corresponding to a 266 nm second harmonic.
- `Fdisp_1064 = beta_SHG_1064_au / beta_static_au`.
- `ratio_532_to_1064 = beta_SHG_532_au / beta_SHG_1064_au`.
- `1 a.u. = 8.6393 × 10⁻³³ esu` for first hyperpolarizability.

## Release workflow

1. Confirm that `python master_nlo_workflow.py` runs in a fresh environment.
2. Create a tagged release, for example `v1.0.0`.
3. Connect the repository to Zenodo and enable archiving.
4. Publish the release; Zenodo mints a version DOI and a concept DOI.

## Citation

Seyitdanlioglu Ozturk, P. NLO multidescriptor screening workflow, version 1.0.0.

Once the archive is deposited, cite the version DOI Zenodo mints for the release.

## Licenses

- Source code: GNU General Public License v3.0 only (`LICENSE`).
- Deposited processed data: Creative Commons Attribution 4.0 International
  (<https://creativecommons.org/licenses/by/4.0/>).
