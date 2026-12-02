# Reproducibility notes

1. The archive holds all 240 Gaussian outputs the study used: 30 molecules across eight stage-and-level combinations. Every output terminates normally and carries the section the pipeline reads from it; `results/tables/raw_output_validation.csv` records the check per file.

2. Nothing in `data/processed/` is carried forward between runs. `master_nlo_workflow.py` re-parses `data/raw/` and overwrites every processed table, every Gaussian input, both manifests, the statistics, the ranked tables and the figures in one pass.

3. The reference level of theory for the ranked analysis is CAM-B3LYP/6-31+G(d,p), which is the level the TD-DFT and the dynamic SHG jobs were run at. `Fdisp_1064` therefore divides a dynamic response by a static response computed with the same functional and basis set.

4. The static hyperpolarizability was also computed at B3PW91/6-31G(d,p), CAM-B3LYP/6-31G(d,p) and M06-2X/6-31G(d,p). The absolute values are level-dependent: across the four levels the largest value for a molecule exceeds the smallest by a median factor of 1.8, and by two orders of magnitude for the near-vanishing responses such as M4. The ordering is nevertheless stable: every pairwise Spearman coefficient in `results/statistics/static_beta_cross_method_rho.csv` is at least 0.96.

5. Geometric descriptors come from the converged structure of the frequency stage, which is the structure the property jobs were run on. The preceding plain optimization stops at a looser criterion and gives a global plane RMSD that differs by up to 0.23 Å, so the two are not interchangeable.

6. No molecule has an imaginary harmonic frequency; the smallest mode in the library is 0.43 cm⁻¹.

7. Ridge diagnostics produced by this implementation: standardized features `Eg_eV`, `mu_D`, `alpha_iso_au`, `lambda_max_nm`, `fmax` and `plane_RMSD_A`; `alpha = 10`; LOOCV `MAE = 0.52166` log10 units; `Q2 = 0.59888`; predicted `R2 = 0.59989`.

8. All scatter plots use one fixed marker size, so point area never encodes a second variable. Molecule labels are positioned by the routine in `src/nlo_screening/labeling.py`.

9. The hyper-Rayleigh quantities are reconstructed from the full Cartesian tensor Gaussian prints, not from the contracted vector. The static tensor is rebuilt from the ten printed `Beta(0;0,0)` components under full permutation symmetry; the 1064 nm tensor is rebuilt from the eighteen printed `Beta(-2ω;ω,ω)` components under interchange of the two equal-frequency input indices alone. Full Kleinman symmetry is not imposed on the dynamic tensor: the measured departure from it reaches 2.1 % of the tensor norm, so imposing it would discard a real part of the frequency-dependent response.

10. Every hyper-Rayleigh result passes three independent checks, recorded per molecule and response block in `results/tables/hrs_averaging_validation.csv`. The closed-form orientational average agrees with a product quadrature over the sphere (12 Gauss-Legendre nodes in cos θ by 24 azimuths) to at most 1.6 × 10⁻¹⁵ relative difference. The tensor printed in the input orientation and the tensor printed in the dipole orientation give the same amplitude and ratio to at most 4.6 × 10⁻⁶, which is the floor set by the six-figure precision of the printed components. The vector Gaussian prints in the same block is recovered from those components to at most 2.2 × 10⁻⁵ of the largest component, which confirms the reading of the component labels against a quantity Gaussian computed itself.

11. Rank correlations between descriptors and responses are reported for the pooled library and within each family of ten in `results/statistics/descriptor_response_spearman.csv`. The p values are unadjusted and the whole table is exploratory. Ten molecules cannot separate a monotone association from rank noise at a useful power, and no correction is applied across the rows; the family-resolved coefficients are there to show that the pooled trend is not uniform, not to establish a within-family rule.
