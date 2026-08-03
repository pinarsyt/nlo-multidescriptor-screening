# Data dictionary

## `master_molecular_descriptors.csv`

| Column | Meaning |
|---|---|
| `Molecule` | Molecular identifier M1–M30 |
| `Family` | Ar-substituted, R-substituted, or π-bridge family |
| `Formula` | Molecular formula |
| `HOMO_eV`, `LUMO_eV`, `Eg_eV` | Frontier-orbital energies and HOMO–LUMO gap |
| `mu_D` | Permanent dipole moment in Debye |
| `alpha_iso_au`, `delta_alpha_au` | Mean polarizability and anisotropy in a.u. |
| `beta_static_au` | Static total first hyperpolarizability in a.u. |
| `max_distance_A` | Maximum heavy-atom separation |
| `pca_length_A`, `pca_width_A`, `thickness_A` | Principal-axis coordinate spans |
| `plane_RMSD_A` | RMS distance from the global least-squares heavy-atom plane |
| `Rg_A` | Heavy-atom radius of gyration |
| `intense_state`, `lambda_max_nm`, `fmax` | Most intense state among ten calculated singlets |
| `beta_SHG_1064_au` | Dynamic SHG response at a 1064 nm fundamental |
| `Fdisp_1064` | `beta_SHG_1064_au / beta_static_au` |
| `beta_SHG_532_au` | Selected-subset SHG response at a 532 nm fundamental |
| `ratio_532_to_1064` | `beta_SHG_532_au / beta_SHG_1064_au` |
