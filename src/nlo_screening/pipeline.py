# SPDX-License-Identifier: GPL-3.0-only
"""End-to-end reproducibility pipeline."""
from __future__ import annotations

from pathlib import Path
import json
import pandas as pd

from .figures import generate_all_figures
from .gaussian import normal_termination, parse_dynamic_shg
from .statistics import complete_statistics


def load_master(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"Molecule", "Family", "Eg_eV", "mu_D", "beta_static_au", "plane_RMSD_A", "beta_SHG_1064_au"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f"Master table is missing required columns: {sorted(missing)}")
    if df["Molecule"].duplicated().any() or len(df) != 30:
        raise ValueError("The master table must contain exactly one row for each of M1–M30.")
    return df.sort_values("Molecule", key=lambda s: s.str[1:].astype(int)).reset_index(drop=True)


def validate_dynamic_outputs(repo_root: str | Path, df: pd.DataFrame, tolerance: float = 1e-4) -> pd.DataFrame:
    root = Path(repo_root)
    rows = []
    for wavelength, folder, file_col, value_col in [
        (1064.0, root / "data/raw/dynamic_shg/1064nm", "Dynamic_SHG_file", "beta_SHG_1064_au"),
        (532.0, root / "data/raw/dynamic_shg/532nm", "Dynamic_SHG_532_file", "beta_SHG_532_au"),
    ]:
        csv_path = root / ("data/processed/dynamic_SHG_1064nm_M1-M30.csv" if wavelength == 1064 else "data/processed/dynamic_SHG_532nm_selected.csv")
        source = pd.read_csv(csv_path)
        for _, row in source.iterrows():
            path = folder / row[file_col]
            parsed = parse_dynamic_shg(path, wavelength_nm=wavelength)
            expected = float(row[value_col])
            rows.append({
                "Molecule": row["Molecule"],
                "wavelength_nm": wavelength,
                "file": path.name,
                "normal_termination": normal_termination(path),
                "parsed_beta_au": parsed.beta_total_au,
                "expected_beta_au": expected,
                "absolute_difference": abs(parsed.beta_total_au - expected),
                "pass": bool(normal_termination(path) and abs(parsed.beta_total_au - expected) <= tolerance * max(1, abs(expected))),
            })
    return pd.DataFrame(rows)


def write_statistics(stats: dict, outdir: str | Path) -> None:
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    stats["spearman_rho"].to_csv(out / "spearman_rho.csv")
    stats["spearman_p"].to_csv(out / "spearman_pvalues.csv")
    stats["pairwise"].to_csv(out / "family_pairwise_tests.csv", index=False)
    pca = stats["pca"]
    pca.scores.to_csv(out / "pca_scores.csv", index=False)
    pca.loadings.to_csv(out / "pca_loadings.csv")
    ridge = stats["ridge"].copy(); ridge.pop("predictions", None)
    summary = {
        "kruskal": stats["kruskal"],
        "mu_all": stats["mu_all"],
        "mu_without_M24_M26": stats["mu_without_M24_M26"],
        "plane_bivariate": stats["plane_bivariate"],
        "plane_partial": stats["plane_partial"],
        "pca_explained_variance_percent": pca.explained_variance_percent,
        "static_dynamic": stats["static_dynamic"],
        "dynamic_family_medians": stats["dynamic_family_medians"].to_dict(),
        "ridge": ridge,
    }
    (out / "statistics_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")


def run_pipeline(repo_root: str | Path) -> dict:
    root = Path(repo_root)
    df = load_master(root / "data/processed/master_molecular_descriptors.csv")
    stats = complete_statistics(df)
    write_statistics(stats, root / "results/statistics")
    figures = generate_all_figures(df, root / "results/figures")
    validation = validate_dynamic_outputs(root, df)
    validation.to_csv(root / "results/tables/dynamic_output_validation.csv", index=False)
    # Useful ranked tables.
    df.sort_values("beta_static_au", ascending=False).to_csv(root / "results/tables/static_beta_ranking.csv", index=False)
    df.sort_values("beta_SHG_1064_au", ascending=False).to_csv(root / "results/tables/SHG_1064_ranking.csv", index=False)
    df.dropna(subset=["beta_SHG_532_au"]).sort_values("beta_SHG_532_au", ascending=False).to_csv(root / "results/tables/SHG_532_selected_ranking.csv", index=False)
    return {"figures": [str(p) for p in figures], "validation_passed": bool(validation["pass"].all()), "n_dynamic_files": len(validation)}
