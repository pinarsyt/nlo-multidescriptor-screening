# SPDX-License-Identifier: GPL-3.0-only
from pathlib import Path

from scipy.stats import spearmanr

from nlo_screening.pipeline import load_master, validate_dynamic_outputs

ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "data/processed/master_molecular_descriptors.csv"


def test_master_table_covers_the_whole_library():
    df = load_master(MASTER)
    assert len(df) == 30
    assert set(df["Family"]) == {"Ar-substituted", "R-substituted", "π-bridge"}
    assert df.groupby("Family").size().unique().tolist() == [10]


def test_static_and_dynamic_rankings_agree_on_the_leading_candidate():
    df = load_master(MASTER)
    assert df.loc[df.beta_static_au.idxmax(), "Molecule"] == "M25"
    assert df.loc[df.beta_SHG_1064_au.idxmax(), "Molecule"] == "M25"


def test_dipole_moment_is_the_strongest_static_descriptor():
    """mu outranks every other descriptor against log10(beta)."""
    df = load_master(MASTER)
    others = ["Eg_eV", "alpha_iso_au", "delta_alpha_au", "lambda_max_nm", "fmax", "plane_RMSD_A"]

    rho_mu = abs(spearmanr(df["mu_D"], df["log10_beta_static"]).statistic)
    rho_others = [
        abs(spearmanr(df[col], df["log10_beta_static"]).statistic) for col in others
    ]

    assert rho_mu > max(rho_others)


def test_every_archived_dynamic_output_reparses_to_its_tabulated_value():
    df = load_master(MASTER)
    report = validate_dynamic_outputs(ROOT, df)
    assert len(report) == 37
    assert report["normal_termination"].all()
    assert report["pass"].all()
