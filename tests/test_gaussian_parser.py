# SPDX-License-Identifier: GPL-3.0-only
import math
from pathlib import Path

import pandas as pd
import pytest

from nlo_screening.gaussian import normal_termination, parse_dynamic_shg

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/dynamic_shg"


def _expected(csv_name, file_column, beta_column, molecule):
    """Look the reference value up in the deposited table rather than restating it here."""
    table = pd.read_csv(ROOT / "data/processed" / csv_name)
    row = table.loc[table["Molecule"] == molecule].iloc[0]
    return str(row[file_column]).strip(), float(row[beta_column])


def test_parsed_1064_value_matches_the_deposited_table():
    name, expected = _expected(
        "dynamic_SHG_1064nm_M1-M30.csv", "Dynamic_SHG_file", "beta_SHG_1064_au", "M1"
    )
    path = RAW / "1064nm" / name
    assert normal_termination(path)

    result = parse_dynamic_shg(path, wavelength_nm=1064.0)

    assert result.wavelength_nm == pytest.approx(1064.0, abs=0.2)
    assert result.beta_total_au == pytest.approx(expected, rel=1e-6)


def test_parsed_532_value_matches_the_deposited_table():
    name, expected = _expected(
        "dynamic_SHG_532nm_selected.csv", "Dynamic_SHG_532_file", "beta_SHG_532_au", "M22"
    )
    path = RAW / "532nm" / name
    assert normal_termination(path)

    result = parse_dynamic_shg(path, wavelength_nm=532.0)

    assert result.wavelength_nm == pytest.approx(532.0, abs=0.2)
    assert result.beta_total_au == pytest.approx(expected, rel=1e-6)


def test_beta_total_is_the_norm_of_the_reported_components():
    name, _ = _expected(
        "dynamic_SHG_1064nm_M1-M30.csv", "Dynamic_SHG_file", "beta_SHG_1064_au", "M25"
    )
    result = parse_dynamic_shg(RAW / "1064nm" / name, wavelength_nm=1064.0)
    norm = math.sqrt(
        result.beta_x_au ** 2 + result.beta_y_au ** 2 + result.beta_z_au ** 2
    )
    assert result.beta_total_au == pytest.approx(norm, rel=1e-12)


def test_an_uncomputed_wavelength_raises_instead_of_returning_a_nearby_block():
    name, _ = _expected(
        "dynamic_SHG_1064nm_M1-M30.csv", "Dynamic_SHG_file", "beta_SHG_1064_au", "M1"
    )
    with pytest.raises(ValueError):
        parse_dynamic_shg(RAW / "1064nm" / name, wavelength_nm=800.0)
