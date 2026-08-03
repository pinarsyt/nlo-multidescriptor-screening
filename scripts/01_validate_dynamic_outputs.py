# SPDX-License-Identifier: GPL-3.0-only
"""Re-parse every archived dynamic SHG output and compare it with the processed table."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.pipeline import load_master, validate_dynamic_outputs  # noqa: E402

if __name__ == "__main__":
    df = load_master(ROOT / "data/processed/master_molecular_descriptors.csv")
    report = validate_dynamic_outputs(ROOT, df)
    report.to_csv(ROOT / "results/tables/dynamic_output_validation.csv", index=False)
    print(report.to_string(index=False))
