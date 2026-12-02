# SPDX-License-Identifier: GPL-3.0-only
from __future__ import annotations
import argparse
from pathlib import Path
from .pipeline import run_pipeline


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce the NLO multidescriptor screening analysis.")
    parser.add_argument("--repo-root", default=Path(__file__).resolve().parents[2], type=Path)
    args = parser.parse_args()
    result = run_pipeline(args.repo_root)
    print(f"Reference level of theory: {result['reference_level_of_theory']}")
    print(f"Parsed {result['n_archived_outputs']} archived Gaussian outputs")
    print(f"Wrote {result['n_gaussian_inputs']} Gaussian inputs")
    print(f"Wrote {len(result['processed_tables'])} processed tables")
    print(f"Generated {len(result['figures'])} figures and {len(result['tables'])} tables")
    print(f"Validation passed: {result['validation_passed']}")
    print(f"HRS averaging cross-check passed: {result['hrs_averaging_passed']}")


if __name__ == "__main__":
    main()
