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
    print(f"Generated {len(result['figures'])} figures")
    print(f"Validated {result['n_dynamic_files']} dynamic Gaussian outputs")
    print(f"Validation passed: {result['validation_passed']}")


if __name__ == "__main__":
    main()
