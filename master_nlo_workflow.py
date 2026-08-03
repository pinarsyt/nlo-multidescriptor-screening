# SPDX-License-Identifier: GPL-3.0-only
"""Run the complete analysis: validate outputs, compute statistics, write tables and figures."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.pipeline import run_pipeline  # noqa: E402

if __name__ == "__main__":
    result = run_pipeline(ROOT)
    print(result)
