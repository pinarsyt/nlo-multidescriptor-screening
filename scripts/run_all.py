# SPDX-License-Identifier: GPL-3.0-only
"""Run every stage: validation, statistics, ranked tables and figures."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.pipeline import run_pipeline  # noqa: E402

if __name__ == "__main__":
    print(run_pipeline(ROOT))
