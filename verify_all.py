#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""One-click offline verification suite for wvdm-sc-predictor v0.4.0.

Runs 100% offline without requiring a Materials Project API key:
  Step 1: Runs 14 pytest unit, statistical-mechanics, holdout & curve tests.
  Step 2: Runs the 15-system literature-cited calibration/regression suite (data/benchmarks.json).
  Step 3: Runs the 8-system untuned out-of-sample holdout validation suite (data/holdout_validation.json).
  Step 4: Simulates the continuous La3Ni2O7 apical bond-angle phase transition curve (166..180 deg).
  Step 5: Runs structure-only heuristic predictions from 6 raw .cif crystal files (examples/cifs/).
"""

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from wvdm_sc.cli import main as cli_main  # noqa: E402


def banner(title: str) -> None:
    print("\n" + "=" * 96)
    print(f"  {title}")
    print("=" * 96 + "\n")


def run_verification() -> int:
    banner("STEP 1 / 5 : Physics Kernel, 3D-XY Helicity, Holdout & Extractor Unit Tests (pytest)")
    rc = subprocess.call([sys.executable, "-m", "pytest", str(ROOT / "tests"), "-v"])
    if rc != 0:
        print("Unit tests failed!", file=sys.stderr)
        return rc

    banner("STEP 2 / 5 : 15-System Literature-Cited Benchmark Regression Table (Mode A)")
    rc = cli_main(["benchmark", "--lx", "16", "--lz", "12", "--sweeps", "140"])
    if rc != 0:
        return rc

    banner("STEP 3 / 5 : 8-System Untuned Out-of-Sample Holdout Validation (Mode A Holdout)")
    rc = cli_main(["holdout", "--lx", "16", "--lz", "12", "--sweeps", "140"])
    if rc != 0:
        return rc

    banner("STEP 4 / 5 : Continuous Mechanism Check — La3Ni2O7 Bond-Angle Phase Curve (166..180 deg)")
    rc = cli_main(["angle-scan", "--lx", "16", "--sweeps", "120"])
    if rc != 0:
        return rc

    banner("STEP 5 / 6 : 6-Fold Leave-One-Family-Out (LOFO) Cross-Validation & Collinearity Audit")
    rc = cli_main(["lofo", "--lx", "14", "--lz", "10", "--sweeps", "110"])
    if rc != 0:
        return rc
    rc = cli_main(["sensitivity"])
    if rc != 0:
        return rc

    banner("STEP 6 / 6 : Structure-Only Heuristic Pre-Screening & Mode-B UQ from Raw .cif Files")
    cif_files = sorted(str(p) for p in (ROOT / "examples" / "cifs").glob("*.cif"))
    rc = cli_main(["predict", "--uncertainty", "--uq-samples", "200", "--cif", *cif_files])
    if rc != 0:
        return rc

    banner("ALL 6 VERIFICATION STAGES COMPLETED SUCCESSFULLY")
    print("Optional — Live Materials Project discovery (requires free MP_API_KEY):")
    print("  1. cp .env.example .env   # set MP_API_KEY=<your_key>")
    print("  2. python -m wvdm_sc.cli screen --target all --exclude-cu-ni-fe --limit 6")
    print("  3. python scripts/discover_mp_candidates.py\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_verification())
