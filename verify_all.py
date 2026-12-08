#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""One-click offline verification suite for wvdm-sc-predictor v0.7.0.

Dataset Count Accounting (21 Measured + 2 Toy Designs = 23 Total JSON Entries):
  - `data/benchmarks.json`         : 15 entries = 13 Measured Materials + 2 Theoretical Toy Designs
  - `data/holdout_validation.json` :  8 entries =  8 Measured Out-of-Sample Holdout Materials
  - Combined Measured Validation   : 13 + 8 = 21 Measured Materials (15 Superconductors + 6 Negative Controls)
  - `data/blind_mode_b_20.json`    : 20 additional unseen Materials Project .cif files for pure Mode-B stress test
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

    banner("STEP 2 / 7 : 15-Entry Benchmark Table (13 Measured + 2 Toy Constructs, Mode A)")
    rc = cli_main(["benchmark", "--lx", "16", "--lz", "12", "--sweeps", "140"])
    if rc != 0:
        return rc

    banner("STEP 3 / 7 : 8-System Untuned Out-of-Sample Holdout (13 + 8 = 21 Measured Total)")
    rc = cli_main(["holdout", "--lx", "16", "--lz", "12", "--sweeps", "140"])
    if rc != 0:
        return rc

    banner("STEP 4 / 7 : Continuous Mechanism Check — La3Ni2O7 Bond-Angle Phase Curve (166..180 deg)")
    rc = cli_main(["angle-scan", "--lx", "16", "--sweeps", "120"])
    if rc != 0:
        return rc

    banner("STEP 5 / 7 : 6-Fold Leave-One-Family-Out (LOFO) Across All 21 Measured Systems & Sensitivity")
    rc = cli_main(["lofo", "--lx", "14", "--lz", "10", "--sweeps", "110"])
    if rc != 0:
        return rc
    rc = cli_main(["sensitivity"])
    if rc != 0:
        return rc

    banner("STEP 6 / 7 : 20-Material Locked-Code Pure-CIF (Mode B) Adversarial Blind Stress Test")
    rc = cli_main(["blind-cif", "--lx", "14", "--lz", "10", "--sweeps", "100"])
    if rc != 0:
        return rc

    banner("STEP 7 / 7 : Structure-Only Heuristic Pre-Screening & Mode-B UQ from Example .cif Files")
    cif_files = sorted(str(p) for p in (ROOT / "examples" / "cifs").glob("*.cif"))
    rc = cli_main(["predict", "--uncertainty", "--uq-samples", "200", "--cif", *cif_files])
    if rc != 0:
        return rc

    banner("ALL 7 OFFLINE VERIFICATION STAGES COMPLETED SUCCESSFULLY")
    print("Optional — Live Materials Project discovery (requires free MP_API_KEY):")
    print("  1. cp .env.example .env   # set MP_API_KEY=<your_key>")
    print("  2. python -m wvdm_sc.cli screen --target all --exclude-cu-ni-fe --limit 6")
    print("  3. python scripts/discover_mp_candidates.py\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_verification())
