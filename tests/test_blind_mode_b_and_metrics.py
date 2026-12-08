"""Tests for dual All-Sample / SC-Only MAE metrics and the 20-material locked-code pure-CIF blind set."""

from pathlib import Path

from wvdm_sc.benchmarks import compute_validation_metrics, get_pure_mode_b_blind_manifest
from wvdm_sc.feature_extractor import extract_from_file
from wvdm_sc.kernel import WvdMPairingKernel


def test_sc_only_mae_eliminates_negative_control_dilution():
    # 3 perfect 0 K controls + 2 superconductors with 10 K and 14 K errors -> All MAE = 4.8 K, SC-Only MAE = 12.0 K
    exps = [0.0, 0.0, 0.0, 20.0, 80.0]
    preds = [0.0, 0.0, 0.0, 30.0, 66.0]
    m = compute_validation_metrics(preds, exps)
    assert m["n_superconductors"] == 2.0
    assert m["n_negative_controls"] == 3.0
    assert m["mae_k"] == 4.8
    assert m["sc_only_mae_k"] == 12.0
    assert m["false_positive_rate_pct"] == 0.0
    assert m["false_negative_rate_pct"] == 0.0
    assert m["balanced_accuracy_pct"] == 100.0


def test_pure_mode_b_20_blind_cifs_exist_and_extract_cleanly():
    repo_root = Path(__file__).resolve().parent.parent
    manifest = get_pure_mode_b_blind_manifest()
    entries = manifest["entries"]
    assert len(entries) == 20

    n_neg = sum(1 for e in entries if e["exp_tc_k"] <= 0.01)
    n_pos = sum(1 for e in entries if e["exp_tc_k"] > 0.01)
    assert n_neg == 10 and n_pos == 10

    kernel = WvdMPairingKernel()
    for item in entries:
        cif_path = repo_root / item["cif_relpath"]
        assert cif_path.is_file(), f"Missing blind CIF: {cif_path}"
        mat = extract_from_file(str(cif_path), name=item["formula"])
        cb = kernel.evaluate(mat)
        assert cb.xi_env_a > 0.0

    # Verify close-packed paramagnetic simple/transition metals (Ag, Na, Pd, Pt, Cr) all reject at WMRI == 0
    for sym in ("Ag", "Na", "Pd", "Pt", "Cr"):
        row = next(e for e in entries if e["formula"] == sym)
        mat = extract_from_file(str(repo_root / row["cif_relpath"]), name=sym)
        cb = kernel.evaluate(mat)
        assert cb.wmri_score == 0.0
        assert not cb.passes_prescreen
