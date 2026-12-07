"""Out-of-sample holdout blind validation & La3Ni2O7 bond-angle curve tests."""

from wvdm_sc.benchmarks import (
    compute_validation_metrics,
    get_holdout_validation_set,
    scan_la3ni2o7_bond_angle_curve,
)
from wvdm_sc.kernel import WvdMPairingKernel
from wvdm_sc.simulator import WvdMPhaseLockingSimulator


def test_holdout_negative_controls_and_cu_free_polar_bkbo():
    """Verify zero false positives on FM Fe & Mott parents, and finite Tc on Cu-free non-magnetic BKBO."""
    holdout = get_holdout_validation_set()
    assert len(holdout) == 8
    for mat in holdout:
        assert len(mat.citations) >= 1

    by_name = {m.name: m for m in holdout}
    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator()

    for neg in [
        "Fe (BCC ferromagnet control)",
        "La2CuO4 (Undoped Mott parent)",
        "La2NiO4 (Undoped 214 nickelate)",
    ]:
        cb = kernel.evaluate(by_name[neg])
        assert not cb.passes_prescreen, f"Holdout negative control {neg} must fail prescreen"

    bkbo = by_name["Ba0.6K0.4BiO3 (Cu-free polar SC)"]
    assert bkbo.mag_suscept == 0.0
    cb_bkbo = kernel.evaluate(bkbo)
    assert cb_bkbo.passes_prescreen
    res_bkbo = sim.simulate(bkbo, cb_bkbo, grid_size=(16, 16, 12), n_equil=120, n_meas=120)
    assert 16.0 <= res_bkbo.predicted_tc_k <= 50.0, f"BKBO Tc={res_bkbo.predicted_tc_k} K"


def test_la3ni2o7_bond_angle_switching_curve():
    """Verify La3Ni2O7 switches from 0 K at <=168 deg (0 GPa) to >65 K at >=179.5 deg (15 GPa)."""
    curve = scan_la3ni2o7_bond_angle_curve(
        angles_deg=[168.0, 174.0, 179.5],
        grid_size=(14, 14, 8),
        sweeps=100,
    )
    assert curve[0]["predicted_tc_k"] == 0.0
    assert curve[2]["predicted_tc_k"] >= 65.0
    assert curve[2]["predicted_tc_k"] > curve[1]["predicted_tc_k"]


def test_validation_metrics_computation():
    metrics = compute_validation_metrics(
        [0.0, 0.0, 20.0, 35.0, 90.0, 200.0],
        [0.0, 0.0, 18.3, 31.0, 91.0, 203.0],
    )
    assert metrics["false_positive_rate_pct"] == 0.0
    assert metrics["spearman_rho"] > 0.95
    assert metrics["r2_score"] > 0.98


def test_curated_mp_candidates_are_cu_ni_fe_and_4f_free():
    import json
    import re
    from pathlib import Path
    from wvdm_sc.feature_extractor import OPEN_SHELL_4F_PAIR_BREAKERS

    cand_path = Path(__file__).resolve().parent.parent / "data" / "predicted_candidates_mp.json"
    payload = json.loads(cand_path.read_text(encoding="utf-8"))
    cands = payload["candidates"]
    assert len(cands) >= 6
    forbidden = {"Cu", "Ni", "Fe"} | OPEN_SHELL_4F_PAIR_BREAKERS
    for item in cands:
        assert item["material_id"].startswith("mp-")
        assert item["energy_above_hull_mev"] <= 30.0
        tokens = set(re.findall(r"[A-Z][a-z]?", item["formula"]))
        overlap = tokens & forbidden
        assert not overlap, f"Forbidden elements {overlap} found in {item['formula']}"
