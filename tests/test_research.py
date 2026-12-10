import json
import math
import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.benchmarks import compute_validation_metrics
from wvdm_sc.cli import main
from wvdm_sc.physics import (crossings, debye_waller, evaluate_physics, retardation,
                             sheet_stiffness, uniform_xy)
from wvdm_sc.simulator import WvdMPhaseLockingSimulator as Simulator


def test_label_independent_threshold_and_undefined_metrics():
    m = compute_validation_metrics([0.75, 0.75, 1, 1.01], [0, 3, 0, 0])
    assert (m["false_positives"], m["false_negatives"]) == (1, 1)
    m = compute_validation_metrics([0], [0])
    for key in ("r2_score", "spearman_rho", "sc_only_mae_k", "balanced_accuracy_pct"):
        assert math.isnan(m[key])
    for pred, exp in [([], []), ([1], [1, 2]), ([np.nan], [0]), ([0], [-1])]:
        with pytest.raises(ValueError):
            compute_validation_metrics(pred, exp)


def test_screening_units_and_scale_order():
    r = retardation(0.5, 2, 1, 0.01)
    assert r["mu_star"] == pytest.approx(1 / (1 + math.log(100)))
    assert r["effective_ev"] == r["mu_star"] / 2
    with pytest.raises(ValueError):
        retardation(1, 1, 1, 2)


def test_debye_limits_and_conventions():
    zero = debye_waller(16, 400, 0, 1)
    warm = debye_waller(16, 400, 300, 1)
    assert 0 < warm["amplitude"] < zero["amplitude"] < 1
    assert warm["amplitude"]**2 == pytest.approx(warm["intensity"])
    hot = debye_waller(16, 400, 40000, 0)
    expected = 3 * c.hbar**2 * 40000 / (16 * c.atomic_mass * c.k * 400**2 * c.angstrom**2)
    assert hot["projected_msd_angstrom2"] == pytest.approx(expected, rel=1e-4)
    assert hot["intensity"] == 1


def test_sheet_density_and_zero_limit():
    assert sheet_stiffness(2, 1e17) == pytest.approx(sheet_stiffness(2, density_3d_m3=1e26, thickness_m=1e-9))
    assert sheet_stiffness(2, 0)["sheet_ev"] == 0
    with pytest.raises(ValueError):
        sheet_stiffness(2, 1e17, thickness_m=1e-9)


def test_no_fallback_or_labels():
    for args in ({}, {"mass_ratio": 1}, {"mass_ratio": 1, "density_2d_m2": 1, "exp_tc_k": 10}):
        with pytest.raises(ValueError):
            evaluate_physics(dict(source="test", conditions="test", calculations={"sheet_stiffness": args}))


def test_conditional_crossings_and_sampler():
    assert crossings([1, 2, 3], [1, -1, 1]) == [1.5, 2.5]
    assert crossings([1, 2], [1, 2]) == []
    a = uniform_xy(.001, .001, [4, 6], [10, 20, 30], 4, 8, 7)
    assert list(a["scaled_helicity"]) == ["4", "6"]
    with pytest.raises(ValueError):
        uniform_xy(.001, .001, [4, 5], [10, 20], 4, 8, 7)


def test_delete_block_error_and_correlations():
    assert Simulator._jackknife_se([1, 2, 3, 4]) == pytest.approx(math.sqrt(3 * 1.25))
    _, ups, blocks, cz = Simulator("cpu")._run_numpy(
        .001, .002, .001, 2, (4, 4, 4), np.array([10., 30.]), 4, 8, 7)
    np.testing.assert_allclose(np.mean([b[0] for b in blocks], axis=0), ups)
    np.testing.assert_allclose(np.mean([b[1] for b in blocks], axis=0), cz)
    assert not np.array_equal(blocks[0][1], blocks[1][1])


def test_cli_help_and_missing_input(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--help"])
    assert exc.value.code == 0
    capsys.readouterr()
    path = tmp_path / "input.json"
    path.write_text("{}")
    assert main(["physics-constrained", str(path)]) == 2
    path.write_text(json.dumps(dict(source="synthetic", conditions="test", calculations={
        "sheet_stiffness": dict(mass_ratio=1, density_2d_m2=0)})))
    assert main(["physics-constrained", str(path)]) == 0
    assert json.loads(capsys.readouterr().out)["material_tc_k"] is None


def test_historical_ablation_and_missing_label():
    from dataclasses import replace
    from wvdm_sc.benchmarks import get_canonical_benchmarks
    from wvdm_sc.kernel import WvdMPairingKernel
    from wvdm_sc.validation_uq import regularized_joint_loss
    mat = next(m for m in get_canonical_benchmarks() if m.name.startswith("YBCO"))
    kernel = WvdMPairingKernel()
    base = kernel.evaluate(mat)
    em = WvdMPairingKernel(c.alpha).evaluate(mat)
    assert em.k_xy_mev < base.k_xy_mev
    assert em.v_coulomb_xy_mev == base.v_coulomb_xy_mev
    assert kernel._historical_control(mat, gamma_eps=.5).q_cavity_xy != base.q_cavity_xy
    with pytest.raises(ValueError):
        regularized_joint_loss(c.alpha, [replace(mat, exp_tc_k=None)], {})


def test_strict_path_never_calls_historical_kernel(monkeypatch):
    from wvdm_sc.kernel import WvdMPairingKernel
    monkeypatch.setattr(WvdMPairingKernel, "evaluate", lambda *_: pytest.fail("legacy fallback"))
    sheet = dict(mass_ratio=2, density_2d_m2=1e17)
    result = uniform_xy(sheet, .001, [4, 6], [10, 20], 4, 8, 42)
    assert result["bare_sheet_ev"] == sheet_stiffness(**sheet)["sheet_ev"]


def test_parabolic_and_london_scales():
    from wvdm_sc.physics import london, parabolic_scales
    k = parabolic_scales(1, .001)
    assert k["half_wavelength_angstrom"] == pytest.approx(2 * math.pi * k["inverse_two_kf_angstrom"])
    assert parabolic_scales(1, .004)["kf_inv_angstrom"] == pytest.approx(2 * k["kf_inv_angstrom"])
    assert london(1, 0)["penetration_depth_m"] is None
    assert london(2, 4e26)["penetration_depth_m"] == pytest.approx(london(2, 1e26)["penetration_depth_m"] / 2)


def test_presets_resolve_uniquely_without_copper_fallback():
    from app import PRESET_MAP, resolve_preset
    for label in PRESET_MAP:
        assert resolve_preset(label).formula == label.split()[0]
    with pytest.raises(ValueError):
        resolve_preset("unknown")


def test_unresolved_report_withholds_phase():
    from dataclasses import replace
    from wvdm_sc.benchmarks import get_canonical_benchmarks
    from wvdm_sc.kernel import WvdMPairingKernel
    from wvdm_sc.report import build_diagnostic_report, format_markdown_report
    mat = get_canonical_benchmarks()[0]
    cb = WvdMPairingKernel().evaluate(mat)
    result = Simulator("cpu").simulate(mat, cb)
    assert "Transition unresolved" not in format_markdown_report(build_diagnostic_report(mat, cb, result))
    cb = replace(cb, passes_prescreen=True)
    text = format_markdown_report(build_diagnostic_report(mat, cb, result))
    assert "Transition unresolved" in text and "Normal Metal" not in text


def test_saved_comparison_accounting():
    from pathlib import Path
    data = Path(__file__).resolve().parents[1] / "data"
    report = json.loads((data / "kernel_comparison.json").read_text())
    rows = report["materials"]
    assert len({m["name"] for m in rows}) == len(rows) == 21
    assert len(report["legacy_training_alpha"]) == 6
    for mode in ("baseline", "alpha_em", "legacy_lofo"):
        stats = compute_validation_metrics([m[mode] for m in rows], [m["measured"] for m in rows])
        assert stats == report["scores"]["all"][mode]
    grid = json.loads((data / "temperature_grid_check.json").read_text())
    unresolved = [m for m in rows if m["zero_without_resolved_crossing"]]
    assert len(unresolved) == 1 and unresolved[0]["name"].startswith("FeSe")
    assert all(r["alpha"] == report["legacy_training_alpha"][unresolved[0]["family"]]
               for r in grid if r["material"] == "FeSe")
