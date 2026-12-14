import json
import math
import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.cli import main
from wvdm_sc.physics import (crossings, debye_waller, evaluate_physics, retardation,
                             sheet_stiffness, uniform_xy)
from wvdm_sc.physics import crossing_report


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


def test_explicit_sheet_input():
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


def test_crossing_audit():
    assert crossings([1, 2, 3, 4], [0]*4) == []
    r = crossing_report(range(12), [0, 1, 0, 1, 0, -1, 0, 0, 1, -1, 1, 0])
    assert r == dict(sign_changes=[4, 8.5, 9.5], endpoint_touches=[0, 11],
                     interior_touches=[2], unresolved_intervals=[[6, 7]], no_intersection=False)
    assert crossing_report([1, 2], [1, 2])["no_intersection"]
    assert crossings([1, 2], [-1e-300, 1e-300]) == [1.5]
    for grid, y in [([1, 1], [1, 2]), ([1, 2], [0]), ([1, 2], [np.nan, 0])]:
        with pytest.raises(ValueError):
            crossing_report(grid, y)


def test_uniform_control_reproducibility():
    args = (.001, .002, [4, 6], [10, 20], 4, 12, 7)
    result = uniform_xy(*args)
    assert uniform_xy(*args) == result
    assert result["candidate_crossings_k"]["4,6"] == result["crossing_reports_k"]["4,6"]["sign_changes"]
    assert uniform_xy(.002, .004, [4, 6], [20, 40], 4, 12, 7)["scaled_helicity"] == result["scaled_helicity"]


def test_removed_entry_points_and_duplicate_keys(tmp_path):
    for cmd in ("predict", "benchmark", "screen", "compare", "blind-cif", "lofo"):
        with pytest.raises(SystemExit) as exc:
            main([cmd])
        assert exc.value.code == 2
    path = tmp_path / "input.json"
    path.write_text('{"source":"x","source":"y","conditions":"test","calculations":'
                    '{"london":{"mass_ratio":1,"density_3d_m3":0}}}')
    assert main(["physics-constrained", str(path)]) == 2


def test_fixed_coordinate_fixtures(monkeypatch, tmp_path):
    from scripts import fixtures
    for name in fixtures.DIGESTS:
        target = tmp_path / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(fixtures.fixture(name).read_bytes() + b"\n# changed\n")
    monkeypatch.setattr(fixtures, "ROOT", tmp_path)
    for name in fixtures.DIGESTS:
        with pytest.raises(ValueError, match="Changed CIF"):
            fixtures.fixture(name)


def test_aligned_xy_helicity(monkeypatch):
    # SC03. At zero twist an aligned configuration has zero current.
    class Aligned:
        def uniform(self, low, high, shape):
            return np.zeros(shape)

        def random(self, shape=None):
            return np.zeros(shape)

    monkeypatch.setattr(np.random, "default_rng", lambda _: Aligned())
    from wvdm_sc.xy import helicity
    result = helicity(.001, .002, 4, np.array([10., 20.]), 2, 4, 7)
    np.testing.assert_allclose(result, [.001, .001])
