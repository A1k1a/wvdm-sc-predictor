import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from wvdm_sc.microscopic import (
    box_addition, density_limit, free_orbit, kinetic_ev, loop_translation_ev,
    single_electron, two_body_control, vacuum_terms,
)
from wvdm_sc.physics import crossings

ROOT = Path(__file__).resolve().parents[1]


def test_loop_identity_and_dilute_limit():
    s = single_electron()
    assert s["angular_momentum_over_hbar"] == pytest.approx(.5)
    assert s["estimated_abs_charge_over_e"] == pytest.approx(.910318, abs=1e-6)
    k = np.array([0., 1e-12, 1., 1e4])
    np.testing.assert_allclose(loop_translation_ev(s["radius_m"], k), kinetic_ev(k))
    assert kinetic_ev(k)[1] > 0
    assert density_limit(8e-12)["kinetic_fermi_ev"] / density_limit(1e-12)["kinetic_fermi_ev"] == pytest.approx(4)
    with pytest.raises(ValueError):
        density_limit(0)


def test_spin_count_and_shell_limit():
    n = .08
    assert box_addition(n, 1)["addition_ev"] == 0
    assert box_addition(n, 2)["removal_ev"] == 0 < box_addition(n, 2)["addition_ev"]
    r = box_addition(n, 3)
    assert r["addition_ev"] == r["removal_ev"] > 0
    assert box_addition(n, 131072)["addition_ev"] == pytest.approx(
        density_limit(n)["kinetic_fermi_ev"], rel=.001)


def test_bare_orbit_and_dipole():
    assert free_orbit(570)["bare_depth_mev"] == pytest.approx(65.988, abs=.001)
    assert free_orbit(570)["bare_cyclotron_mass_me"] == pytest.approx(1.)
    radius = single_electron()["radius_m"]
    assert vacuum_terms(3.82)["attraction_fraction"] == pytest.approx(2*(radius/3.82e-10)**2, abs=1e-15)


def test_twist_without_binding():
    r = two_body_control(6, 3.82, [.01, .005, .0025])
    assert r["ground_ev_above_free_threshold"] >= r["potential_lower_bound_ev"] > 0
    assert r["eigen_residual_ev"] < 1e-10
    a, b, c = [v["curvature_ev_per_link"] for v in r["electron_twist_response"]["estimates"]]
    assert min(a, b, c) > 0
    assert abs(b-c) < abs(a-b)
    assert r["material_tc_k"] is None


def test_archived_inputs_and_all_crossings():
    m = json.loads((ROOT/"data/microscopic_checks.json").read_text())
    for path, digest in m["sha256"].items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest, path
    assert m["material_tc_k"] is None
    x = json.loads((ROOT/"data/xy_limit_control.json").read_text())
    for pair, result in x["crossings"].items():
        a, b = (np.array(x["scaled_helicity"][n]) for n in pair.split(","))
        delta = a-b
        grid = np.array(x["reduced_temperature"])
        assert crossings(grid, delta.mean(axis=0)) == pytest.approx(result["mean_curve_crossings"])
        for row, expected in zip(delta, result["individual_crossings"], strict=True):
            assert crossings(grid, row) == pytest.approx(expected)
