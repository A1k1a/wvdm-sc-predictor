import json
import math
from pathlib import Path

import pytest

from wvdm_sc.cli import main
from wvdm_sc.field_response import binding, evaluate, twist_response
from wvdm_sc.physics import evaluate_physics, orbit_geometry


def test_orbit_without_dispersion():
    out = evaluate_physics(dict(source="FeSe Table I", conditions="alpha orbit",
                                calculations={"orbit_geometry": {"frequency_t": 60}}))
    geom = out["results"]["orbit_geometry"]
    assert geom["half_wavelength_angstrom"] == pytest.approx(73.577, rel=1e-5)
    assert orbit_geometry(240)["half_wavelength_angstrom"] == pytest.approx(73.577 / 2, rel=1e-5)
    with pytest.raises(ValueError):
        orbit_geometry(0)


def test_example_cli(capsys):
    path = Path(__file__).parents[1] / "examples/field_response.json"
    assert main(["field-response", str(path)]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["material_tc_k"] is None
    assert out["results"]["binding"]["binding_ev"] == .003
    rows = out["results"]["twists"][0]["estimates"]
    assert [r["curvature_ev_per_link"] for r in rows] == pytest.approx([.00202, .002005, .00200125])
    assert all(r["slope_ev_per_link"] == 0 for r in rows)


def test_shift_normalization_and_unstable_reference():
    assert binding(-4, -3)["binding_ev"] == -1
    for shift in (0, -20):
        for links in (1, 10):
            def energy(x):
                return shift + links * (3*x - x*x)
            steps = [dict(rad_per_link=h, plus_ev=energy(h), minus_ev=energy(-h)) for h in (.1, .2)]
            for r in twist_response("z", shift, links, steps)["estimates"]:
                assert r["curvature_ev_per_link"] == pytest.approx(-2)
                assert r["slope_ev_per_link"] == pytest.approx(3)


def test_no_legacy_fallback():
    payload = dict(source="synthetic", conditions="fixed charge", energy_definition="relative eV",
                   calculations={"binding": {"separated_ev": 0, "paired_ev": -1, "fermi_ev": 1}})
    with pytest.raises(ValueError):
        evaluate(payload)
    with pytest.raises(ValueError):
        binding(0, math.nan)
    step = dict(rad_per_link=.1, plus_ev=1, minus_ev=1)
    with pytest.raises(ValueError):
        twist_response("x", 0, 1, [step, step])
