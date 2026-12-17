"""WX12–17. Geometry, screening, row bounds and joins are independent checks."""
import csv
import json
import os

import numpy as np
import pytest
from scipy.integrate import quad

from evaluation import compare_expansion as ev
from wvdm_sc import expanded_screening as ex
from wvdm_sc.evidence import inventory
from wvdm_sc.multiband import leading
from wvdm_sc.sheet_inputs import _one
from wvdm_sc.spectrum import KB


def archive():
    return json.loads((ev.ROOT/"expanded_screening.json").read_text())


def test_intersection_and_two_vertices():
    assert ex.form(0) == 1 and ex.form(1) == ex.form(2) == 0
    for s in np.linspace(0, 1, 21):
        v = 2*quad(lambda z: np.pi*(1-z*z), s, 1)[0]
        assert ex.form(s) == pytest.approx(v/(4*np.pi/3), abs=1e-14)
    assert quad(lambda s: 2*s*ex.form(s)**2, 0, 1)[0] == pytest.approx(7/80, abs=1e-14)
    for s in (-1, float("inf"), float("nan")):
        with pytest.raises(ValueError):
            ex.form(s)


def test_missing_source_and_reference_only():
    data = dict(ex.cases(None))
    assert len(data) == 21 and sum(bool(v) for v in data.values()) == 10
    for name, item in inventory()["systems"].items():
        if name.startswith(("Cu ", "Au ", "Ba0.6K0.4Fe")):
            assert not data[name]
        for _, _, cell in data[name]:
            v = ex.project(cell)
            assert 0 < v["envelope_mu"] < v["point_mu"] and v["quadrature_error"] < 1e-12


def test_failures_preserved(monkeypatch):
    def fail(*args):
        raise ArithmeticError("Synthetic failure")
    monkeypatch.setattr(ex, "locate", fail)
    rows = ex.report()
    assert sum(r["status"] == "unresolved" for r in rows["systems"]) == 10
    assert all(r["material_tc_k"] is None for r in rows["systems"])
    with pytest.raises(ValueError):
        list(ev.rows(rows, ev.read()))


@pytest.mark.parametrize("prefix,t,window", [("FeSe", 8.5, 49.6), ("YBCO", 93, 80)])
def test_row_bound_against_full_grid_and_two_poles(prefix, t, window):
    row, = [s for s in archive()["systems"] if s["system"].startswith(prefix)]
    case, = row["cases"]
    pole = case["pole"]
    lam, energy = pole["lambda_ep"], pole["log_phonon_mev"]
    bounds = ev.upper(lam, t, energy, 32768), ev.upper(lam, t, window, 32768)
    assert 0 < bounds[0] < bounds[1] < 1
    for n in (32, 128):
        vals = [leading(_one(case["halfwidth_mev"], pole, mu), t, n)[0]
                for mu in (case["point_mu"], case["envelope_mu"], 0.)]
        assert 0 < vals[0] < vals[1] < vals[2] < float(bounds[0])
        # Remove normal renormalization and include two different phonon energies.
        i = np.arange(n)
        def d(j):
            return sum(lam*w/(1+(2*np.pi*KB*t*j/e)**2)
                       for w, e in ((.25, energy), (.75, window)))
        root = 1/np.sqrt(2*i+1)
        a = (d(i[:, None]-i)+d(i[:, None]+i+1))*root[:, None]*root
        rms = np.sqrt(.25*energy**2+.75*window**2)
        assert np.linalg.eigvalsh(a)[-1] < float(ev.upper(lam, t, rms, 8192))
    threshold = ev.necessary(lam, t)
    assert threshold > window and ev.upper(lam, t, threshold, 32768) < 1
    assert ev.upper(lam, t, threshold+.001, 8192) >= 1


def test_coverage_refinement_and_post_solve_scores():
    data, refs = archive(), ev.read()
    joined = list(ev.rows(data, refs))
    assert len(joined) == 21 and all(r["material_tc_k"] is None for r in joined)
    assert sum(r["envelope_k"] is None for r in joined) == 9
    for row in joined:
        if row["envelope_k"] is not None:
            assert 0 < row["boosted_point_k"] < row["envelope_k"] < row["no_repulsion_k"]
        else:
            assert row["no_repulsion_k"] is None
    for item in data["systems"]:
        for case in item["cases"]:
            for channel in ("envelope", "no_repulsion"):
                x, y, z = [r["lower_k"]+r["upper_k"] for r in case[channel]["runs"][-3:]]
                assert max(abs(y/x-1), abs(z/y-1)) < .001
    scores = ev.scores(joined)
    assert scores["covered"]["n"] == 12 and scores["positive"]["n"] == 10
    assert scores["covered"]["historical_k"]["envelope_k"] == pytest.approx(15.07212, abs=.0001)
    refs[0]["historical_k"] += 50
    changed = list(ev.rows(data, refs))
    assert changed[0]["envelope_k"] == joined[0]["envelope_k"]
    assert ev.scores(changed) != scores
    with (ev.ROOT/"expanded_comparison.csv").open() as f:
        assert list(csv.DictReader(f)) == [{k: "" if v is None else str(v) for k, v in r.items()}
                                          for r in joined]


def test_weak_bounds_replay_and_input_validation():
    data, refs = archive(), ev.read()
    results = list(ev.tests_at_references(data, list(ev.rows(data, refs))))
    with (ev.ROOT/"expansion_bounds.csv").open() as f:
        frozen = list(csv.DictReader(f))
    assert len(frozen) == len(results) == 13
    for record, expected in zip(results, frozen, strict=True):
        for key, value in expected.items():
            if not value:
                assert record.get(key) is None
            elif key in ("source", "system"):
                assert record[key] == value
            else:
                assert record[key] == pytest.approx(float(value), abs=1e-8)
    for invalid in (dict(data, theory_version="old"), dict(data, systems=data["systems"][:-1]),
                    dict(data, wvdm_spin_exchange_ev=0)):
        with pytest.raises(ValueError):
            list(ev.rows(invalid, refs))
    case = data["systems"][0]["cases"][0]
    case["envelope"]["runs"][-1]["at_high"] = 1
    with pytest.raises(ValueError, match="sign bracket"):
        list(ev.rows(data, refs))
    case["pole"]["lambda_ep"] += .001
    with pytest.raises(ValueError, match="phonon source"):
        list(ev.rows(data, refs))


@pytest.mark.skipif("SC_AUDIT_GIRI" not in os.environ, reason="Local source PDF optional")
def test_all_poles_frozen_before_labels():
    available = dict(ex.cases(os.environ["SC_AUDIT_GIRI"]))
    assert sum(bool(cases) for cases in available.values()) == 12
    for row in archive()["systems"]:
        assert [(r["source"], r["pole"]) for r in row["cases"]] == [
            (k, v) for k, v, _ in available[row["system"]]]
