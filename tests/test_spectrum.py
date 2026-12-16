"""JV01–17. Exact certificate checks, independent FFT and input-gate regressions."""
import csv
from fractions import Fraction as Q
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

from scripts.check_shared_response import (certificate_side, conflicts, dominance,
                                            exact_measures, pi_bounds)
from wvdm_sc import jarvis
from wvdm_sc.loop_kernel import operator
from wvdm_sc.spectrum import (KB, _matrix, eigen_bounds, gamma_bounds, interval,
                              shift_norm, temperature_shift, threshold)

ROOT = Path(__file__).resolve().parents[1]


def test_gamma_rational_infinite_enclosure():
    lo, hi = gamma_bounds()
    assert isinstance(lo, Q) and isinstance(hi, Q)
    assert Q("1.31814") < lo < hi < Q("1.31853")
    assert gamma_bounds(64)[1] > hi
    with pytest.raises(ValueError):
        gamma_bounds(3)


def test_comparison_and_tail_against_fft():
    e = np.array([7., 32., 77.])
    w = np.array([.6, .33, .13])
    for t in (3., 30., 200.):
        z = 2*math.pi*KB*t*np.arange(256)
        d = (w*e**2) @ (1/(e[:, None]**2 + z**2))
        f = (.7/(1+(z/80)**2)+.3/(1+(z/450)**2))**2
        a, b = (operator(k) @ np.eye(128) for k in (d, d*f))
        np.testing.assert_allclose(_matrix(d), a, atol=1e-13)
        values, vectors = np.linalg.eigh(a)
        assert np.linalg.eigvalsh(b)[-1] < values[-1]
        assert np.all(np.diff(abs(vectors[:, -1])/np.sqrt(2*np.arange(128)+1)) < 0)
        assert np.linalg.norm(a-b, 2) <= shift_norm(w @ e**2, t, 80)
        left, right = eigen_bounds(e, w, t, 32)
        assert left < values[-1] < right


def test_joint_temperature_and_visible_synthetic_response():
    base = interval([30], [1.])
    assert base["width_met"] and base["lower_k"] < 39.9 < base["upper_k"]
    assert threshold([30], [1.], base, 77, 64) == "below"
    assert threshold([30], [1.], base, 20, 64) == "reaches"
    assert threshold([30], [1.], dict(lower_k=None, upper_k=100), 20, 64) == "reaches"
    assert 0 < base["max_filter_shift_k"] < 1e-7
    assert temperature_shift([30], [1.], 0, 40) is None
    weak = interval([30], [.1], max_n=32)
    assert weak["lower_k"] is None and weak["max_filter_shift_k"] is None
    assert not weak["width_met"]
    # Test the temperature bound at a deliberately resolvable internal energy.
    def top(t, gap):
        z = 2*math.pi*KB*t*np.arange(128)
        d = 1/(1+(z/30)**2)/(1+(z/gap)**2)**2
        return np.linalg.eigvalsh(_matrix(d))[-1]-1

    pair = [brentq(top, 38., 41., args=(g,)) for g in (math.inf, 1e5)]
    assert 0 < pair[0]-pair[1] < temperature_shift([30], [1.], 38., 41., 1e5)


@pytest.mark.parametrize("energy,mass", [([], []), ([0], [1]), ([1], [0]), ([1], [-1]),
                                          ([1, 2], [1]), ([1], [math.inf])])
def test_invalid_measure(energy, mass):
    with pytest.raises(ValueError):
        interval(energy, mass)


def record():
    return dict(stability="stable", press="0 GPa", jid="test", atoms={"elements": ["Al"]},
                a2F_original_x=list(range(1, 51)), a2F_original_y=[0]*19+[10]+[0]*30)


def test_input_gate_and_label_independence(tmp_path):
    row = record()
    a = jarvis.analyze(row, "3D", .1, 32)
    assert a["single_pole"] is None and a["grid_over_source"] is None
    assert a["material_tc_k"] is None
    row["Tc"] = 1e30
    assert jarvis.analyze(row, "3D", .1, 32) == a
    for key, value, reason in [("stability", "unstable", "not_stable"),
                               ("press", None, "unknown_conditions"),
                               ("a2F_original_y", [0]*50, "empty_spectrum"),
                               ("a2F_original_y", [-1e-20]*50, "negative_weight"),
                               ("a2F_original_y", [math.nan]*50, "invalid_grid"),
                               ("a2F_original_x", list(range(-19, 31)), "nonpositive_energy_weight")]:
        result = jarvis.analyze({**row, key: value}, "2D", .1, 32)
        assert result["status"] == reason and "grid" not in result
    fake = tmp_path/"fake.zip"
    fake.write_bytes(b"wrong source")
    with pytest.raises(ValueError, match="review source"):
        jarvis.read_source(fake, "3D")


def test_exact_transfer_bounds_and_shared_response():
    lo, hi = pi_bounds()
    assert lo < Q("3.14159265358979323846") < hi
    source = record()
    source.update(lamb="1", wlog="210")
    g, _ = exact_measures(source)
    assert g[0][1] == 1
    a, b = [(Q(300), Q(2))], [(Q(300), Q(1))]
    ra = certificate_side(a, Q(10), True)
    rb = certificate_side(b, Q(10), False)
    assert 1 < dominance(ra, rb) < 2
    assert dominance(rb, ra) < 1
    common = conflicts({"a": (a, a), "b": (b, b)}, {"a": Q(5), "b": Q(15)})
    assert common[0]["tests"]["either"]["window_k"] == 5
    assert conflicts({"a": (b, b), "b": (a, a)}, {"a": Q(10), "b": Q(10)}) == []


def test_archived_exclusions_and_posthoc_scope():
    data = ROOT/"evaluation"
    with (data/"spectrum_scan.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len({(r["dimension"], r["jid"]) for r in rows}) == 1219
    covered = [r for r in rows if r["status"] == "conditional"]
    assert len(covered) == 494
    assert all(not r["material_tc_k"] for r in rows)
    assert all(r["grid_at_77K"] == "below" for r in covered)
    assert sum(r["grid_at_40K"] == "reaches" for r in covered) == 4
    audit = json.loads((data/"shared_response.json").read_text())
    assert sum("checks" in r for r in audit["rows"]) == 10
    assert sum("either" in r["tests"] for r in audit["contradictions"]) == 8
