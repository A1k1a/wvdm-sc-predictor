"""JC01–05. Independent signed tests of compression and integer witnesses."""
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
import pytest

from scripts.check_static_window import coefficients, propose, verify
from wvdm_sc.spectrum import KB, _matrix


def test_reciprocal_patches_and_static_nullspace():
    p = np.array([.2, .3, .5])
    q = np.arange(1, 13, 2)
    n = len(q)
    rng = np.random.default_rng(92)
    raw = rng.random((3, 3))
    d = (raw+raw.T)[:, :, None]/p[:, None, None]/(1+np.arange(2*n)**2)
    static = np.array([[10., 1., 0.], [1., 3., 2.], [0., 2., 6.]])/p[:, None]
    u = np.array([2., 3., -1., -1., 0., -3.])
    v = np.sqrt(q)*u
    h = _matrix(np.einsum("a,abj->j", p, d))
    patches = np.zeros((3, n, 3, n))
    for a, i, b, j in np.ndindex(patches.shape):
        term = d[a, b, abs(i-j)]+d[a, b, i+j+1]-2*static[a, b]
        if a == b and i == j:
            term -= d[a, :, 0].sum()+2*d[a, :, 1:i+1].sum()
        patches[a, i, b, j] = term*np.sqrt(p[a]/p[b]/q[i]/q[j])
    full = patches.reshape(3*n, 3*n)
    lifted = np.kron(np.sqrt(p), v)
    np.testing.assert_allclose(full, full.T)
    assert lifted @ full @ lifted == pytest.approx(v @ h @ v)
    assert np.linalg.eigvalsh(full)[-1] >= v @ h @ v/(v @ v)


def test_signed_coefficients_and_exact_probe():
    u = [5, 3, -6, -2]
    q, norm = coefficients(u)
    d = 1/(1+np.arange(8)**2)
    v = np.sqrt(np.arange(1, 8, 2))*u
    assert np.dot(q, d[1:]) == pytest.approx(v @ _matrix(d) @ v)
    assert norm == pytest.approx(v @ v)
    for bad in ([0, 0], [1, -2], [1., -1.], [2**31, -(2**31)]):
        with pytest.raises(ValueError):
            coefficients(bad)
    trial = propose(np.array([KB*100]), np.array([5.]), 10., 128)
    assert sum(trial) == 0
    assert verify([(Q(100), Q(5))], Q(10), trial) > 1
    assert verify([(Q(100), Q(1, 100))], Q(10), trial) < 1


def test_all_archived_static_trials_are_balanced():
    root = Path(__file__).resolve().parents[1]/"evaluation"
    for name in ("static_controls", "static_scan"):
        report = json.loads((root/f"{name}.json").read_text())
        assert report["material_tc_k"] is None
        assert report["posthoc"] == (name == "static_controls")
        for r in report["rows"]:
            for w in r["witnesses"].values():
                assert sum(w["trial"]) == 0
                assert len(w["trial"]) == w["modes"] <= report["limit"]
                assert w["lower_ppm"] > 1_000_000
    assert report["eligible_by_temperature"] == {"10": 494, "20": 494}
    for t, count in (("10", 15), ("20", 2)):
        assert sum(len(r["witnesses"]) == 2 for r in report["rows"]
                   if r["temperature_k"] == t) == count
