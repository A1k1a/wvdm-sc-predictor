import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.loop_kernel import operator, root, transfer
from wvdm_sc.pair_scale import kernel, solve


@pytest.mark.parametrize("n", [3, 16, 37])
def test_convolution_matches_dense(n):
    x = .47
    v = np.random.default_rng(n).normal(size=n)
    for loop in (True, False):
        energy = c.m_e*c.c**2/c.e*1000
        d = transfer(x, n, energy, loop)
        grid = np.arange(n)
        # At a synthetic Einstein energy equal to the rest energy the two
        # vertices give two extra factors of the propagator.
        np.testing.assert_allclose(d, (1+(x*np.arange(2*n))**2)**(-3 if loop else -1))
        dense = kernel(x, n)
        if loop:
            for i in grid:
                for j in grid:
                    dense[i, j] = ((d[abs(i-j)] if i != j else -2*sum(d[1:i+1]))
                                   + d[i+j+1])/np.sqrt((2*i+1)*(2*j+1))
        np.testing.assert_allclose(operator(d) @ v, dense @ v, atol=1e-13)


def test_limit_and_effect():
    for flag in (False, True):
        assert root(.17, 14, 128, flag) is None
        assert root(.17, 14, 512, flag)["pair_scale_k"] > 0
    r = root(.83, 24.7, 64, False)
    assert r["pair_scale_k"] == pytest.approx(solve(.83, 24.7, 64)["pair_scale_k"], rel=1e-9)
    assert r["eigen_residual"] < 1e-10
    rest = c.m_e*c.c**2/c.e*1000
    assert root(1, rest, 32, True)["pair_scale_k"] < root(1, rest, 32, False)["pair_scale_k"]
    with pytest.raises(ValueError):
        root(0, 14, 16, True)


def test_eigen_shift_bound():
    from wvdm_sc.loop_kernel import eigen_shift_bound
    for n in (4, 25):
        for x in (0, .03, .9, 30):
            energy = c.m_e*c.c**2/c.e*1000/10
            a, b = (operator(transfer(x, n, energy, flag)) @ np.eye(n) for flag in (False, True))
            assert np.linalg.norm(a-b, 2) <= eigen_shift_bound(1., energy, n)


def test_archived_comparison():
    import csv
    import json
    from pathlib import Path
    from scripts.score_loop import score
    directory = Path(__file__).resolve().parents[1]/"evaluation"
    frozen = json.loads((directory/"frozen.json").read_text())
    with (directory/"labels.csv").open() as f:
        labels = {r["system"]: float(r["historical_tc_k"]) for r in csv.DictReader(f)}
    rows, stats = score(frozen, labels)
    assert (stats["covered"], stats["total"], stats["covered_zero_controls"]) == (9, 21, 0)
    assert stats["loop_mae_k"] == pytest.approx(21.63689889)
    assert stats["conventional_mae_k"] == pytest.approx(21.63689889)
    assert all(r["material_tc_k"] is None for r in frozen["systems"])
    from wvdm_sc.batch import theory_version
    assert frozen["theory_version"] == theory_version()
    for row in frozen["systems"]:
        if row["system"].startswith("La3Ni2O7"):
            assert not row["cases"]
        for case in row["cases"]:
            runs = case["runs"]
            assert [r["modes"] for r in runs] == [128, 512, 2048, 8192]
            assert abs(runs[-1]["delta_k"]) < 1e-9
            assert runs[-1]["eigen_shift_bound"] < 1.8e-12
            for model in ("loop", "conventional"):
                assert runs[-1][model]["eigen_residual"] < 1e-10
    with (directory/"comparison.csv").open() as f:
        saved = list(csv.DictReader(f))
    assert saved == [{k: "" if v is None else str(v) for k, v in r.items()} for r in rows]
    with pytest.raises(ValueError):
        score(frozen, {})
