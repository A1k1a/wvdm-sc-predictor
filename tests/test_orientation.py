import csv
import json
from pathlib import Path

import numpy as np
import pytest

from evaluation.check_deficit import diagnostics
from wvdm_sc import orientation as ori
from wvdm_sc.batch import theory_version
from wvdm_sc.cli import main


@pytest.mark.parametrize("order", [4, 8])
def test_gram_from_complete_quartet(order):
    z, weights = ori.sphere(order)
    for k in range(4):
        assert weights@abs(z[:, 1])**(2*k) == pytest.approx(1/(k+1))
    for degree in (1, 3):
        q = ori.monomials(z, degree)
        assert np.allclose(q.conj().T@(weights[:, None]*q), np.eye(degree+1))
    d = ori.amplitudes(z, weights)
    x = np.hstack(list(d))
    s = np.hstack(list(ori.PAULI))
    gram = x.conj().T@x
    assert np.allclose(gram, np.eye(6)-s.conj().T@s/3)
    assert np.linalg.eigvalsh(gram) == pytest.approx([0, 0, 1, 1, 1, 1], abs=1e-13)
    assert np.allclose(x@s.conj().T, 0)
    # Phase choice of the local transverse frame cancels in all matrix elements.
    phase = np.exp(1j*np.arange(len(z))[:, None])
    assert np.allclose(ori.amplitudes(z*phase, weights), d)
    assert np.allclose(ori.pair_block(d)[1, 2], -4/9)
    assert ori.verify(order)["maximum_identity_error"] < 1e-13


def test_retardation_sign_and_scope(capsys):
    with pytest.raises(ValueError):
        ori.sphere(3)
    assert main(["orientation-exchange", "--distance-a", "3.82"]) == 0
    expected = json.loads(Path("evaluation/orientation_exchange.json").read_text())
    for r in [expected, json.loads(capsys.readouterr().out)]:
        assert r["theory_version"] == theory_version()
        assert r["wvdm_spin_exchange_ev"] is r["material_tc_k"] is None
        assert r["trace_moment"] == "-39/8"
        assert r["projected_moment_in_bohr"] == pytest.approx(-1/6)
        for item in r["interactions"]:
            assert item["static"]["parallel_minus_s_ev"] < 0
            assert item["retarded"]["parallel_minus_s_ev"] > 0
            assert item["retarded"]["t0_minus_s_ev"] < 0
        assert r["interactions"][0]["retarded"]["flip_ev"] == pytest.approx(
            -1.813103e-29, rel=1e-6, abs=0)
    for distance in (.004, .1, 1, 100):
        row = ori.interaction(distance)["retarded"]
        assert row["transverse_ev"] < 0 < row["longitudinal_ev"]
        assert row["isotropic_pauli_ev"] < 0


def test_post_solve_deficit():
    with Path("evaluation/operator_deficit.csv").open() as stream:
        saved = list(csv.DictReader(stream))
    assert len(saved) == 12
    for row, check in zip(saved, diagnostics(), strict=True):
        assert row["system"] == check["system"] and row["source"] == check["source"]
        for key in ("point", "boost", "ring", "minimum_norm_for_instability"):
            assert float(row[key]) == pytest.approx(check[key], abs=1e-8)
        assert check["max_eigen_residual"] < 1e-9 and check["max_normal_residual"] < 1e-11
        change = check["ring"]-check["boost"]
        assert 0 <= change < 1e-6
        assert change <= check["ring_block_norm"] < 1e-4
        assert 0 < check["ring_uniform_norm_bound"] < .001
        for key in ("ring_block_norm", "ring_uniform_norm_bound"):
            assert float(row[key]) == pytest.approx(check[key], rel=1e-6, abs=1e-11)
        if row["system"].startswith(("FeSe", "YBCO")):
            assert check["minimum_norm_for_instability"] > .7
