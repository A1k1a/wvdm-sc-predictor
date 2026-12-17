import csv
import json
from math import pi

import numpy as np
import pytest
from scipy import constants as c

from evaluation.compare_controls import ROOT, summary, table
from wvdm_sc.density import ARMS, inputs, screen
from wvdm_sc.evidence import inventory
from wvdm_sc.frequency_blocks import blocks, evaluate, locate, odd_sum, operator
from wvdm_sc.multiband import leading, reduced
from wvdm_sc.sheet_inputs import _one

BAND = _one(5000., dict(log_phonon_mev=20., lambda_ep=.8), .25)


def test_state_count_screening_and_form_factor():
    n = 3/20
    for arm in ARMS:
        row = screen(3, 20, arm)
        k = row["k_inv_a"]/c.angstrom
        assert k**3/(3*pi*pi) == pytest.approx(n/c.angstrom**3)
        if arm == "point":
            assert 3*row["halfwidth_mev"] == pytest.approx(1000*(c.hbar*k)**2/(c.m_e*c.e))
            assert row["mu"] == pytest.approx(row["point_tf"], rel=1e-13)
        elif arm == "ring":
            assert 0 < row["point_tf"]-row["mu"] <= row["ring_mu_change_bound"]
        elif arm == "lindhard":
            assert row["mu"] > row["point_tf"]
    with pytest.raises(ValueError):
        screen(3, 0, "point")
    with pytest.raises(ValueError):
        screen(1, 1, "guess")


def test_reject_duplicate_and_missing_inputs():
    data = inventory()["systems"]
    raw = next(row["evidence"] for key, row in data.items() if key.startswith("MgB2"))
    assert not list(inputs([r for r in raw if r["kind"] != "valence_cell"]))
    with pytest.raises(ValueError):
        list(inputs(raw+raw))


@pytest.mark.parametrize("m,p", [(2, 2), (47, 8), (2048, 16)])
def test_odd_identity_and_partition(m, p):
    i, w = blocks(m, p)
    assert sum(w) == m and all(w % 2 == 1)
    assert np.array_equal(np.cumsum(w)-1, i+(w-1)/2)
    for length in (.035, 6., 5000.):
        def f(x):
            return 1/(1+(x/length)**2)
        j = np.arange(m)
        exact = (f(i[:, None]-j)-f(i[:, None]+j+1)).sum(axis=1)
        assert odd_sum(i, m, length) == pytest.approx(exact, abs=1e-10, rel=1e-11)
    with pytest.raises(ValueError):
        blocks(2**51, p)


def test_block_operator_vs_full_fft_and_convergence():
    m, temperature = 128, 11.
    op, _ = reduced(BAND, temperature, m)
    full, _ = operator(BAND, temperature, m, m)
    assert np.max(abs(full-op@np.eye(m))) < 1e-12
    assert np.max(abs(full-full.T)) < 1e-14
    exact = leading(BAND, temperature, 4096)[0]
    coarse, fine = (evaluate(BAND, temperature, 4096, p)[0] for p in (8, 96))
    assert abs(fine-exact) < abs(coarse-exact)
    assert abs(fine-exact) < 1e-5
    trial = locate(BAND, 32, 64)
    assert leading(BAND, trial["lower_k"]*.99, trial["modes"])[0] > 1
    assert leading(BAND, trial["upper_k"]*1.01, trial["modes"])[0] < 1


def archives():
    with (ROOT/"labels.csv").open() as stream:
        labels = list(csv.DictReader(stream))
    return (json.loads((ROOT/"density_control.json").read_text()),
            json.loads((ROOT/"source_spectrum.json").read_text()), labels)


def test_archive_and_join():
    gas, source, labels = archives()
    rows = list(table(gas, source, labels))
    assert all(r["material_tc_k"] is None for r in rows)
    with (ROOT/"control_comparison.csv").open() as stream:
        assert list(csv.DictReader(stream)) == [
            {k: "" if v is None else str(v) for k, v in r.items()} for r in rows]
    score = summary(rows)
    assert score["covered"] == 10 and score["total"] == 21
    assert score["max_ring_shift_k"] < .0003
    assert score["subset_mae_k"]["point_abs_error_historical_k"] == pytest.approx(21.19, abs=.01)
    assert [(r["comparison_low_k"], r["comparison_high_k"]) for r in rows
            if r["comparison_high_k"] != r["historical_k"]] == [(172, 184)]
    for system in gas["systems"]:
        for case in system["cases"]:
            for r in case["controls"]:
                x, y, z = [a["lower_k"]+a["upper_k"] for a in r["compressed"][-3:]]
                assert abs(y/x-1) < .0004 and abs(z/y-1) < .00021
    # Label changes affect errors only.
    for r in labels:
        r["historical_tc_k"] = "0"
    alternate = list(table(gas, source, labels))
    for a, b in zip(rows, alternate):
        for key in ("point_k", "ring_k", "gwpt_point_k", "rpa_pole_k", "curve_k"):
            assert a[key] == b[key]


def test_incomplete_archives_are_not_scored():
    gas, source, labels = archives()
    with pytest.raises(ValueError, match="coverage"):
        list(table(gas, source, labels[:-1]))
    with pytest.raises(ValueError, match="snapshots"):
        list(table(gas, dict(source, theory_version="other"), labels))
    record = next(r for r in gas["systems"] if r["cases"])
    record["cases"][0]["controls"][1]["compressed"][-1]["at_low"] = .4
    with pytest.raises(ValueError, match="bracket"):
        list(table(gas, source, labels))
