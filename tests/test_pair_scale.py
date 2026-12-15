import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.cli import main
from wvdm_sc.pair_scale import kernel, solve, report


def test_small_blocks_and_unresolved():
    # EP02. N=1 gives H00=D1. N=2 tests the mass subtraction on row 1.
    np.testing.assert_allclose(kernel(1, 2), [[.5, .7/math.sqrt(3)],
                                             [.7/math.sqrt(3), (.1-1)/3]])
    assert solve(2, 1, 1)["pair_scale_k"] == pytest.approx(.001*c.e/(2*math.pi*c.k))
    assert solve(.5, 1, 1) is None
    with pytest.raises(ValueError):
        solve(1, float("nan"), 1)


def test_scale_and_truncation():
    a = solve(.83, 24.7, 64)
    b = solve(.83, 49.4, 64)
    assert b["pair_scale_k"] == pytest.approx(2*a["pair_scale_k"])
    assert abs(a["residual"]) < 1e-10


def test_registry_and_sensitivity(capsys):
    assert main(["pair-scale"]) == 0
    rows = json.loads(capsys.readouterr().out)["systems"]
    assert len(rows) == 21 and all(r["material_tc_k"] is None for r in rows)
    cases = [case for row in rows for case in row["cases"]]
    assert len(cases) == 9
    assert all(not r["cases"] for r in rows if r["system"].startswith("La3Ni2O7"))
    for case in cases:
        scale = case["phonon_only"]
        if scale["last_change_k"] is None:
            assert case["input"]["values"]["lambda_ep"] == .17
            assert scale["pair_scale_k"] is None
            continue
        if case["input"]["values"]["lambda_ep"] == .246:
            # YBCO still drifts appreciably at this small cutoff.
            assert scale["last_change_k"] == pytest.approx(.03413563, abs=1e-7)
        else:
            assert abs(scale["last_change_k"]) < .001
        assert case["sensitivity_minus_alpha"]["pair_scale_k"] < scale["pair_scale_k"]
        assert case["sensitivity_plus_alpha"]["pair_scale_k"] > scale["pair_scale_k"]


def test_no_input_imputation_or_labels():
    payload = json.loads((Path(__file__).parents[1]/"examples/hydride_phonons.json").read_text())
    row = payload["records"][0]["values"]
    row["exp_tc_k"] = 190
    with pytest.raises(ValueError):
        report(payload)
    del row["exp_tc_k"], row["lambda_ep"]
    with pytest.raises(ValueError):
        report(payload)
