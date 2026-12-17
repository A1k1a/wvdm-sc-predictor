import csv
import json
import os

import numpy as np
import pytest

from evaluation.all_controls import ROOT, errors, read
from wvdm_sc import noble
from wvdm_sc.batch import theory_version


def archive():
    return json.loads((ROOT/"noble_control.json").read_text())


def test_invalid_document_and_path(tmp_path):
    src = tmp_path/"unreviewed.pdf"
    src.write_bytes(b"new")
    with pytest.raises(ValueError):
        list(noble.outlines(src))
    name = next(iter(noble.PANELS))
    with pytest.raises(ValueError):
        noble.moments(name, np.zeros((2, 3)), 128)
    # Synthetic cumulative ramp with a uniform line width.
    curve = np.array([[0, 1, 1, 0, 0], [1, 2, 1, 0, 1]], dtype=float)
    row = noble.moments(name, curve, 8)
    assert row["negative_increment_weight"] == 0
    assert row["log_phonon_thz"] == pytest.approx(np.prod(np.arange(8)+.5)**(1/8))


def test_noble_controls_and_join():
    r = archive()
    assert r["theory_version"] == theory_version()
    data = read()
    assert len(data) == 21 and errors(data)["n"] == 12
    assert all(row["material_tc_k"] is None for row in data)
    assert sum(row["point_k"] is None for row in data) == 9
    assert all(row["point_k"] is None or row["point_k"] > 0 for row in data)
    with (ROOT/"all_controls.csv").open() as f:
        assert list(csv.DictReader(f)) == [{k: "" if v is None else str(v) for k, v in row.items()}
                                          for row in data]
    for entry, target in zip(r["systems"], (18.33049, 7.34356), strict=True):
        a, b = entry["moments"][-2:]
        assert abs(a["log_phonon_mev"]-b["log_phonon_mev"]) < 1e-5
        assert b["log_phonon_mev"] == pytest.approx(target, abs=1e-5)
        assert all(v["negative_increment_weight"] == 0 for v in entry["moments"])
        row, = [d for d in data if d["system"] == entry["system"]]
        assert 0 < row["point_k"] < row["alternative_point_k"] < .006
        for run in entry["cases"]:
            for control in run["controls"]:
                x, y, z = [q["lower_k"]+q["upper_k"] for q in control["compressed"][-3:]]
                assert abs(y/x-1) < .001 and abs(z/y-1) < .001
                assert all(q["at_low"] >= 1 > q["at_high"] for q in control["compressed"])


@pytest.mark.skipif("SC_AUDIT_GIRI" not in os.environ, reason="Local source PDF optional")
def test_noble_curves():
    for (name, curve), stored in zip(noble.outlines(os.environ["SC_AUDIT_GIRI"]),
                                     archive()["systems"], strict=True):
        assert name == stored["system"]
        for row in stored["moments"]:
            assert noble.moments(name, curve, row["steps"]) == pytest.approx(row)
