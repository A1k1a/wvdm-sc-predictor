import json
import os
from pathlib import Path

import numpy as np
import pytest

from wvdm_sc import source_spectrum as sp
from wvdm_sc.batch import theory_version
from wvdm_sc.cli import main


def archive():
    return json.loads(Path("evaluation/source_spectrum.json").read_text())


def test_document_gate_and_grid(tmp_path):
    path = tmp_path/"source.pdf"
    path.write_bytes(b"wrong version")
    with pytest.raises(ValueError, match="source document"):
        sp.curves(path)
    assert main(["source-spectrum", str(path)]) == 2
    points = tuple(map(np.array, ([65., 421.781, 707.], [120., 80., 60.],
                                   [80., 120., 180.], [539., 520., 538.])))
    xi, dos, e, w = sp.read_grid(points, 4)
    assert xi[1] == 0 and np.all(dos > 0)
    assert len(e) == 9 and np.all(np.diff(e) > 0) and np.all(w > 0)
    # Sum trapezoids independently on the irregular mesh.
    values = np.interp(e, e[::4], 1.5*(539.801-points[3])/(539.801-408.648))/e
    assert w.sum() == pytest.approx(np.diff(e)@(values[1:]+values[:-1]))
    with pytest.raises(ValueError):
        sp.read_grid(points, 0)
    with pytest.raises(ValueError):
        sp.read_grid((*points[:3], -points[3]+1100), 2)


def test_archive_independent_moments_and_contrasts():
    row = archive()
    assert row["theory_version"] == theory_version()
    assert row["sha256"] == sp.DIGEST and row["material_tc_k"] is None
    for item in row["moments"]:
        assert round(item["lambda_ep"], 2) == 1.86
        assert round(item["log_phonon_mev"], 1) == 14.5
    values = {}
    for case in row["cases"]:
        a, b = case["runs"][-2:]
        assert (b["modes"], b["cells"], b["splits"]) == (1024, 32, 2)
        assert abs(a["lower_k"]-b["lower_k"]) < .006
        values[case["case"]] = b["lower_k"]
    assert values["flat"]-values["dispersive"] == pytest.approx(3.51, abs=.01)
    assert values["dispersive"]-values["pole"] == pytest.approx(.23, abs=.01)
    assert values["no_static"] > values["flat"]
    assert abs(values["loop"]-values["dispersive"]) < .005
    assert abs(values["frame"]-values["dispersive"]) < .02


@pytest.mark.skipif("SC_AUDIT_KO" not in os.environ, reason="Local source PDF optional")
def test_replay_reviewed_plot():
    points = sp.curves(os.environ["SC_AUDIT_KO"])
    assert list(map(len, points)) == [206, 206, 880, 880]
    row = archive()
    for splits, expected in zip((1, 2, 4), row["moments"]):
        raw = sp.moments(sp.read_grid(points, splits))
        assert raw["lambda_ep"] == pytest.approx(expected["lambda_ep"], rel=1e-12)
        assert raw["log_phonon_mev"] == pytest.approx(expected["log_phonon_mev"], rel=1e-12)
    data = sp.read_grid(points, 1)
    values = next(r["values"] for r in sp.inventory()["systems"][sp.NB]["evidence"]
                  if r["kind"] == "published_rpa")
    band, e, w = sp.sample(data, values, 2)
    assert band.mu == pytest.approx(values["mu_static"])
    result = sp.screened.crossing(band, e, w, 128, width_k=.005)
    assert abs(result["lower_k"]-row["cases"][0]["runs"][0]["lower_k"]) < .005
