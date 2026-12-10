import math

import numpy as np
import pytest

from wvdm_sc.periodic import FCC
from wvdm_sc.dielectric_screening import ScreenedFCC, lindhard


def test_response_limits_and_cusp():
    assert lindhard(0) == 1
    assert lindhard(1) == .5
    assert lindhard(1-1e-8) > .5 > lindhard(1+1e-8)
    assert lindhard(.5) == pytest.approx(.5+3*math.log(3)/8)
    assert lindhard(2) == pytest.approx(.5-3*math.log(3)/8)
    assert lindhard(1e5)*1e10 == pytest.approx(1/3)
    with pytest.raises(ValueError):
        lindhard(-1)


def test_two_star_limit_matches_independent_original():
    old = FCC(3.615, 3, 2)
    new = ScreenedFCC(3.615, 3, "tf", two_stars=True)
    for sector in range(4):
        for k in ([0, 0, 0], [.5]*3, [.13, -.21, .34]):
            np.testing.assert_allclose(old.levels(k, sector), new.levels(k, sector), atol=1e-10)
    assert new.filling(6) == pytest.approx(old.filling(6))


def test_finite_wavevector_and_basis():
    tf = ScreenedFCC(3.615, 3, "tf")
    small = ScreenedFCC(3.615, 3, "lindhard")
    large = ScreenedFCC(3.615, 4, "lindhard")
    assert small.table[0] == 0
    assert small.table[3] < tf.table[3] < 0
    for k in ([0, 0, 0], [.5]*3, [.2, .3, .4]):
        # Nested variational spaces at fixed potential.
        assert large.levels(k)[0] <= small.levels(k)[0]+1e-10
        np.testing.assert_allclose(large.levels(k), large.levels(-np.array(k)), atol=1e-10)
    assert large.face_minimum(12)["min_ev"] == pytest.approx(large.edges()["L_lower_ev"])


def test_archive_tracks_face_relative_to_each_filling():
    import json
    from pathlib import Path

    path = Path(__file__).resolve().parents[1]/"data/cu_screening.json"
    data = json.loads(path.read_text())
    assert data["material_tc_k"] is None
    assert len(data["cases"]) == 30
    for row in data["cases"]:
        for face in row["face"]:
            assert face["min_ev"]-row["mu_ev"] == pytest.approx(row["L_minus_mu_ev"])
            assert face["min_ev"] > row["mu_ev"]
