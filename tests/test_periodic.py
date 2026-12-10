import json
from pathlib import Path

import numpy as np
import pytest

from wvdm_sc.periodic import FCC, form_factor, hydrogen_shell_test
from wvdm_sc.microscopic import kinetic_ev

DATA = Path(__file__).resolve().parents[1]/"data"


def test_free_folding_and_bragg_degeneracy():
    model = FCC(3.615, 3, 0)
    assert model.edges()["L_split_ev"] == pytest.approx(0)
    assert model.edges()["gamma_curvature"][-1]["mass_me"] == pytest.approx(1)
    grid = np.arange(-6, 6)+.5
    k2 = (grid[:, None, None]**2+grid[None, :, None]**2+grid**2).ravel()
    energies = np.sort(kinetic_ev(model.g*np.sqrt(k2)/4))
    r = model.filling(4)
    np.testing.assert_allclose([r["occupied_ev"], r["empty_ev"]], energies[127:129])
    with pytest.raises(ValueError):
        model.filling(3)


def test_fixed_basis_curvature_and_symmetry():
    a = FCC(3.615, 4, 2)
    b = FCC(3.615, 5, 2)
    ma = a.edges()["gamma_curvature"][-1]["mass_me"]
    mb = b.edges()["gamma_curvature"][-1]["mass_me"]
    assert ma == pytest.approx(mb, rel=2e-6)
    assert ma > 1
    np.testing.assert_allclose(a.levels([.1, .2, .3]), a.levels([-.3, .1, .2]), atol=1e-10)
    assert a.face_minimum(12)["min_ev"] == pytest.approx(a.edges()["L_lower_ev"])


def test_extra_shell_has_atomic_cost_and_small_band_effect():
    assert form_factor(0., True) == 1
    assert 0 < 1-form_factor(3., True) < 1e-5
    assert hydrogen_shell_test()["extra_2S_2P_MHz"] == pytest.approx(7288, rel=.001)
    rows = json.loads((DATA/"periodic_control.json").read_text())["cases"]
    p, s = [r for r in rows if r["stars"] == 2 and r["cutoff"] == 4]
    bound = sum(n*abs(p["potential_ev"][i]-s["potential_ev"][i]) for i, n in [("3", 8), ("4", 6)])
    assert bound < .00011
    for r in (p, s):
        assert min(f["min_ev"] for f in r["face"]) > max(v["empty_ev"] for v in r["filling"])
    assert abs(p["L_split_ev"]-s["L_split_ev"]) <= 2*bound
