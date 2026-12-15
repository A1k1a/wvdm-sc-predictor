import json
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c

from scripts.ybco_spectrum import PDF_SHA256, moments, read_paths
from wvdm_sc.evidence import inventory
from wvdm_sc.loop_kernel import operator, root
from wvdm_sc.spectral_kernel import isotropic_root, signed_bound, transfers


@pytest.mark.parametrize("loop", [False, True])
def test_spectral_line_reduces_to_einstein(loop):
    for e in (25., c.m_e*c.c**2/c.e*1000):
        result = isotropic_root([e, e], [.6, .2], 32, loop)
        assert result["pair_scale_k"] == pytest.approx(root(.8, e, 32, loop)["pair_scale_k"])
        assert result["eigen_residual"] < 1e-10


@pytest.mark.parametrize("loop", [False, True])
@pytest.mark.parametrize("temperature_k", [.1, 10., 100.])
def test_signed_dense_mass_subtraction_and_tail(loop, temperature_k):
    # YB04 and YB07. Use both signs and a mass different from the pairing spectrum.
    n = 39
    e = np.array([5., 19., 33.])
    p, m = np.array([.013, -.006, .043]), np.array([.1, .03, .07])
    transfer_mev = 2*np.pi*c.k*temperature_k/(c.e*1e-3)
    x = transfer_mev/e.max()
    pair, mass = [transfers(x, n, e, v, loop) for v in (p, m)]
    computed = operator(pair, mass) @ np.eye(n)
    def line(j):
        y = transfer_mev*j
        f = 1/(1+(y*c.e*1e-3/(c.m_e*c.c**2))**2) if loop else 1.
        return f*f/(1+(y/e)**2)
    dense = np.empty((n, n))
    for j in range(n):
        for k in range(n):
            entry = p@(line(abs(j-k))+line(j+k+1))
            if j == k:
                entry -= m@(line(0)+2*sum(line(i) for i in range(1, j+1)))
            dense[j, k] = entry/np.sqrt((2*j+1)*(2*k+1))
    np.testing.assert_allclose(computed, dense, atol=1e-13)
    top = np.linalg.eigvalsh(dense)[-1]
    assert top <= signed_bound(e, p, n)["finite_upper"]
    for split in (1, 4, n, 1024):
        bound = signed_bound(e, p, split)
        assert top <= bound["infinite_constant"]+bound["tail_coefficient_k"]/temperature_k


def test_invalid_spectrum_and_inconclusive_bound():
    assert signed_bound([2.], [1.], 2)["excluded_strictly_above_k"] is None
    with pytest.raises(ValueError):
        signed_bound([2.], [1., 2.], 2)
    with pytest.raises(ValueError):
        isotropic_root([2., 3.], [.2, -.01], 16, False)
    with pytest.raises(ValueError):
        moments(np.array([1., 2.]), np.array([1., -.1]), np.ones(2))
    with pytest.raises(ValueError):
        read_paths(b"unreviewed")
    m = moments(np.array([.5, 1.5]), np.ones(2), np.array([1., -1.]))
    assert m["one_mev_bins"]["log_mev"] == pytest.approx(np.sqrt(.75))
    assert m["piecewise_linear"][-1]["d_area"] == pytest.approx(0.)


def test_archived_curve_and_conditions():
    saved = json.loads((Path(__file__).parents[1]/"data/ybco_spectrum.json").read_text())
    assert saved["sha256"] == PDF_SHA256
    row = inventory()["systems"]["YBCO (YBa2Cu3O7 ruler)"]
    record, = [r for r in row["evidence"] if r["kind"] == "phonons"]
    assert record["source"] == saved["source"]
    series = saved["piecewise_linear"]
    assert abs(series[-1]["log_mev"]-series[-2]["log_mev"]) < .0001
    assert record["values"] == dict(lambda_ep=saved["table_I"]["s"],
                                    log_phonon_mev=round(series[-1]["log_mev"], 2))
    for data in [*series, saved["one_mev_bins"]]:
        for channel in ("s", "d"):
            assert round(data[channel+"_area"], 3) == saved["table_I"][channel]
    runs = saved["midpoint_multimode"]
    assert [r["modes"] for r in runs] == [128, 512, 2048, 8192]
    for model in ("s_loop", "s_conventional"):
        assert abs(runs[-1][model]["pair_scale_k"]-runs[-2][model]["pair_scale_k"]) < 1e-6
        assert runs[-1][model]["pair_scale_k"] == pytest.approx(1.455276, abs=1e-6)
    d = runs[-1]["d_bound_both"]
    assert d["excluded_strictly_above_k"] == pytest.approx(.0050358251)
    assert d["infinite_constant"]+d["tail_coefficient_k"]/.00504 < 1
    assert saved["material_tc_k"] is None
