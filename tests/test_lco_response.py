import json
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c
from scipy.special import spherical_jn, spherical_yn

from scripts.lco_bridge import geometry, project
from scripts.check_lco_response import reduce_scan, report
from wvdm_sc.scalar_response import radial_change, monopole_power_per_coulomb_squared


@pytest.mark.parametrize("region,charge", [("bridge", 2), ("lanthanum", 14),
                                           ("plane", -10), ("full", -18)])
def test_neutral_mirrored_embedding(region, charge):
    atoms, xyz, q = geometry(.04, 2, region)
    assert sum(q) == -charge
    assert atoms[2] == ("O", [0, 0, .04])
    sites = dict(zip(map(tuple, xyz), q))
    assert len(sites) == len(q)
    for (x, y, z), val in sites.items():
        assert sites[-x, y, z] == sites[x, y, -z] == val
    assert not any(tuple(p) in sites for _, p in atoms)


def test_phase_and_origin():
    spin = np.diag([1., -1., 0.])
    h = np.array([[[0., -.3, 0.], [-.3, 0., 0.], [0., 0., 1.]]]*2)
    z = np.array([[0., .1, 0.], [.1, 0., 0.], [0., 0., 0.]])
    result = project(spin, h, [[0], [1]], [2], z+4*np.eye(3))
    assert result["hopping_ev"] == pytest.approx(.3)
    assert result["z_lr_a"] == pytest.approx(.1)
    with pytest.raises(ValueError):
        project(spin*0, h, [[0], [1]], [2], z)


@pytest.mark.parametrize("order", [0, 1])
def test_outgoing_transfer(order):
    a, r, k = 1e-10, 4e-10, 8e9
    energy = k*c.hbar*c.c/c.e

    def derivative(x):
        return spherical_jn(order, x, True)+1j*spherical_yn(order, x, True)

    expected = (r/a)**(order+2)*derivative(k*r)/derivative(k*a)
    assert 1+radial_change(order, energy, a, r) == pytest.approx(expected)
    assert radial_change(order, 0, a, r) == radial_change(order, energy, a, a) == 0
    with pytest.raises(ValueError):
        radial_change(order, energy, r, a)


def test_small_transfer_and_radiated_flux():
    a, r, k = 1e-13, 2e-10, 1e5
    energy = k*c.hbar*c.c/c.e
    assert radial_change(0, energy, a, r).real/(k*r)**2 == pytest.approx((1-(a/r)**2)/2)
    assert radial_change(1, energy, a, r).imag/(k*r)**3 == pytest.approx(-(1-(a/r)**3)/6)

    def fields(radius):
        p = np.exp(1j*k*radius)/radius
        return p, p*(1j*k-1/radius)/(1j*k)

    charge = 4*np.pi*a*a*np.sqrt(c.epsilon_0)*fields(a)[1]
    p, e = fields(r)
    power = 2*np.pi*r*r*c.c*(p*e.conjugate()).real
    assert power/abs(charge)**2 == pytest.approx(monopole_power_per_coulomb_squared(energy, a))
    assert monopole_power_per_coulomb_squared(0, a) == 0


def test_recompute_archive():
    path = Path(__file__).resolve().parents[1]/"data/lco_response.json"
    saved = json.loads(path.read_text())
    scans = [group["samples"] for group in saved["scans"]]
    fields = [group["samples"] for group in saved["field_scans"]]
    for original, actual in zip(saved["exterior"], report(scans, fields)["exterior"]):
        for key in original:
            assert np.allclose(original[key], actual[key], rtol=1e-6, atol=0)
    # Independent parity, finite-field and boundary checks on the saved electronic runs.
    for scan in saved["scans"]:
        recomputed = reduce_scan(scan["samples"])
        assert recomputed["derivatives"][1]["curvature_ev_a2"] == pytest.approx(
            scan["derivatives"][1]["curvature_ev_a2"])
        fine = recomputed["derivatives"][1]
        assert abs(fine["g_ev_a"]) < 1e-5
        assert fine["curvature_ev_a2"] < 0
        assert (fine["stiffness_ev_a2"] > 0) == (scan["samples"][0]["region"] == "lanthanum")
    from scripts.check_lco_response import field_scan
    for group in saved["field_scans"]:
        result = field_scan(group["samples"])
        assert result["dt_du_dfield_ev_per_v"] == pytest.approx(group["dt_du_dfield_ev_per_v"])
        assert result["mirror_residual_ev"] < 1e-6
        if group["gradient_tol"] is not None:
            assert all(r["gradient_norm"] < group["gradient_tol"] for r in group["samples"])
        with pytest.raises(ValueError):
            field_scan(group["samples"][:3])
    refined = [g["dt_du_dfield_ev_per_v"] for g in saved["field_scans"] if g["gradient_tol"]]
    assert len(refined) == 2
    assert refined[0] == pytest.approx(refined[1], rel=1e-3)


def test_region_stability_and_input_consistency():
    saved = json.loads((Path(__file__).resolve().parents[1]/"data/lco_response.json").read_text())
    assert {s["positive_at_both_steps"] for s in saved["scans"]} == {True, False}
    assert saved["bulk_pair_binding_ev"] is saved["tc_k"] is None
    rows = saved["scans"][0]["samples"]
    rows[0]["gradient_tol"] = 1e-9
    with pytest.raises(ValueError, match="gradient"):
        reduce_scan(rows)
    from scripts.check_lco_response import field_scan
    corners = saved["field_scans"][0]["samples"]
    corners[0]["hopping_ev"] = float("nan")
    with pytest.raises(ValueError, match="finite"):
        field_scan(corners)
