import json
from pathlib import Path

import numpy as np
import pytest

from scripts.check_bridge_response import report
from wvdm_sc.bridge_response import (
    bond_kernel, displacement_scan, pole_fraction, sector_shift_ev,
)


def test_centered_scan_keeps_odd_signal_and_truncation():
    x = np.arange(-2, 3)*0.1
    coarse, fine = displacement_scan(0.1, 2*x*x, 1+x*x+x**4)
    for row in (coarse, fine):
        assert row["force_ev_a"] == pytest.approx(0)
        assert row["stiffness_ev_a2"] == pytest.approx(4)
        assert row["g_ev_a"] == pytest.approx(0)
    assert coarse["curvature_ev_a2"]-2 == pytest.approx(4*(fine["curvature_ev_a2"]-2))
    assert displacement_scan(0.1, x, -x)[1]["g_ev_a"] == pytest.approx(-1)


def test_static_isotope_and_poles():
    a = bond_kernel(3, 16, 1, 1, 0)
    b = bond_kernel(3, 18, 1, 1, 0)
    assert a["linear_ev"] == b["linear_ev"] == 1/6
    assert b["quadratic_ev"]/a["quadratic_ev"] == pytest.approx((16/18)**0.5)
    w = a["phonon_ev"]
    assert w == pytest.approx(0.028, rel=0.01)
    assert bond_kernel(3, 16, 1, 1, -2*w)["quadratic_ev"] == pytest.approx(a["quadratic_ev"]/2)
    assert pole_fraction(w, w) == pytest.approx(0.5)


@pytest.mark.parametrize("b", [-2, -1, 0, 1, 2])
def test_exact_sector_against_number_basis(b):
    k, g, curvature = 4, 0.1, -0.8
    w = bond_kernel(k, 16, g, curvature, 0)["phonon_ev"]
    target = sector_shift_ev(k, w, g, curvature, b)
    for n in (32, 64):
        a = np.diag(np.sqrt(np.arange(1, n)), 1)
        x = np.sqrt(w/(2*k))*(a+a.T)
        h = w*a.T@a-b*(g*x+curvature*(x@x)/2)
        assert np.linalg.eigvalsh(h)[0] == pytest.approx(target, abs=1e-10)


def test_second_order_coefficient_and_stability():
    k, g, curvature = 4, 1e-4, 1e-4
    r = bond_kernel(k, 16, g, curvature, 0)
    even = sum(sector_shift_ev(k, r["phonon_ev"], g, curvature, b) for b in (-2, 2))/8
    assert even == pytest.approx(-r["linear_ev"]-r["quadratic_ev"], rel=1e-8, abs=0)
    assert not bond_kernel(4, 16, 0, 2, 0)["stable_all_bond_sectors"]
    with pytest.raises(ValueError):
        sector_shift_ev(4, 1, 0, 2, 2)
    with pytest.raises(ValueError):
        bond_kernel(-1, 16, 0, 0, 0)
    with pytest.raises(ValueError):
        displacement_scan(1, [0]*5, [None]*5)


def test_archive_exchange_only():
    archive = Path(__file__).resolve().parents[1]/"data/bridge_response.json"
    assert json.loads(archive.read_text()) == report()
    a, b = report()["rows"]
    assert a["exchange_02_mev"] == pytest.approx(-7.68)
    assert b["two_phonon_fraction_at_imaginary_J"] == pytest.approx(0.03334, abs=1e-5)
    assert all(row["local_pair_transfer_mev"] is None for row in (a, b))


def test_dimer_ceiling_sign_competition_and_soft_limit():
    from wvdm_sc.bridge_response import quadratic_dimer_ceiling_ev, quadratic_dimer_margin_ev

    ceiling = quadratic_dimer_ceiling_ev(1)
    for x in np.linspace(-0.999, 0.999, 41):
        for t in (-1, -0.1, 0, 0.1, 1):
            margin = quadratic_dimer_margin_ev(2, 1, x, t)
            assert -1e-14 <= margin < ceiling
            # Independent enumeration including the b=0 two-electron states.
            def energy(b):
                return (np.sqrt(1-b*x/2)-1)/2-t*b
            exact = 2*min(energy(-1), energy(1))-min(energy(-2), 0, energy(2))
            assert margin == pytest.approx(exact)
    assert quadratic_dimer_margin_ev(2, 1, 1-1e-14, 1) == pytest.approx(ceiling)
    with pytest.raises(ValueError):
        quadratic_dimer_margin_ev(2, 1, 1, 0)
