"""SX, YR and DX. Independent matrix, spectral, density and twist checks."""
from copy import deepcopy
import json
import math

import numpy as np
import pytest

from scripts.check_two_electrons import ROOT, analyze, check_doped, check_screening
from scripts.doped import eight, pair_statistics
from scripts.environment_modes import compress
from scripts.lco_bridge import EV
from wvdm_sc.batch import assess, FILES
from wvdm_sc.cli import main
from wvdm_sc.evidence import REQUIRED
from wvdm_sc.exchange import POINTS, sector, square
from wvdm_sc.screened_exchange import virtual_exchange
from wvdm_sc.two_electrons import (axial, gaussian_moments, phase_minima,
                                    profile_witness, separated)


def archive():
    return json.loads((ROOT/"data/two_electrons.json").read_text())


def test_flip_and_centroid_against_two_spin_matrix():
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    singlet = np.array([0., 1., -1., 0.])/math.sqrt(2)
    for a, b in ((1., -2.), (1., 1.), (-2., .5)):
        row = axial(a, b)
        for diag, key in (((a, a, b), "parallel_axis_flip"), ((b, a, a), "perpendicular_axis_flip")):
            h = sum(c*np.kron(p, p) for c, p in zip(diag, (x, y, z), strict=True))
            assert h[2, 1] == pytest.approx(row[key])
            s = singlet@h@singlet
            assert row["isotropic_gap"] == pytest.approx((np.trace(h)-s)/3-s)
    assert separated(3.82)["matched_ev"]["isotropic_gap"] == 0
    with pytest.raises(ValueError):
        separated(.001)


def test_phase_relaxation_and_independent_fourier_integral(capsys):
    assert phase_minima(0., 1+2j)["parallel_minus_antiparallel"] == 0
    assert phase_minima(1., 1.)["parallel_minus_antiparallel"] == -2
    assert phase_minima(1., -1.)["parallel_minus_antiparallel"] == 2
    assert phase_minima(0., 0.)["parallel_minus_antiparallel"] == 0
    assert gaussian_moments(0)[3] == 3.5*gaussian_moments(0)[2]
    plus, minus = profile_witness()["branches"]
    assert plus["overlap_over_gaussian"] > 0 > minus["overlap_over_gaussian"]
    for row in (plus, minus):
        for check in row["independent_integrals"]:
            assert check["ratio"] == pytest.approx(row["overlap_over_gaussian"], abs=1e-9)
    assert main(["two-electrons", "--distance-a", "3.82"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["wvdm_two_body_flip_ev"] is result["wvdm_exchange_ev"] is result["material_tc_k"] is None


def test_single_bath_mode_against_poisson_series_and_order():
    t, cost, shift = .1, 4., 3.
    limits = []
    for omega in (1., 4., 16.):
        result = virtual_exchange(t, cost, [omega], [shift], 1.)
        lam = shift/omega
        expected = 4*t**2*sum(math.exp(-lam)*lam**k/math.factorial(k)/(cost-shift+k*omega)
                              for k in range(64))
        assert result["dynamic_second_order_ev"] == pytest.approx(expected, abs=1e-13)
        assert result["bare_second_order_ev"] < result["gap_lower_ev"] <= expected+1e-13
        assert expected < result["static_second_order_ev"]
        limits.append(expected)
    assert limits[0] < limits[1] < limits[2]
    for bad in ([4.], [-1.], [np.nan]):
        with pytest.raises(ValueError):
            virtual_exchange(t, cost, [1.], bad, 1.)
    with pytest.raises(ValueError):
        virtual_exchange(t, cost, [.5], [shift], 1.)


def test_reduced_bath_against_unprojected_small_matrix():
    rng = np.random.default_rng(71)
    b = rng.normal(size=(6, 10))
    gaps = np.arange(1., 11.)
    l = rng.normal(size=(6, 2))
    reduced = compress(b, gaps, l, [4, 10])
    for level in reduced:
        for z in ((0.,) if level["size"] < 10 else (0., .125, 2., 12.)):
            a = np.eye(6)+(b*(4*gaps/(gaps**2+z**2)))@b.T
            actual = np.diag(l.T@np.linalg.solve(a, l))
            w = np.array(level["omega_ev"])/EV
            reconstructed = np.diag(l.T@l)-np.asarray(level["strengths_ev"])@(1/(1+(z/w)**2))/EV
            np.testing.assert_allclose(actual, reconstructed, atol=1e-11, rtol=0)


def test_wick_and_large_gauge_identity():
    src, dst = sector(4, 4), sector(4, 2)
    initial = np.eye(len(src))[:, :1]
    weights = pair_statistics(4, 4, square(4), initial, np.eye(len(dst)))
    for row in weights.values():
        assert row["connected"] == pytest.approx(0., abs=1e-13)
        assert row["ground"] == pytest.approx(row["integrated"])
    theta = .32
    h = eight(4, theta).tocoo()
    assert abs(eight(4, theta)-eight(4, -theta).conj()).max() < 1e-12
    phases = np.array([1j**sum(POINTS[i % 8][0] for i in range(16) if b & (1 << i))
                       for b in sector(8, 4)])
    h.data *= phases[h.row]*phases[h.col].conj()
    assert abs(h.tocsr()-eight(4, theta+2*np.pi)).max() < 1e-12


def test_archive_and_missing_evidence():
    data = archive()
    replay = analyze(data["inputs"])
    assert data["sha256"] == replay["sha256"]
    assert all(FILES[k] == v for k, v in replay["sha256"].items())
    for old, new in zip(data["projected"][-1]["axes"], replay["projected"][-1]["axes"], strict=True):
        assert new["dynamic_second_order_ev"] == pytest.approx(old["dynamic_second_order_ev"], abs=1e-12)
        assert new["material_exchange_ev"] is None
    assert data["bulk_stiffness"] is data["material_tc_k"] is data["material_pair_binding_ev"] is None
    assert assess(data, "finite periodic probe") == dict(unmet_requirements=list(REQUIRED), material_tc_k=None)
    raw = data["inputs"]
    for change in (dict(gap_min_ev=-1.), dict(transitions_per_spin=0), dict(gradient=np.nan)):
        with pytest.raises(ValueError):
            check_screening(dict(raw["screen"], **change))
    corrupted = deepcopy(raw["screen"])
    corrupted["samples"][1]["matrix_ev"][0][0] -= 1.
    with pytest.raises(ValueError):
        check_screening(corrupted)
    with pytest.raises(ValueError):
        check_doped(raw["doped"][:-1])
