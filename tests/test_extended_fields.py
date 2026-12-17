"""WX01–11. Separate the Gauss source, the energy current and a trial label."""
import json
from math import pi, sqrt

import numpy as np
import pytest
from scipy import constants as c

from evaluation.compare_sheets import ROOT
from wvdm_sc import extended_fields as ef
from wvdm_sc.batch import theory_version
from wvdm_sc.cli import main


@pytest.mark.parametrize("ratio", [.006, .4, .91])
def test_average_source_and_energy_on_two_grids(ratio):
    for transverse in (False, True):
        for m in (8, 32):
            row = ef.envelope(ratio, m, transverse)
            assert row["max_abs_charge_mean"] < 1e-14
            assert row["max_field_residual"] < 1e-14
            assert row["mean_energy"] == pytest.approx(1)
            expected = 1-(ratio/2)**2
            assert row["energy_contrast"] == pytest.approx(expected if transverse else sqrt(expected))
            if transverse:
                assert max(row["peak_abs_charge"], row["peak_abs_pivot"]) < 1e-14
            else:
                assert min(row["peak_abs_charge"], row["peak_abs_pivot"]) > 1
    # Independent real longitudinal solution, direct time integration.
    t = 2*pi*np.arange(23)/23
    directions = np.array([[0, s*ratio/2, sqrt(expected)] for s in (1, -1)])
    for phi in (0, pi/3, pi):
        phase = t[:, None]+[0, phi]
        p = np.cos(phase).sum(axis=1)
        field = np.cos(phase)@directions
        div = -np.sin(phase)@(directions**2).sum(axis=1)
        assert np.max(abs(div+np.sin(phase).sum(axis=1))) < 2e-15
        assert abs(div.mean()) < 1e-15
        assert np.mean((p*p+(field**2).sum(axis=1))/2) == pytest.approx(1+expected*np.cos(phi))


@pytest.mark.parametrize("angle", [.00635, .75, 1.46])
def test_current_conservation_reversal_and_exchange(angle):
    n = np.array([np.sin(angle), 0., np.cos(angle)])
    m = np.array([0., np.sin(angle), np.cos(angle)])
    q = n-m
    u, v = ef.plus(n), ef.plus(m)
    tr = ef.vertices(v, u)
    assert abs(q@tr[1:]) < 1e-15
    assert abs(tr[0])**2 == pytest.approx(1-q@q/4)
    assert np.vdot(tr, tr) == pytest.approx(2)
    assert ef.contraction(tr, ef.vertices(u, v))/(q@q) == pytest.approx(-.5, abs=3e-11)
    assert np.allclose(ef.reverse(ef.reverse(v)), -v)
    # Opposite waves carried by orthogonal columns cancel the entire local flux.
    for phase in (0., .23, 1.23):
        left = (u+np.exp(1j*phase)*v)/sqrt(2)
        both = sqrt(2)*np.column_stack((left, ef.reverse(left)))
        z = ef.unpack(both)
        p, f = z[0], z[1:]
        assert np.linalg.norm(np.cross(f.real, f.imag)+p.real*f.real+p.imag*f.imag) < 1e-14
        assert np.vdot(z, z)/2 == pytest.approx(np.vdot(left, left))


def test_two_orbital_permutations_and_angular_aliasing():
    r = .06
    for n in (4, 8, 12, 16):
        d, x = ef.pair_matrices(r, n)
        angle = 2*pi*np.arange(n)/n
        delta = np.sin((angle[:, None]-angle)/2)**2
        off = ~np.eye(n, dtype=bool)
        assert np.allclose(d[off], .5/delta[off])
        assert np.allclose(x, -.5*r*r/(1-r*r*delta))
        for pair in (d+x, d-x):
            assert np.allclose(pair, pair.conj().T)
            val, vec = np.linalg.eigh(pair)
            assert np.allclose(vec[1:, 0], -vec[:-1, 0])
            assert val[0] < val[1]
        check = ef.harmonics(r, n)
        assert check["analytic_ordering_certified"]
        assert check["symmetric_minimum"] == check["antisymmetric_minimum"] == n//2
    assert not ef.harmonics(.9, 8)["analytic_ordering_certified"]


def test_units_snapshot_and_no_physical_charge_assignment(capsys):
    data = json.loads((ROOT/"extended_fields.json").read_text())
    assert data["theory_version"] == theory_version()
    assert main(["extended-fields", "--period-a", "3.82"]) == 0
    row = json.loads(capsys.readouterr().out)
    for key in ("charge_from_field_c", "physical_spin_exchange_ev", "material_tc_k"):
        assert data[key] is row[key] is None
    factor = -c.e/(2*c.epsilon_0)*(c.hbar/(c.m_e*c.c))**2*1e30
    assert row["static_exchange_times_volume_ev_a3"] == pytest.approx(factor)
    assert data["label_triplet_minus_singlet_times_volume_ev_a3"] == pytest.approx(-2*factor)
    assert row["remaining_energy_fraction"]*data["simultaneous_dilation"] == pytest.approx(1)
    for invalid in ("0", "nan", ".001"):
        assert main(["extended-fields", "--period-a", invalid]) == 2
    with pytest.raises(ValueError):
        ef.envelope(.1, 4)
    with pytest.raises(ValueError):
        ef.pair_matrices(.4, 5)


def test_axial_audit_and_momentum_dependent_bases():
    from evaluation.axial_audit import audit, cone, edges
    data = json.loads((ROOT/"extended_fields.json").read_text())
    check = audit(data)
    saved = json.loads((ROOT/"axial_audit.json").read_text())
    assert saved["theory_version"] == theory_version()
    assert max(g["error"] for g in check["field_checks"]) < 1e-14
    assert check["max_axial_vertex_lower_bound"] == pytest.approx(saved["max_axial_vertex_lower_bound"])
    assert 0 < check["max_axial_vertex_lower_bound"] < check["fixed_max_axial_vertex"]
    assert check["last_edge_if_two_cancel"] > check["fixed_max_axial_vertex"]
    with pytest.raises(ValueError):
        audit(dict(data, period_a=1))
    rng = np.random.default_rng(1)
    for ratio in (.006, .4, 1.):
        v = cone(ratio)
        g = np.array([ef.vertices(p, k)[3] for p, k in edges(v)])
        for p, k in edges(v):
            a = ef.vertices(p, k)
            b = ef.vertices(ef.PAULI[0]@p.conj(), ef.PAULI[0]@k.conj())
            assert np.allclose(b, [1, 1, 1, -1]*a.conj())
        bound = min(abs(g))*abs(1-np.prod(g/g.conj()))/6
        for _ in range(8):
            mats = [np.linalg.qr(m)[0] for m in
                    rng.normal(size=(3, 2, 2))+1j*rng.normal(size=(3, 2, 2))]
            residuals = [np.linalg.norm(t*np.eye(2)-t.conj()*p.conj().T@k, 2)/2
                         for t, (p, k) in zip(g, edges(mats), strict=True)]
            assert max(residuals) >= bound > 0
