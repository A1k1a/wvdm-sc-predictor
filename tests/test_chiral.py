import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc import chiral as ch
from wvdm_sc.batch import theory_version
from wvdm_sc.cli import main


@pytest.mark.parametrize("circular", [True, False])
def test_reconstructed_electric_charge_and_flux(circular):
    _, _, f, j = ch.fields(4, 32, circular)
    for x in (f+j, f-j):
        assert np.linalg.eigvalsh(x).min() > -1e-13
    check = ch.probe(5, 48, circular)
    for key in ("continuity_error", "normalization_error", "direction_flip_norm"):
        assert check[key] < 1e-12
    assert check["commutator_on_first_ground"] == pytest.approx(1)
    for row in check["residues"]:
        s = row["direction"]
        assert row["current_over_c"] == pytest.approx(s)
        assert row["v_over_e2r2"] == pytest.approx([-s/4, 0, 0, 0], abs=1e-14)


@pytest.mark.parametrize("winding", [1, 2])
def test_area_and_rank_for_mixed_doublets(winding):
    theta, labels, f, _ = ch.fields(4, 32)
    a = np.array([1., 2., 2.])/3
    b = np.array([0., -1., 1.])/np.sqrt(2)
    path = (np.outer(np.cos(winding*theta), a)+np.outer(np.sin(winding*theta), b))/winding
    d = -np.einsum("ai,amn->imn", path, f)/len(theta)
    indices = np.array([n for _, _, n in labels])
    transition = d[:, indices == 0][:, :, indices == winding]
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    v = -np.cross(a, b)/(4*winding**2)
    # WF08. A/(pi R^2) from an independently differentiated curve.
    tangent = -np.outer(np.sin(winding*theta), a)+np.outer(np.cos(winding*theta), b)
    assert np.allclose(np.cross(path, tangent).mean(axis=0), -4*winding*v)
    rng = np.random.default_rng(11)
    for _ in range(10):
        u, _ = np.linalg.qr(rng.normal(size=(4, 2))+1j*rng.normal(size=(4, 2)))
        x = u.conj().T@transition
        g = np.einsum("iam,jbm->ijab", x, x.conj())
        skew = (g-g.swapaxes(0, 1))/(2j)
        tensor = np.einsum("iab,kba->ik", skew[[1, 2, 0], [2, 0, 1]], pauli)/2
        s = u.conj().T@np.diag([1, 1, -1, -1])@u
        assert np.allclose(tensor, np.outer(v, np.trace(s@pauli, axis1=1, axis2=2)/2))
        assert np.linalg.matrix_rank(tensor, tol=1e-13) == 1


def test_two_directional_energies():
    r = 3.82
    run = ch.retarded(r, 1e-12)
    a = ch.RADIUS*c.e/2
    k = 1/(4*np.pi*c.epsilon_0*(r*c.angstrom)**3)
    gap = c.hbar*c.c/ch.RADIUS
    for direction, t in (("axial", np.eye(2)), ("in_plane", np.diag([-2, 1]))):
        x = a*np.array([1, -1j])
        energies = [-abs(x@t@y*k)**2/(2*gap*c.e) for y in (x, x.conj())]
        j = run["static_"+direction+"_ev"]
        assert j == pytest.approx((energies[0]-energies[1])/2, abs=0, rel=1e-12)
        value = run["retarded_"+direction+"_ev"]
        assert j*value > 0 and abs(value) < run["arbitrary_shape_abs_bound_ev"]
    assert run["retarded_in_plane_ev"] == pytest.approx(-8.15896e-29, abs=0, rel=1e-5)


def fock(t, u, v, j):
    # Independent ordered occupations, site-major, + before -.
    states = list(combinations(range(4), 2))
    h = np.zeros((6, 6))
    for k, state in enumerate(states):
        x, y = state
        h[k, k] = u if x//2 == y//2 else v+j*(-1)**(x+y)
        for index, old in enumerate(state):
            rest = list(state)
            rest.pop(index)
            new = old ^ 2
            if new not in rest:
                sign = (-1)**(index+int(rest[0] < new))
                target = tuple(sorted(rest+[new]))
                h[states.index(target), k] -= t*sign
    return np.linalg.eigvalsh(h)


@pytest.mark.parametrize("t", [0., -.1, .5, 1.])
@pytest.mark.parametrize("j", [-5., -.5, 0., .5])
def test_mobile_two_particle_spectrum(t, j):
    r = ch.mobile(t, 3., 1., j)
    energies = [r["singlet"]]+r["other_singlets"]+r["triplets"]
    assert sorted(energies) == pytest.approx(fock(t, 3., 1., j), abs=1e-13)
    assert r["unique_singlet"] == bool(t != 0 and (j >= 0 or 2*t*t > -j*(2-j)))


def test_inputs_and_archive(capsys):
    with pytest.raises(ValueError):
        ch.fields(3, 6)
    with pytest.raises(ValueError):
        ch.mobile(1, 1, 1, 0)
    assert main(["chiral-response", "--distance-a", "0.003"]) == 2
    assert main(["chiral-response", "--distance-a", "3.82"]) == 0
    row = json.loads(capsys.readouterr().out)
    saved = json.loads(Path("evaluation/chiral_response.json").read_text())
    assert row["theory_version"] == theory_version() == saved["theory_version"]
    for r in (row, saved):
        assert r["wvdm_spin_exchange_ev"] is r["spin_assignment"] is r["material_tc_k"] is None
        assert r["current_moment_in_bohr"] == pytest.approx(.5)
        assert r["mobile_control"]["conventional_gap_ev"] == pytest.approx(.2259963)
        assert 0 < r["mobile_control"]["splitting_change_bound_ev"] < 4e-28
