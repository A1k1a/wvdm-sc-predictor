"""WE18–20. Realize the ambiguity using commuting dipoles in position space."""
from fractions import Fraction

import numpy as np
import pytest

from wvdm_sc.virtual_exchange import ambiguity

SPIN = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def label_hamiltonian(p, gaps):
    w = np.eye(3)[0]-np.sqrt(p)
    rotation = np.eye(3)
    if w@w:
        rotation -= 2*np.outer(w, w)/(w@w)
    np.testing.assert_allclose(rotation[0]**2, p, atol=1e-14)
    return (rotation*gaps)@rotation.T


def shell(gaps, v):
    # Order is position, spin, internal label. Only degree <=2 is integrated.
    axes = np.vstack((np.eye(3), -np.eye(3)))
    ground = np.kron(np.ones((6, 1))/np.sqrt(6), np.kron(np.eye(2), np.eye(3)[:, :1]))
    d = [np.kron(np.diag(np.sqrt(18)*x), np.eye(6)) for x in axes.T]
    linear = np.kron(axes/np.sqrt(2), np.eye(6))
    pi = np.block([[x@y for y in SPIN] for x in SPIN])/3
    hp = label_hamiltonian((2+2*v)/6, gaps)
    hq = label_hamiltonian((2-v)/6, gaps)
    block = np.kron(pi, hp)+np.kron(np.eye(6)-pi, hq)
    h = linear@block@linear.T + (gaps[-1]+1)*(np.eye(36)-linear@linear.T-ground@ground.T)
    np.testing.assert_allclose(h@ground, 0, atol=1e-13)
    np.testing.assert_allclose(h, h.conj().T, atol=1e-13)
    return h, ground, d


def spin_flip(gaps, v):
    h, g, d = shell(gaps, v)
    # e = hbar = 1. Check all three moment operators without a spectral sum.
    velocity = [1j*(h@x-x@h) for x in d]
    for k in range(3):
        i, j = (k+1) % 3, (k+2) % 3
        cross = d[i]@velocity[j]-d[j]@velocity[i]
        moment = -(cross+cross.conj().T)/4
        np.testing.assert_allclose(g.T@moment@g, -SPIN[k], atol=1e-12)
    e, q = np.linalg.eigh(h)
    np.testing.assert_allclose(e[:2], 0, atol=1e-12)
    e, q = e[2:], q[:, 2:]
    assert min(e) > .5
    amplitudes = np.array([q.conj().T@x@g for x in d])
    # Trace over spin for the entire spectral measure of the dipole tensor.
    for gap in gaps:
        rows = amplitudes[:, np.isclose(e, gap)].reshape(3, -1)
        np.testing.assert_allclose(rows.conj()@rows.T/2, 2*np.eye(3), atol=1e-12)
    np.testing.assert_allclose(amplitudes[:, e > gaps[-1]+.5], 0, atol=1e-12)
    # Full second-order operator on product ground states, no cofactor formula.
    a = sum(t*np.kron(x, x) for t, x in zip((1., 1., -2.), amplitudes))
    cost = (e[:, None]+e).reshape(-1, 1)
    correction = -a.conj().T@(a/cost)
    return correction[1, 2]


@pytest.mark.parametrize("b", [2, 3, 7])
def test_same_scalar_measure_and_moment_different_spin_transfer(b):
    gaps = np.array([1., b, 2*b-1])
    flips = [spin_flip(gaps, np.array(row)/(b-1)) for row in [(1, -1, 0), (0, 1, -1)]]
    report = ambiguity(b)
    expected = Fraction((2*b-1)*(3*b-1), b+1)
    assert Fraction(report["second_order_spin_ratio"]) == expected
    assert flips[0]/flips[1] == pytest.approx(float(expected), rel=1e-10)
    for x, flip in zip(report["x_in_d0_fourth_per_E0"], flips):
        assert flip == pytest.approx(-8*float(Fraction(x)), abs=1e-12)
    if b == 2:
        assert report["x_in_d0_fourth_per_E0"] == ["1/12", "1/60"]
    with pytest.raises(ValueError):
        ambiguity(1)
