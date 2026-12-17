"""Independent WE01–17 checks in explicit transition spaces."""
import json
import math

import numpy as np
import pytest
from scipy.integrate import quad

from wvdm_sc.cli import main
from wvdm_sc.virtual_exchange import bridge_bounds, even_block, moment

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def transitions(u, v):
    # Build Q d_i P from a positive transition Gram, without any cofactor.
    gram = np.block([[u*np.eye(2) if i == j else v*x@y for j, y in enumerate(PAULI)]
                     for i, x in enumerate(PAULI)])
    d, w = np.linalg.eigh(gram)
    np.testing.assert_allclose(d, sorted([u-v]*4+[u+2*v]*2), atol=1e-14)
    pos = d > 1e-12
    root = np.sqrt(d[pos, None])*w[:, pos].conj().T
    return np.stack(np.split(root, 3, axis=1))


@pytest.mark.parametrize("axes", [[1, 1, -2], [1, 1, 1], [-1, -2, -3], [0, 0, 2], [-2, 1, -3]])
@pytest.mark.parametrize("scale,gap", [(.01, 1.), (1., 1.), (5., 1.), (1., 1e-9)])
def test_full_even_hamiltonian(axes, scale, gap):
    axes = scale*np.array(axes)
    gaps, weights, odd = [gap, 3*gap], [2, 1], [-1, 1]
    levels = [transitions(u, v) for u, v in zip(weights, odd)]
    couplings, diag = [], []
    for i, a in enumerate(levels):
        for j, b in enumerate(levels):
            couplings.append(sum(t*np.kron(x, y) for t, x, y in zip(axes, a, b)))
            diag.extend([gaps[i]+gaps[j]]*len(couplings[-1]))
    v = np.vstack(couplings)
    direct = np.block([[np.zeros((4, 4)), v.conj().T], [v, np.diag(diag)]])
    exact = even_block(gaps, weights, odd, axes)
    expected = [exact["singlet"], *exact["triplets"]]
    np.testing.assert_allclose(np.linalg.eigvalsh(direct)[:4], sorted(expected), atol=2e-13)
    singlet = np.array([0, 1, -1, 0])/np.sqrt(2.)
    # Check which roots are the singlet and each Cartesian triplet.
    for e, vector in zip(expected, [singlet]+[np.kron(x, np.eye(2))@singlet for x in PAULI]):
        state = np.r_[vector, -(v@vector)/(np.asarray(diag)-e)]
        assert np.linalg.norm(direct@state-e*state) < 1e-10
    # As the gaps close, distinct ordered roots can round to the same float.
    if gap == 1.:
        definite = np.all(axes > 0) or np.all(axes < 0)
        assert (min(expected[1:]) > expected[0]) == bool(definite)
    if gap == 1. and sum(axes) == 0:
        assert max(expected[1:]) < expected[0]


def test_single_gap_cancellation_and_excluded_grams():
    result = even_block([2, 2], [2, 1], [-1, 1], [1, 1, -2])
    assert result["triplets"] == pytest.approx([result["singlet"]]*3)
    for v in (-.51, 1.01):
        with pytest.raises(ValueError):
            even_block([1], [1], [v], [1, 2, 3])
    with pytest.raises(ValueError):
        bridge_bounds(.001, 32)


def test_retardation_identity_and_bound():
    for tol in (1e-8, 1e-12):
        def integral(f):
            return quad(f, 0., np.inf, epsabs=tol, epsrel=tol)[0]
        np.testing.assert_allclose(integral(lambda x: math.exp(-2*x)*x*x*(1+x+x*x)**2),
                                   float(moment([1, 2, 3, 2, 1], 2)), rtol=tol)
        # Static limit of the dynamic spin term is twice the Laplace integral.
        i = integral(lambda z: (2*z*(1/(1+z*z)-1/(9+z*z)))**2/math.pi)
        assert i == pytest.approx(2*(1/2-2/4+1/6), rel=tol)
        for w in (31, 32, 33):
            row = bridge_bounds(3.82, w)
            a, d = row["eta_static"], row["x2_eta_bound"]
            assert 15 < a < 19 and d < 7e-8
            def kernel(x):
                eta = a/(1+a*x*x/d)
                t = 1+x+x*x-eta*(1+x/2+x*x/4)**2
                l = -2*(1+x)-eta*(2+x)**2
                f = 1/((1+(x/980)**2)*(1+(x/1960)**2))
                return math.exp(-2*x)*x*x*f*f*t*l
            assert integral(kernel) < row["transverse_integral_upper"] < 0
            assert row["vacuum_spin_span_upper_ev"] < row["bridge_spin_span_upper_ev"] < 1.61e-26


def test_exchange_report_keeps_observables_unavailable(capsys):
    assert main(["virtual-exchange", "--distance-a", "3.82"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["orbital_only"]["minimum_weight_ratio"] > 2.
    assert out["wvdm_exchange_ev"] is out["material_tc_k"] is None
    assert len(out["theory_version"]) == 64


def test_static_bound_without_a_gap_floor():
    from wvdm_sc.virtual_exchange import static_bounds
    from wvdm_sc.pairing_checks import COULOMB
    from scipy import constants as c
    result = static_bounds(3.82)
    r = 3.82*c.angstrom
    radius = result["assumed_radius_a"]*c.angstrom
    required = result["necessary_support_for_dimer_a"]*c.angstrom
    assert result["full_coulomb_span_upper_ev"] == pytest.approx(3.87277355e-6)
    assert 4*COULOMB*required**2/(r-2*required)**3/c.e == pytest.approx(
        result["conventional_dimer_ev"])
    # Include noncollinear positions. Each one-body potential stays in H0.
    positions = radius*np.vstack([np.eye(3), -np.eye(3), np.zeros(3)])
    def cost(z):
        return COULOMB/np.linalg.norm(np.array([r,0.,0.])+z)/c.e
    for x in positions:
        for y in positions:
            connected = cost(y-x)-cost(-x)-cost(y)+cost(0.)
            assert 2*abs(connected) < result["full_coulomb_span_upper_ev"]
    for gap in (1e-9, 1., 1e6):
        row = even_block([gap, 3*gap], [2, 1], [-1, 1], [1, 1, -2])
        levels = [row["singlet"], *row["triplets"]]
        assert -math.sqrt(6)*3 <= min(levels) <= max(levels) <= 0.
