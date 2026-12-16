"""SL01–13. Independent real-space checks of both sides of the comparison."""
from collections import defaultdict
from fractions import Fraction as F
import json
import math

import numpy as np
import pytest

from wvdm_sc.cli import main
from wvdm_sc.retarded_pair import finite_pair
from wvdm_sc.slow_pair import BOND_TERMS, TERMS, slow_pair


def lattice(n):
    points = np.indices((n, n)).reshape(2, -1).T
    distance = np.abs(points[:, None, :]-points[None, :, :])
    diff = np.minimum(distance, n-distance)
    return diff.sum(axis=2), diff[:, :, 0]-diff[:, :, 1]


def test_local_inequality_for_complex_wavefunctions():
    rng = np.random.default_rng(332)
    for n in (6, 8):
        distance, signs = lattice(n)
        adjacency = distance == 1
        for vector in (np.eye(n*n)[0], np.ones(n*n),
                       rng.normal(size=n*n)+1j*rng.normal(size=n*n)):
            p = abs(vector)**2
            s = (vector.conj()*(adjacency@vector)).real
            d = (vector.conj()*((adjacency*signs)@vector)).real
            mass = (distance <= 2)@p
            assert sum(mass) == pytest.approx(13*sum(p))
            nz = mass > 0
            assert sum((s[nz]**2+d[nz]**2)/mass[nz]) <= 2*sum(p)
            assert sum(s[nz]**2/mass[nz]) >= sum(s)**2/sum(mass)-1e-12


@pytest.mark.parametrize("n", [6, 8])
@pytest.mark.parametrize("lattice_type", ["star", "bond"])
def test_full_spin_and_oscillator_matrix_elements(n, lattice_type):
    # SL13. Use integer amplitudes for both electron coordinates. Each
    # normalized singlet matrix is B/8. stars contain twice the hopping.
    distance, signs = lattice(n)
    adj = (distance == 1).astype(int)
    signed = adj*signs
    stars = np.zeros((n*n, n*n, n*n), dtype=int)
    ids = np.arange(n*n)
    stars[ids, ids] = signed
    stars += stars.swapaxes(1, 2).copy()

    terms = TERMS
    if lattice_type == "bond":
        first, second = np.where(np.triu(adj))
        stars = np.zeros((len(first), n*n, n*n), dtype=int)
        index = np.arange(len(first))
        stars[index, first, second] = stars[index, second, first] = 2
        terms = BOND_TERMS

    def components(center, sign):
        b = sign*signed[center].copy()
        b[center] = 2
        pair = np.outer(b, b)
        # Compute twice every coherent displacement from the two-body action.
        twice_h = 2*np.einsum("i,pij,j->p", b, stars, b)//8
        return pair, twice_h

    def matrix_element(left, right, op):
        return int(np.sum(left*(op@right+right@op)))

    table = defaultdict(lambda: [F(0)]*5)
    for a in (-1, 1):
        left, x = components(0, a)
        for center in ids:
            for b in (-1, 1):
                right, y = components(center, b)
                exponent = F(int(np.sum((x-y)**2)), 8)
                electronic = left*right
                norm = int(electronic.sum())
                hop = -matrix_element(left, right, adj)
                onsite = int(np.trace(electronic))
                neighbor = int(np.sum(electronic*adj))
                field = np.einsum("i,ijk->jk", x+y, stars)
                lam = F(norm*int(x@y)-matrix_element(left, right, field), 4)
                for j, value in enumerate((norm, hop, onsite, neighbor, lam)):
                    table[exponent][j] += F(a*b, 128)*value
    assert {k: v for k, v in table.items() if any(v)} == {
        c: [norm, 0, u, v, lam] for c, norm, u, v, lam in terms}


def test_trial_intervals_and_conditional_outcome(capsys):
    for w in (1/128, 1/32, 1., 20., 1000.):
        row = slow_pair(1., 4., w, 1., .125, lattice="star")
        values = [(math.exp(-c*4/w), norm, u+v/8+4*g) for c, norm, u, v, g in TERMS]
        value = math.fsum(e*h for e, _, h in values)/math.fsum(e*m for e, m, _ in values)
        assert row["trial_interval"][0] <= value <= row["trial_interval"][1]
    for scale in (.25, 1., 32.):
        args = (scale, 4*scale, scale/32, scale, scale/8)
        assert finite_pair(*args)["status"] == "unresolved"
        row = slow_pair(*args, lattice="star")
        assert row["status"] == "below_two_separated_carriers"
        assert row["guaranteed_energy_gain_lower"]/scale == pytest.approx(1.59375)
        assert row["trial_interval"][1] < row["separated_lower"]
        assert row["separated_lower"] > row["separated_square_lower"]
    assert slow_pair(1, 4, 1/32, 100, .125, lattice="star")["guaranteed_energy_gain_lower"] is None
    assert slow_pair(1, 1, 1/32, 0, 0, lattice="star")["status"] == "unresolved"
    for bad in (0., -1., math.inf, True, math.nan):
        with pytest.raises(ValueError):
            slow_pair(1, 1, bad, 1, 0, lattice="star")
    assert main(["slow-pair", "--lattice", "star", "--t", "1", "--coupling", "4", "--phonon", ".03125",
                 "--onsite", "1", "--neighbor", ".125"]) == 0
    answer = json.loads(capsys.readouterr().out)
    assert answer["material_tc_k"] is answer["material_pair_binding_ev"] is None


def test_bond_accounting_and_bounds():
    distance, _ = lattice(6)
    first, second = np.where(np.triu(distance == 1))
    x = np.random.default_rng(21).normal(size=36)
    p = x*x
    neighbors = (distance == 1)@p
    rho = neighbors[first]+neighbors[second]
    assert sum(rho) == pytest.approx(16*sum(p))
    assert sum(4*p[first]*p[second]/rho) <= sum(p)
    assert slow_pair(1, 4, 1/32, 1, 1/8, lattice="bond")["status"] == "unresolved"
    both = [slow_pair(1, 8, 1/32, 1, 1/8, lattice=k) for k in ("star", "bond")]
    assert all(r["status"] == "below_two_separated_carriers" for r in both)
    assert both[1]["guaranteed_energy_gain_lower"] == pytest.approx(7.125)
    with pytest.raises(ValueError):
        slow_pair(1, 4, 1/32, 1, 1/8, lattice="unknown")
