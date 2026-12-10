import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c

from scripts.check_pairing_channels import run
from wvdm_sc.pairing_checks import (
    COULOMB, RADIUS, bridge_geometry, charge_window, harmonic_cross,
    phonon_response, ring_ground, vacuum_channel,
)


def test_pivot_bound_and_phonon_limits():
    assert charge_window(RADIUS)["max_cycles"] == pytest.approx(1.07566451)
    assert charge_window(4*RADIUS)["max_cycles"] == pytest.approx(8*charge_window(RADIUS)["max_cycles"])
    high = phonon_response(568)
    assert high["signed_real_drive_ratio"] == pytest.approx(-1.89928e-14, rel=1e-5, abs=0)
    assert high["imaginary_axis_ratio"] > 0
    with pytest.raises(ValueError):
        phonon_response(-1)


def test_retardation_limits():
    x, y = (vacuum_channel(d) for d in (3.82, 7.64))
    assert x["integral"] == pytest.approx(23/4, rel=1e-5)
    assert x["max_dispersion_magnitude_ev"]/y["max_dispersion_magnitude_ev"] == pytest.approx(128, rel=1e-5)
    assert max(abs(r["exchange_over_decay"]) for r in x["resonant_axes"].values()) < .001
    assert min(r["slow_decay_over_single"] for r in x["resonant_axes"].values()) > .999


def test_relaxation_sign_and_threshold():
    k = np.array([[3., 1.], [1., 2.]])
    f, g = np.array([1., 2.]), np.array([-1., 2.])
    def relaxed(v):
        return -.5*v@np.linalg.solve(k, v)
    assert harmonic_cross(f, g, k) == pytest.approx(relaxed(f+g)-relaxed(f)-relaxed(g))
    assert harmonic_cross(f, -f, k) > 0
    assert harmonic_cross(f, f, k) < 0
    assert not bridge_geometry(4, 0)["attractive_possible_for_positive_stiffness"]
    threshold = bridge_geometry(4, .25)["attraction_requires_k_parallel_over_k_perp_above"]
    assert harmonic_cross([2, .25], [-2, .25], np.diag([threshold, 1])) == pytest.approx(0)
    with pytest.raises(ValueError):
        harmonic_cross(f, g, np.diag([1, 0]))


def full_ring(n, a, flux, sign):
    # Independent ordered-coordinate Hamiltonian with a complex phase on each hop.
    # Project onto symmetric (+) or antisymmetric (-) spatial states explicitly.
    basis = [(i, j) for i in range(n) for j in range(n) if i != j]
    index = {p: i for i, p in enumerate(basis)}
    h = np.zeros((len(basis),)*2, complex)
    vectors = []
    t = c.hbar**2/(2*c.m_e*a*a*c.e)
    for col, (i, j) in enumerate(basis):
        chord = a*math.sin(math.pi*abs(i-j)/n)/math.sin(math.pi/n)
        h[col, col] = 4*t+COULOMB/(chord*c.e)
        for step in (-1, 1):
            for p in [((i+step)%n, j), (i, (j+step)%n)]:
                if p in index:
                    h[index[p], col] = -t*np.exp(2j*np.pi*step*flux/n)
        if i < j:
            v = np.zeros(len(basis))
            v[col], v[index[j, i]] = 1, sign
            vectors.append(v/np.sqrt(2))
    v = np.array(vectors)
    return np.linalg.eigvalsh(v@h@v.T)[0]


@pytest.mark.parametrize("n", [5, 6, 9, 10])
@pytest.mark.parametrize("flux", [0., .173, .25, .5, .91])
def test_against_full_spin_resolved_ring(n, flux):
    r = ring_ground(n, 3.82, flux)
    for key, sign in [("singlet_ev", 1), ("triplet_ev", -1)]:
        assert r[key] == pytest.approx(full_ring(n, 3.82*c.angstrom, flux, sign), abs=1e-11)
    assert r["ground_ev"] > 0


def test_archived_half_period_and_missing_outputs():
    saved = json.loads((Path(__file__).resolve().parents[1]/"data/pairing_channels.json").read_text())
    fresh = run()
    for key in ("material_pair_binding_ev", "material_pair_stiffness_ev", "material_tc_k"):
        assert saved[key] is fresh[key] is None
    for a, b in zip(saved["repulsive_rings"], fresh["repulsive_rings"], strict=True):
        for key in ("ground_ev", "singlet_ev", "triplet_ev"):
            np.testing.assert_allclose([r[key] for r in a["curve"]], [r[key] for r in b["curve"]])
        rows = a["curve"]
        assert rows[0]["singlet_ev"] < rows[16]["singlet_ev"]
        for first, shifted in zip(rows[:17], rows[16:], strict=True):
            assert first["ground_ev"] == pytest.approx(shifted["ground_ev"], abs=1e-12)
            assert first["singlet_ev"] == pytest.approx(shifted["triplet_ev"], abs=1e-12)


@pytest.mark.parametrize("n", [5, 6, 8])
def test_induced_bond_operator_has_pair_transfer_and_binding(n):
    from wvdm_sc.pairing_checks import bond_ring

    for flux in (0., .17, .25, .5, .87):
        r = bond_ring(n, flux)
        exact = min(-4-4*math.cos(2*math.pi*(m+2*flux)/n) for m in range(n))
        assert r["single"] == pytest.approx(-2)
        assert r["distinct_site_min"] == pytest.approx(-6)
        assert r["ground"] == pytest.approx(exact)
        assert r["binding_vs_two_singles"] == pytest.approx(-4-exact)
        assert complex(*r["pair_transfer"]) == pytest.approx(-2*np.exp(-4j*np.pi*flux/n))


def test_exact_chain_threshold_and_energy():
    from scipy.linalg import eigh_tridiagonal
    from wvdm_sc.pairing_checks import chain_binding_ev

    # Energies here are algebraic test vectors, never material inputs.
    assert chain_binding_ev(1., 0., 0., 0.) == 0
    assert chain_binding_ev(1., 1., 4., 2.) == 0
    assert chain_binding_ev(1., 1., 5., 3.) == 0
    assert chain_binding_ev(0., 1., 3., 0.) == 2
    # Independent long-chain truncation in the reflection-even sector.
    for t, lam, u, v in [(1., 1., 1., 1.), (1., 2., 8., 0.), (.5, 1., 0., 4.)]:
        diag = np.zeros(512)
        diag[:2] = [u-4*lam, v-2*lam]
        off = np.full(511, -2*t)
        off[0] *= np.sqrt(2)
        ground = eigh_tridiagonal(diag, off, eigvals_only=True, select="i", select_range=(0, 0))[0]
        assert chain_binding_ev(t, lam, u, v) == pytest.approx(-4*t-ground, abs=1e-11)
