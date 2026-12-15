import json
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.cli import main
from wvdm_sc.collective import (BOHR, MASS, MATCHED, MODES, bridge, edge_kernel,
                                mode_coefficients, projections, screened_cross, sources)
from wvdm_sc.star_pair import critical_ratio, root, threshold


def test_moment_and_independent_pauli_contraction():
    assert MATCHED/BOHR == pytest.approx(1+c.alpha/(2*np.pi))
    singlet = np.array([0., 1., -1., 0.])/np.sqrt(2)
    pauli = [np.array([[0., 1.], [1., 0.]]), np.array([[0., -1j], [1j, 0.]]), np.diag([1., -1.])]
    n = np.array([-2., 1., 3.])/np.sqrt(14)
    tensor = np.eye(3)-3*np.outer(n, n)
    np.testing.assert_allclose(np.linalg.eigvalsh(tensor), [-2., 1., 1.])
    interaction = sum(tensor[i, j]*np.kron(x, y)
                      for i, x in enumerate(pauli) for j, y in enumerate(pauli))
    np.testing.assert_allclose(interaction@singlet, 0., atol=1e-15)


@pytest.mark.parametrize("z", [0., 1e-9, .04, .3])
def test_mixed_modes_against_static_and_dynamic_inverses(z):
    # Synthetic stable, coupled springs. Cross terms only, independent SI calculation.
    f, p = sources(3.82, 3.89, .26864, MATCHED)
    k = np.diag([3., 4., 2., 1.])+np.ones((4, 4))
    nu = z*c.e/c.hbar
    inverse = np.linalg.inv(k*c.e/c.angstrom**2+MASS*nu**2*np.eye(4))
    result = screened_cross(f[:2], p[:2], k, z)
    assert result["density_ev"] == pytest.approx(-f[0]@inverse@f[1]/c.e)
    assert result["spin_singlet_ev"] == pytest.approx(
        -nu**2*np.trace(p[0].T@inverse@p[1])/c.e, rel=1e-12, abs=0.)
    lo, hi = bridge(3.82, 3.89, .26864, MATCHED)["x"]["spin_singlet_enclosure_ev"]
    assert lo <= result["spin_singlet_ev"] <= hi
    # KV23. Momentum exchange cancels the instantaneous term at zero transfer.
    if z == 0:
        assert result["spin_singlet_ev"] == 0.
    if z == .04:
        identity = np.eye(4)
        combined = identity-(k*c.e/c.angstrom**2)@inverse
        assert -np.trace(p[0].T@combined@p[1])/(MASS*c.e) == pytest.approx(
            result["spin_singlet_ev"], rel=1e-12, abs=0.)


def test_mirror_limit_charge_and_moment_reversal():
    f, b = sources(3.82, 3.82, 0., MATCHED)
    assert not f.any()
    assert screened_cross(f[:2], b[:2], np.eye(4), 0.)["density_ev"] == 0.
    up, p = sources(3.82, 3.89, .26864, MATCHED)
    down, q = sources(3.82, 3.89, -.26864, BOHR)
    np.testing.assert_array_equal(up, -down)
    np.testing.assert_allclose(p, q*(MATCHED/BOHR), atol=0.)
    electric, magnetic = mode_coefficients(up[:2], p[:2], MODES)
    assert min(electric) < 0 < max(electric)
    assert np.all(magnetic > 0)
    distorted = bridge(3.82, 3.89, .26864, MATCHED)
    assert distorted["y"]["vertical_modes"]["uniform"]["spin_prefactor_ev"] < 0
    assert distorted["x"]["min_peak_displacement_to_cancel_bare_a"] > 1.6


@pytest.mark.parametrize("k", [np.diag([0., 1., 1., 1.]), -np.eye(4),
                               np.triu(np.ones((4, 4))), np.eye(3), np.eye(4)*np.nan])
def test_invalid_harmonic_elimination(k):
    f, p = sources(3.82, 3.82, 0., MATCHED)
    with pytest.raises(ValueError):
        screened_cross(f[:2], p[:2], k, .03)


def test_independent_modes_and_shared_plaquette():
    result = projections()
    assert result["independent_linear"]["s"] == pytest.approx(-2.)
    assert result["independent_linear"]["d"] == pytest.approx(-2.)
    assert result["independent_linear"]["opposite_edge"] == 0.
    assert result["alternating_linear"]["d"] == pytest.approx(-2.)
    assert result["alternating_linear"]["s"] == pytest.approx(0.)
    assert result["alternating_quadratic"]["d"] == pytest.approx(0.)
    assert result["alternating_quadratic"]["s"] == pytest.approx(-.5)
    # A complete degenerate orthonormal set cannot choose s versus d.
    np.testing.assert_allclose(sum(edge_kernel(v) for v in MODES), -2*np.eye(4), atol=1e-14)
    a, b = .23, -.7
    h = edge_kernel([a, b, a, b])
    for vector, value in [(MODES[0], (a+b)**2), (MODES[1], (a-b)**2)]:
        np.testing.assert_allclose(h@vector, -2*value*vector)


def test_opposite_edge_transfers_two_charges():
    phi = .37
    phases = np.array([0., phi, 0., -phi])
    h = edge_kernel(MODES[1], phases)
    assert h[2, 0] == pytest.approx(-.5*np.exp(2j*phi))
    # Local site rephasing acts by the sum of the two site angles on each pair.
    site = np.array([-.12, .43, -.22, .19])
    pair = site+np.roll(site, -1)
    h2 = edge_kernel(MODES[1], phases+np.roll(site, -1)-site)
    np.testing.assert_allclose(h2, h*np.exp(1j*(pair[:, None]-pair[None, :])))


@pytest.mark.parametrize("t,v,phi", [(0., 0., 0.), (1., .3, 0.), (.8, .1, .14)])
def test_square_before_projection_on_full_two_particle_torus(t, v, phi):
    # KV19. Independent real-space matrix action on the predicted eigenstate.
    n = 6
    state = root(t, v, n, -2*phi)
    energy = state["energy"]
    xy = np.indices((n, n)).reshape(2, -1).T
    k = 2*np.pi*xy/n
    def band(a):
        x, y = np.cos(a).T
        return -2*t*(x+y)-1-(x-y)**2
    vec = (np.cos(k[:, 0])-np.cos(k[:, 1]))/(band(k-phi)+band(-k-phi)-energy)
    waves = np.exp(1j*xy@k.T)
    psi = (waves*vec)@waves.conj().T
    psi /= np.linalg.norm(psi)
    np.testing.assert_allclose(np.diag(psi), 0., atol=1e-14)
    np.testing.assert_allclose(psi, psi.T, atol=1e-14)
    image = np.zeros_like(psi)
    for i, coord in enumerate(xy):
        star = np.zeros_like(psi)
        kinetic = np.zeros_like(psi)
        for step, sign in [((1, 0), 1), ((0, 1), -1), ((-1, 0), 1), ((0, -1), -1)]:
            j = np.ravel_multi_index((coord+step) % n, (n, n))
            phase = np.exp(1j*sum(step)*phi)
            star[j, i] = sign*phase/2
            star[i, j] = np.conj(star[j, i])
            kinetic[j, i] = -t*phase
            image[i, j] += v*psi[i, j]
        intermediate = star@psi+psi@star.T
        image += kinetic@psi+psi@kinetic.T-star@intermediate-intermediate@star.T
    np.fill_diagonal(image, 0.)
    np.testing.assert_allclose(image, energy*psi, atol=1e-13)


def test_binding_and_numerical_threshold():
    assert threshold(1., 0.) == dict(separated=-10., trial_d=-10.5)
    assert root(1., 4., 32) is None
    assert root(2., 0., 128) is None
    assert root(1., 0., 128)["below_global_edge"] == pytest.approx(1.74527644)
    ratio = critical_ratio(256)["t_over_lambda"]
    assert abs(ratio-critical_ratio(128)["t_over_lambda"]) < 1e-8
    assert root(ratio-.01, 0., 128) is not None
    assert root(ratio+.01, 0., 128) is None
    for bad in (1, 3, 17, 4.):
        with pytest.raises(ValueError):
            root(0., 0., bad)


def test_no_material_calibration(capsys):
    assert main(["collective-pair", "--a-angstrom", "3.82", "--b-angstrom", "3.82",
                 "--height-angstrom", "0"]) == 0
    result = json.loads(capsys.readouterr().out)
    archive = json.loads((Path(__file__).parents[1]/"data/collective_pair.json").read_text())
    for key in ("material_lambda_ev", "material_pair_binding_ev", "material_pair_stiffness_ev", "material_tc_k"):
        assert result[key] is archive[key] is None
    for row in archive["star_in_lambda"]:
        assert row["grids"][-1]["state"]["energy"] < row["trial_d"] < row["separated"]
        for grid in row["grids"]:
            assert abs(grid["state"]["residual"]) < 1e-12
        values = [r["diagonal_curvature"] for r in row["dispersion"]]
        assert min(values) > 0 and abs(values[-1]-values[-2]) < .0001


def test_cage_selection_rule_and_gradient():
    from wvdm_sc.collective import cage
    assert cage(3.82, 3.82, .26864)["alternating"]["max_softening_ev_a2"] == 0.
    a, b, h = np.array([3.82, 3.89, .26864])*c.angstrom
    expected = cage(3.82, 3.89, .26864)["alternating"]
    def field(u):
        z = h+u*MODES[1]
        d = np.array([a, b, a, b])/2
        return (2*c.e/(4*np.pi*c.epsilon_0))*sum(z/(d*d+z*z)**1.5)
    for delta in (1e-14, 5e-15):
        value = (field(delta)-field(-delta))/(2*delta)
        assert value == pytest.approx(expected["slope_v_m2"], rel=1e-7)
    assert expected["max_softening_ev_a2"] > 0


def test_hybrid_block_inverse():
    from wvdm_sc.collective import enhancement_bound
    # Synthetic stable static matrix in compatible rescaled units.
    block = np.array([[3., -1.], [-1., 2.]])
    assert enhancement_bound(3., .5, 0.) == pytest.approx(3*np.linalg.inv(block)[0, 0]-1)
    assert 0 < enhancement_bound(3., .5, 1.) < enhancement_bound(3., .5, 0.)
    assert enhancement_bound(3., 0., 0.) == 0.
    with pytest.raises(ValueError, match="stability"):
        enhancement_bound(.5, .5, .1)
