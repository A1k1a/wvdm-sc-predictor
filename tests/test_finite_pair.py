import json
import math

import numpy as np
import pytest
from scipy.constants import e, epsilon_0, angstrom

from scripts.cage_scf import MODE, geometry, project
from scripts.cage_screening import screened
from scripts.check_four_oxygen import reduce_points
from wvdm_sc.cage_gradient import gradient, report
from wvdm_sc.cli import main
from wvdm_sc.retarded_pair import finite_pair, positive_spring_check, trial_matrix
from wvdm_sc.collective import MASS
from wvdm_sc.bridge_response import bond_kernel


def torus(n):
    """Ordered spin-up and spin-down coordinates, FC24."""
    coords = np.indices((n, n)).reshape(2, -1).T
    stars = []
    adjacency = np.zeros((n*n, n*n))
    psi = np.zeros_like(adjacency)
    for center, xy in enumerate(coords):
        star = np.zeros_like(adjacency)
        for step, sign in zip(((1, 0), (0, 1), (-1, 0), (0, -1)), 2*MODE, strict=True):
            j = np.ravel_multi_index((xy+step) % n, (n, n))
            adjacency[center, j] = 1
            psi[center, j] = sign
            star[center, j] = star[j, center] = sign/2
        stars.append(star)
    return np.array(stars), adjacency, psi/np.linalg.norm(psi)


def test_full_torus_one_phonon_projection():
    t, lam, w, u, v = .84, 1.1, 3., 5., .23
    stars, adj, pair = torus(6)
    excited = stars@pair+pair@stars
    double = excited*np.eye(len(adj))
    separate = excited-double
    assert np.sum(double**2) == pytest.approx(5.)
    assert np.sum(separate**2) == pytest.approx(5.5)
    # Evaluate matrix elements without imposing the analytic selection rules.
    basis = [np.zeros((len(adj)+1, *adj.shape)) for _ in range(3)]
    basis[0][0] = pair
    basis[1][1:] = separate/np.linalg.norm(separate)
    basis[2][1:] = double/np.linalg.norm(double)
    # FC27. The oscillator itself reverses sign on interchanging x and y.
    sites = np.arange(36).reshape(6, 6)
    for operation, sign in ((sites.T, -1), (sites[(-np.arange(6)) % 6], 1)):
        perm = operation.ravel()
        for state in basis:
            transformed = state[np.ix_(np.r_[0, perm+1], perm, perm)]
            transformed[1:] *= sign
            np.testing.assert_allclose(transformed, sign*state, atol=1e-14)
    actual = np.zeros((3, 3))
    for i, state in enumerate(basis):
        image = state*(u*np.eye(len(adj))+v*adj)-t*(adj@state+state@adj)
        image[1:] += w*state[1:]
        image[1:] -= np.sqrt(lam*w)*(stars@state[0]+state[0]@stars)
        image[0] -= np.sqrt(lam*w)*np.sum(stars@state[1:]+state[1:]@stars, axis=0)
        for j, vector in enumerate(basis):
            actual[j, i] = np.sum(vector*image)
    np.testing.assert_allclose(actual, trial_matrix(t, lam, w, u, v), atol=1e-13)


def test_hard_core_before_squaring_cancels_connected_attraction():
    # FC11 for a general symmetric spatial state, including non-neighbors.
    stars, adj, _ = torus(6)
    psi = np.random.default_rng(15).normal(size=adj.shape)
    psi += psi.T
    np.fill_diagonal(psi, 0.)
    tmp = stars@psi+psi@stars
    tmp *= 1-np.eye(len(adj))
    projected = -np.sum(stars@tmp+tmp@stars, axis=0)
    single = -np.sum(stars@stars, axis=0)
    connected = projected-single@psi-psi@single
    np.fill_diagonal(connected, 0.)
    np.testing.assert_allclose(connected, adj*psi, atol=1e-13)


def test_finite_criterion_boundary_and_scaling(capsys):
    for scale in (.01, 1., 100.):
        for w in (100, 200, 400):
            state = finite_pair(scale, scale, scale*w, 0., 0.)
            assert (state["status"] == "unresolved") == (w <= 200)
            assert (state["schur_margin"] == 0.) == (w == 200)
            if w != 200:
                assert (state["separated_lower"] > state["trial_upper"]) == (w > 200)
    assert finite_pair(1, 1, 400, 1, .125)["status"] == "below_two_separated_carriers"
    assert finite_pair(1, 1, 400, 100, .125)["status"] == "unresolved"
    assert main(["finite-pair", "--t", "1", "--coupling", "1", "--phonon", "400",
                 "--onsite", "1", "--neighbor", "0.125"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["material_pair_binding_ev"] is result["material_tc_k"] is None
    for bad in (-1., float("nan"), 0., True):
        with pytest.raises(ValueError):
            finite_pair(1., 1., bad, 1., 0.)


def test_positive_spring_identity():
    from scipy.constants import atomic_mass
    t, g, ratio = .4, -.2, .8
    bounds = positive_spring_check(t, g, ratio)
    for spring in (.1, 1., 10.):
        static, dynamic = [bond_kernel(spring, MASS/atomic_mass, g, 0, z) for z in (0, t)]
        assert dynamic["linear_ev"]/t < bounds["max_dynamic_ratio_at_transfer_t"]
        assert static["linear_ev"]/t == pytest.approx(
            bounds["max_dynamic_ratio_at_transfer_t"]*(t/static["phonon_ev"])**2)


@pytest.mark.parametrize("system", ["lco", "ybco"])
def test_neutral_geometry_and_displacement(system):
    minus, centers, q = geometry(system, 2, -.04)
    plus, moved, charges = geometry(system, 2, .04)
    assert sum(q) == -2. and len(minus) == 9
    np.testing.assert_array_equal(centers, moved)
    np.testing.assert_array_equal(q, charges)
    assert plus[:5] == minus[:5]
    change = np.array([p[1][2]-m[1][2] for m, p in zip(minus[5:], plus[5:], strict=True)])
    np.testing.assert_allclose(change, .08*MODE)
    assert np.linalg.norm(change) == pytest.approx(.08)


def test_gradient_by_direct_four_ion_difference():
    a, b, h = 3.82, 3.89, .26864
    def hessian(u):
        tensor = np.zeros((3, 3))
        for (x, y), weight in zip(((a, 0), (0, b), (-a, 0), (0, -b)), MODE, strict=True):
            r = angstrom*np.array([x/2, y/2, h+u*weight])
            d = np.linalg.norm(r)
            tensor += 3*np.outer(r, r)/d**5-np.eye(3)/d**3
        return -2*e*tensor/(4*math.pi*epsilon_0)
    exact = gradient(a, b, h)
    for step in (1e-4, 5e-5):
        fd = (hessian(step)-hessian(-step))/(2*step*angstrom)
        np.testing.assert_allclose(fd, exact, rtol=1e-7)
    assert abs(np.trace(exact)) < 1e-14*np.linalg.norm(exact)
    assert not gradient(a, b, 0.).any()
    assert gradient(a, a, h)[0, 0] == -gradient(a, a, h)[1, 1] != 0.
    assert report(a, b, h)["conditional_softening_ceiling_ev_a2"] == pytest.approx(
        2.3971e-16, rel=1e-4, abs=0.)


def test_projection_and_invalid_points():
    spin = np.diag([-1., .97, .99, .99, .99, .01])
    fock = np.arange(36).reshape(6, 6)
    fock = (fock+fock.T)/2
    result = project(np.eye(6), spin, fock, list(range(5)))
    np.testing.assert_allclose(result["hopping_ev"], -fock[0, 1:5])
    with pytest.raises(ValueError):
        project(np.eye(6), spin, fock, [0, 1, 2, 3, 5])
    with pytest.raises(ValueError, match="distinct Cu"):
        project(np.eye(6), spin, fock, [0, 1, 2, 3, 3])
    data = [dict(system="x", shells=2, basis="test", pyscf="test", nao=1, charges=1, u_a=u,
                 local_spin=[-1, 1, 1, 1, 1], anchor_min=1., energy_hartree=-u*u,
                 hopping_ev=list(.1+MODE*u)) for u in (-.1, 0., .1)]
    result = reduce_points(data, .1)
    assert result["stiffness_ev_a2"] < 0
    assert result["conditional_response"] is None
    assert result["alternating_ev_a"] == pytest.approx(1.)
    data[-1]["shells"] = 3
    with pytest.raises(ValueError):
        reduce_points(data, .1)
    data[-1]["shells"] = 2
    data[-1].update(gradient_tol=1e-10, gradient_norm=1e-11)
    with pytest.raises(ValueError, match="matched"):
        reduce_points(data, .1)
    for row in data:
        row.update(gradient_tol=1e-10, gradient_norm=1e-9)
    with pytest.raises(ValueError, match="gradient"):
        reduce_points(data, .1)


def test_rpa_spectral_weights_and_limits():
    d = np.array([[1., 1.], [0., 2.]])
    transitions = [(np.array([[1.], [0.]]), np.array([2.])),
                   (np.array([[0.], [2.]]), np.array([4.]))]
    for z in (0., 1., 100.):
        value, residual = screened(d, transitions, z)
        reference = d.T@np.diag([1/(1+4/(4+z*z)), 1/(1+32/(16+z*z))])@d
        np.testing.assert_allclose(value, reference)
        assert residual < 1e-13
    with pytest.raises(ValueError):
        screened(d, [(d, np.array([-1., 0.]))], 0.)


def test_archive_coverage_and_screening():
    from scripts.check_four_oxygen import ROOT, analyze
    saved = json.loads((ROOT/"data/four_oxygen.json").read_text())
    points = saved["points"]
    with pytest.raises(ValueError):
        analyze(points[:-1])
    derived = analyze(points)
    assert len(points) == 28 and len(derived["scans"]) == 8
    assert derived["sha256"] == saved["sha256"]
    baseline = {}
    for new, old in zip(derived["scans"], saved["scans"], strict=True):
        assert new["refined"] == old["refined"]
        for d, stored in zip(new["derivatives"], old["derivatives"], strict=True):
            np.testing.assert_allclose(d["g_ev_a"], stored["g_ev_a"], atol=1e-12)
            assert d["stiffness_ev_a2"] == pytest.approx(stored["stiffness_ev_a2"])
            assert d["material_lambda_ev"] is None
            assert d["stiffness_ev_a2"] < 0
            assert d["conditional_response"] is None
            key = (new["system"], new["basis"], new["shells"], d["step_a"])
            if new["refined"]:
                ref = baseline[key]
                assert d["stiffness_ev_a2"] == pytest.approx(ref["stiffness_ev_a2"], abs=1e-5)
                assert d["alternating_ev_a"] == pytest.approx(ref["alternating_ev_a"], abs=1e-4)
            else:
                baseline[key] = d
            if new["system"] == "lco":
                # The loose energy stop can leave a common-mode residual.
                assert abs(d["alternating_ev_a"]) < 1e-8
                if new["refined"]:
                    assert max(abs(np.array(d["g_ev_a"]))) < 1e-8
                    assert abs(d["uniform_ev_a"]) < abs(ref["uniform_ev_a"])
            else:
                x, y, x2, y2 = d["g_ev_a"]
                assert max(x, x2) < 0 < min(y, y2)
    for p in points:
        np.testing.assert_allclose(p["hopping_ev"], -np.asarray(p["fock_ev"])[0, 1:], atol=1e-12)
        if "screening" not in p:
            continue
        response = p["screening"]
        bare = np.array(response["bare_ev"])
        for row in response["runs"]:
            full = np.array(row["matrix_ev"])
            weighted = np.array(row["weighted_ev"])
            assert max(row["residual"], row["weighted_residual"]) < 1e-10
            for matrix in (full, weighted-full, bare-weighted):
                np.testing.assert_allclose(matrix, matrix.T, atol=1e-11)
                assert np.min(np.linalg.eigvalsh(matrix)) > -1e-10
        for key in ("matrix_ev", "weighted_ev"):
            w0, wz = [np.array(run[key]) for run in response["runs"]]
            assert np.min(np.linalg.eigvalsh(wz-w0)) > -1e-10
