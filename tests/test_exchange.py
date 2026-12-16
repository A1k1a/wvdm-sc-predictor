"""EX01–15. Tests of signs, model boundaries and spectral resolution."""
from hashlib import sha256
import json
from math import sqrt

import numpy as np
import pytest
from scipy.sparse.linalg import eigsh

from scripts.check_exchange import ROOT, check_points, check_ten, modulation
from scripts.ybco_cage import cage
from wvdm_sc.batch import assess
from wvdm_sc.cli import main
from wvdm_sc.evidence import REQUIRED
from wvdm_sc.exchange import (correlation, dimer, full_integrals, lattice, moment_bound,
                              sector, singlet, spectrum, square, translation_blocks)


def test_fixed_axis_data_leave_flip_undetermined():
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    collinear = np.eye(4)+np.kron(z, z)
    isotropic = collinear+np.kron(x, x)+np.kron(y, y)
    np.testing.assert_allclose(np.diag(collinear), np.diag(isotropic))
    assert collinear[1, 2] == 0 and isotropic[1, 2] == 2
    # EX15. Two isolated unit energies plus the putative isotropic excess.
    np.testing.assert_allclose(np.linalg.eigvalsh(2*np.eye(4)+isotropic), [0, 4, 4, 4])


def test_valence_bond_loop_and_spin_correlations():
    vacuum, two, four = [sector(4, n) for n in (0, 2, 4)]
    p = [singlet(4, four, two, i, j).toarray() for i, j, _ in square(4)]
    q = [singlet(4, two, vacuum, i, j).toarray() for i, j, _ in square(4)]
    a = p[0].T@q[2].T
    b = p[3].T@q[1].T
    assert (a.T@b).item() == pytest.approx(-.5)
    h = -sum(op.T@op for op in p)
    ground = (a-b)/sqrt(3)
    np.testing.assert_allclose(h@ground, -3*ground, atol=1e-14)
    np.testing.assert_allclose(h@(a+b), -(a+b), atol=1e-14)
    alternating = sum((-1)**i*op.T@op for i, op in enumerate(p))
    np.testing.assert_allclose(alternating@ground, sqrt(3)*(a+b), atol=1e-14)
    np.testing.assert_allclose(alternating@(a+b), sqrt(3)*ground, atol=1e-14)
    obs = correlation(4, four, ground, square(4))
    assert obs["double_occupancy_per_site"] == 0
    np.testing.assert_allclose(obs["edge_spin_dot"], [-.5]*4)
    final = sum(q).T/2
    assert (final.T@sum(p)@ground).item() == pytest.approx(0., abs=1e-14)
    assert (final.T@(p[0]-p[1]+p[2]-p[3])@ground).item() == pytest.approx(sqrt(3))


def test_exchange_against_complete_two_electron_spectrum():
    rng = np.random.default_rng(42)
    b = rng.normal(size=(5, 2, 2))
    b += b.transpose(0, 2, 1)
    eri = np.einsum("pij,pkl->ijkl", b, b)
    h = np.array([[.1, -.8], [-.8, -.1]])
    for tensor in (eri, np.zeros_like(eri)):
        e = np.linalg.eigvalsh(full_integrals(h, tensor, 2).toarray())
        gap = dimer(h, tensor, 0, 1)
        triplet = np.trace(h)+tensor[0, 0, 1, 1]-tensor[0, 1, 1, 0]
        k = np.argmin(abs(e-triplet))
        assert e[k] == pytest.approx(triplet)
        assert gap["triplet_minus_singlet_ev"] == pytest.approx(triplet-min(np.delete(e, k)))
    density = np.zeros_like(eri)
    density[0, 0, 0, 0] = density[1, 1, 1, 1] = 5.
    density[0, 0, 1, 1] = density[1, 1, 0, 0] = 1.
    h = np.array([[0., -1.], [-1., 0.]])
    assert dimer(h, density, 0, 1)["triplet_minus_singlet_ev"] == pytest.approx((sqrt(32)-4)/2)
    density[0, 1, 1, 0] = 1.
    with pytest.raises(ValueError):
        full_integrals(h, density, 2)


def test_rey_plaquette_distinguishes_channel_from_binding():
    free = lattice(4, 1., 1., 0., 0.)
    assert free["sectors"][0]["multiplicity"] == 4
    assert free["hole_binding"] == pytest.approx(0., abs=1e-13)
    results = [lattice(4, 1., 1., u, 0.) for u in (2., 4., 8.)]
    assert results[0]["hole_binding"] == pytest.approx(.037137202, abs=1e-9)
    assert results[1]["hole_binding"] > 0 > results[2]["hole_binding"]
    for row in results:
        assert row["pair_removal"]["extended_s"]["ground_weight"] < 1e-24
        assert row["pair_removal"]["dx2_y2"]["ground_weight"] > .6
        assert row["half_filled"]["mean_neighbor_spin_dot"] < 0
    for n, u in ((6, 1.), (4, -1.), (4, np.nan)):
        with pytest.raises(ValueError):
            lattice(n, 1., 1., u, 0.)


def test_energy_projectors_and_missing_spectral_weight():
    pair = np.array([[1.], [1.], [2.]])
    levels = (np.array([0., 0., 2.]), np.eye(3), 1e-12)
    answer = spectrum(pair, levels, 2)
    assert answer["ground_weight"] == 2 and answer["total_weight"] == 6
    with pytest.raises(ValueError):
        spectrum(pair, (levels[0], np.zeros((3, 3)), 1e-12), 2)
    assert spectrum(0*pair, levels, 2)["first_resolved"] is None


def test_signed_translations_and_archive():
    for n in (6, 7, 8):
        blocks = translation_blocks(n)
        identity = sum(q@q.T for q in blocks)
        from scipy.sparse import eye
        assert abs(identity-eye(len(sector(8, n)))).max() < 1e-14
    for size, edges in ((4, 4), (8, 16)):
        assert len({frozenset((i, j)) for i, j, _ in square(size)}) == edges
    data = json.loads((ROOT/"data/exchange.json").read_text())
    for name, digest in data["sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
    check_ten(data["ten_site_ev"])
    assert data["material_tc_k"] is data["material_pair_binding_ev"] is data["material_exchange_ev"] is None
    assert assess(data, "finite control") == dict(unmet_requirements=list(REQUIRED), material_tc_k=None)


def test_signed_ybco_controls():
    data = json.loads((ROOT/"data/exchange.json").read_text())
    points = data["points"]
    scan = check_points(points)
    assert scan["material_lambda_ev"] is None
    assert scan["stiffness_ev_a2"] == pytest.approx(data["scan"]["stiffness_ev_a2"])
    response = modulation(data["active"], scan)
    assert response["x_ev_a"] < 0 < response["y_ev_a"]
    assert response["singlet_square_lowering_ceiling_ev"] == pytest.approx(
        data["exchange_response"]["singlet_square_lowering_ceiling_ev"])
    for k in (0., -1.):
        control = modulation(data["active"], dict(scan, stiffness_ev_a2=k))
        assert control["singlet_square_lowering_ceiling_ev"] is None
    atoms, _, charges = cage(0.)
    assert len(atoms) == 17 and sum(charges) == -22
    for p, active in zip(points, data["active"], strict=True):
        h = np.asarray(p["active"]["one_ev"])
        eri = np.asarray(p["active"]["eri_ev"])
        for level in active["five_orbital_ev"]["sectors"]:
            hmat = full_integrals(h, eri, level["electrons"])
            assert np.linalg.eigvalsh(hmat.toarray())[0] == pytest.approx(level["energy"], abs=1e-10)
        for i, ref in enumerate(active["restricted_dimers"], 1):
            bond = dimer(h, eri, 0, i)
            assert bond["charging_ev"] > 0 and bond["direct_exchange_ev"] >= 0
            assert bond["triplet_minus_singlet_ev"] == pytest.approx(ref["triplet_minus_singlet_ev"])
    for change in (dict(local_spin=[1]*5), dict(hopping_ev=[0.]*4), dict(nelec=[120, 119])):
        with pytest.raises(ValueError):
            check_points([dict(points[0], **change), *points[1:]])


def test_moment_and_torus_controls(capsys):
    from scipy.sparse import diags
    from wvdm_sc.exchange import lattice_terms
    b = moment_bound(3.82)
    key = "matched_minus_bohr_binding_ceiling_ev"
    assert b[key] == pytest.approx(1.68568e-7, rel=1e-5)
    assert moment_bound(7.64)[key] == pytest.approx(b[key]/8)
    assert main(["exchange"]) == 0
    output = json.loads(capsys.readouterr().out)
    assert output["material_tc_k"] is output["wvdm_exchange_ev"] is None
    for row in output["fc16_ev"][-2:]:
        assert row["hole_binding"] < 0
        initial, _, final = row["sectors"]
        np.testing.assert_allclose(initial["spin_squared"], [0.], atol=1e-12)
        assert initial["one_dimensional_irreps_at_zero_momentum"]["A1"] == 1
        assert final["summed_single_bond_ground_weight"] < 1e-20
        if row["neighbor"]:
            np.testing.assert_allclose(final["spin_squared"], [2.]*6, atol=1e-12)
            assert all(x or y for x, y, _ in final["momentum_pi_over_2_and_count"])
        else:
            np.testing.assert_allclose(final["spin_squared"], [0.]*4, atol=1e-12)
            assert final["one_dimensional_irreps_at_zero_momentum"] == dict(A1=2, A2=0, B1=0, B2=1)
        w = row["pair_removal"]
        assert w["dx2_y2"]["first_resolved"]["gap"] < w["extended_s"]["first_resolved"]["gap"]
        for level in row["sectors"]:
            x, y, u, v = lattice_terms(8, level["electrons"])
            h = -.482*(x+y)+diags(4.995*u+row["neighbor"]*v)
            start = np.random.default_rng(52).normal(size=h.shape[0])
            independent = eigsh(h, k=1, which="SA", v0=start, return_eigenvectors=False)[0]
            assert independent == pytest.approx(level["energy"], abs=1e-9)
