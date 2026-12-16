"""PL01–12. Retarded matrix, geometry and magnetic normalization checks."""
import math

import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.core_sheet import KE, POLAR, field_slopes, magnetic_square, shared_metric, sheet
from wvdm_sc.collective import BOHR, MATCHED, cage


def test_shared_oxygen_metric_and_null_vector():
    n = 6
    x, y = np.indices((n, n))
    for i, j in ((0, 0), (1, 2), (3, 3)):
        a, b = np.array([i, j])*2*math.pi/n
        u = np.exp(1j*(a*x+b*y))
        bonds = [(u+np.roll(u, 1, axis=0))/2, -(u+np.roll(u, 1, axis=1))/2]
        assert np.mean(np.sum(np.abs(bonds)**2, axis=0)) == pytest.approx(shared_metric(a, b))
    assert shared_metric(0, 0) == 2 and shared_metric(math.pi, math.pi) == 0


@pytest.mark.parametrize("b,h", [(3.82, 0.), (3.89, .26864)])
def test_finite_static_matrix_and_retardation(b, h):
    a = 3.82
    n = 2
    r = sheet(a, b, h, n, 33.)
    x, y = np.indices((2*n+1, 2*n+1)).reshape(2, -1)
    sites = np.stack((x*a, y*b, np.zeros_like(x)), axis=1)*c.angstrom
    delta = sites[:, None]-sites[None, :]
    distances = np.linalg.norm(delta, axis=2)
    mask = distances > 0
    direction = delta[mask]/distances[mask, None]
    nn = direction[:, :, None]*direction[:, None, :]
    field = field_slopes(a, b, h, n).ravel()
    for energy in (0., .033, .033j, 1000j):
        # PL01. Construct every off-diagonal retarded block independently.
        z = energy*c.e*distances[mask, None, None]/(c.hbar*c.c)
        g = np.zeros((*distances.shape, 3, 3), dtype=complex)
        g[mask] = (KE*POLAR*np.exp(1j*z)/distances[mask, None, None]**3
                   *((3*nn-np.eye(3))*(1-1j*z)+(np.eye(3)-nn)*z*z))
        g = g.transpose(0, 2, 1, 3).reshape(len(field), len(field))
        bound = (r["patch_real_axis_feedback_ceiling"] if energy == .033 else
                 r["layer_imaginary_axis_feedback_ceiling"])
        assert np.linalg.norm(g, ord=2) < bound
        if not energy:
            solved = np.linalg.solve(np.eye(len(field))-g.real, field)
            actual = POLAR*(field@solved)*c.angstrom**2/c.e
            assert 0 < actual <= r["static_layer_softening_ceiling_ev_a2"]
            local = r["uncoupled_patch_ceiling_ev_a2"]
            assert abs(actual/local-1) < r["fractional_change_ceiling"]
    assert r["isolated_center_ceiling_ev_a2"] == pytest.approx(
        cage(a, b, h)["alternating"]["max_softening_ev_a2"], abs=1e-24)
    large = sheet(a, b, h, 32, 33.)
    assert 0 < large["uncoupled_patch_ceiling_ev_a2"]-r["uncoupled_patch_ceiling_ev_a2"] <= (
        r["omitted_uncoupled_tail_ceiling_ev_a2"])


def test_electric_slopes_from_displaced_charges():
    a, b, h = 3.82, 3.89, .26864
    sites = (np.indices((3, 3)).transpose(1, 2, 0)-1)*[a, b]
    def field(u):
        e = 0.
        for x, y, s in ((a/2, 0, 1), (-a/2, 0, 1), (0, b/2, -1), (0, -b/2, -1)):
            r = np.dstack((sites-[x, y], np.full((3, 3), -h-s*u/2)))*c.angstrom
            e += -2*c.e*KE*r/np.linalg.norm(r, axis=2, keepdims=True)**3
        return e
    step = 1e-5
    fd = (field(step)-field(-step))/(2*step*c.angstrom)
    assert np.linalg.norm(fd-field_slopes(a, b, h, 1)) < 1e-9*np.linalg.norm(fd)


def test_no_response_claim_beyond_bound():
    tiny = sheet(1e-4, 1e-4, 0., 4, 33.)
    assert tiny["static_layer_softening_ceiling_ev_a2"] is None
    assert not tiny["patch_real_axis_excludes_free_dipole_mode"]
    for bad in (-1., 1e10, math.nan):
        with pytest.raises(ValueError):
            sheet(3.82, 3.82, 0., 8, bad)


def test_loop_and_bohr_moments():
    rows = [magnetic_square(3.82, 3.89, .26864, moment, 32.) for moment in (BOHR, MATCHED)]
    for r in rows:
        assert 0 < r["mass_fraction"] < r["dipole_spectrum_ceiling"] < r["any_spectrum_ceiling"]
        assert r["momentum_norm_check_si"] == pytest.approx(r["momentum_norm_si"], abs=0., rel=1e-13)
        assert r["spectral_residual_uev"] < 1e-11 < r["gaps_uev"][1]
        assert r["gaps_uev"][-1] < r["width_ceiling_uev"]
    np.testing.assert_allclose(rows[1]["gaps_uev"], np.array(rows[0]["gaps_uev"])*(MATCHED/BOHR)**2,
                               atol=1e-12, rtol=1e-12)
