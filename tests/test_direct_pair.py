import json
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c

from wvdm_sc.cli import main
from wvdm_sc.direct_pair import static_pair, internal_levels, net_weights, threshold_ev


@pytest.mark.parametrize("u", [0., 1.e-11, .2, .49])
def test_independent_minimum_and_force(u):
    # DP09. Solve for all six dipoles without enforcing axial symmetry.
    axis = np.array([1., -3., 2.])
    axis /= np.linalg.norm(axis)
    cross = u*(np.eye(3)-3*np.outer(axis, axis))
    matrix = np.block([[np.eye(3), cross], [cross, np.eye(3)]])
    f = np.r_[axis, -axis]
    b = np.linalg.solve(matrix, -u*f)
    result = static_pair(u)
    assert np.linalg.eigvalsh(matrix)[0] == pytest.approx(result["scaled_min_curvature"])
    assert -f@b/2 == pytest.approx(result["induction_fraction"], rel=1e-12, abs=0.)
    np.testing.assert_allclose(b, -f*u/(1+2*u), atol=1e-14)
    assert .75 < result["net_energy_fraction"] <= 1
    assert result["outward_force_fraction"] > 0

    # NU01. Hold the polarizability fixed as r changes.
    def energy(r):
        return static_pair(u/r**3)["net_energy_fraction"]/r
    for step in [1e-4, 1e-5]:
        difference = (energy(1-step)-energy(1+step))/(2*step)
        assert difference == pytest.approx(result["outward_force_fraction"], rel=1e-7)


@pytest.mark.parametrize("u", [-1., .5, 1., float("nan"), True])
def test_reject_unstable_or_invalid(u):
    with pytest.raises(ValueError):
        static_pair(u)


@pytest.mark.parametrize("g", [-.1, 0., 2.])
@pytest.mark.parametrize("a,b", [(1., 2.), (2., 2.), (3., 1.)])
def test_level_splittings_and_ground_energy(a, b, g):
    flip = np.array([[0., 1.], [1., 0.]])
    matrix = np.diag([0., a, b, a+b])+g*np.kron(flip, flip)
    values, vectors = np.linalg.eigh(matrix)
    result = internal_levels(a, b, g)
    assert -values[0] == pytest.approx(result["ground_lowering"])
    assert values[3]-values[0] == pytest.approx(result["even_splitting"])
    assert values[2]-values[1] == pytest.approx(result["odd_splitting"])
    np.testing.assert_allclose(vectors[1:3, 0], 0., atol=1e-14)
    assert 0 <= result["ground_lowering"] <= g*g/(a+b)


def test_small_coupling_and_local_threshold():
    assert internal_levels(1., 1., 1e-12)["ground_lowering"] == pytest.approx(5e-25, abs=0., rel=1e-14)
    g = threshold_ev(2., 5.)
    assert internal_levels(2., 3., g)["ground_lowering"] == pytest.approx(2.)
    with pytest.raises(ValueError):
        internal_levels(0., 1., 1.)


def test_thermal_exchange_requires_population_difference():
    assert net_weights(1., 2., 0.) == {"difference": 0., "sum_line": 1.}
    assert net_weights(1., 1., 295.)["difference"] == 0.
    boltzmann = np.exp(-np.array([0., .01, .02, .03])*c.e/(c.k*295.))
    pop = boltzmann/boltzmann.sum()
    w = net_weights(.02, .01, 295.)
    assert w["difference"] == pytest.approx(pop[1]-pop[2])
    assert w["sum_line"] == pytest.approx(pop[0]-pop[3])


def test_cli_keeps_missing_physics_explicit(capsys):
    args = ["direct-pair", "--temperature-k", "295", "--distance-a"]
    assert main(args+["3.82"]) == 0
    output = json.loads(capsys.readouterr().out)
    saved = json.loads((Path(__file__).parents[1]/"data/direct_pair.json").read_text())
    assert output["static"]["max_induction_lowering_ev"] == pytest.approx(
        saved["static"]["max_induction_lowering_ev"], rel=1e-7, abs=0.)
    assert output["neutral_exchange"]["bare_difference_log10_weight_upper"] < -8e6
    assert output["neutral_exchange"]["microscopic_g_ev"] is None
    assert output["material_pair_binding_ev"] is output["material_tc_k"] is None
    assert main(args+["0.00001"]) == 2
    assert "strictly positive" in capsys.readouterr().err
