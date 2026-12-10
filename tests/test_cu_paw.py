import json
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c
from scipy.interpolate import PchipInterpolator

from scripts.cu_paw import ANGLES, OFFSETS, RADII, SHA, input_text, rays, section
from scripts.cu_orbit_check import reference

DATA = Path(__file__).resolve().parents[1]/"data/cu_paw"


def read(name):
    return json.loads((DATA/(name+".json")).read_text())


def test_free_orbit_area_and_mass():
    r = np.linspace(0, .5, 501)
    e = c.hbar**2/(2*c.m_e*c.e*c.angstrom**2)*(r**2-.2**2)
    s = section(np.tile(e, (len(ANGLES), 1)), r)
    assert s["area_inv_a2"] == pytest.approx(np.pi*.2**2)
    assert s["band_mass_me"] == pytest.approx(1, rel=1e-5)
    with pytest.raises(ValueError):
        section(np.ones((len(ANGLES), len(RADII))))


def test_geometry_and_electron_solution():
    a = 3.603
    q = (np.array(list(rays(a)))-.5)*2*np.pi/a
    parallel = q.sum(axis=1)/np.sqrt(3)
    np.testing.assert_allclose(parallel, np.repeat(OFFSETS, len(ANGLES)*len(RADII)), atol=1e-14)
    assert "ecutrho=360" in input_text(a, 20, 60, .01, False, 4)
    for name in ("mesh12", "mesh18", "width", "cutoff", "example24", "cold20", "cold24"):
        run = read(name)
        assert run["sha256"] == SHA and run["material_tc_k"] is None
        assert run["L_minus_mu_ev"] < 0
        e = np.array(run["sixth_band_minus_mu_ev"])
        assert e[1,0,0] < e[0,0,0]
        for row, expected in zip(e, run["sections"], strict=True):
            actual = section(row)
            for key in actual:
                np.testing.assert_allclose(actual[key], expected[key], rtol=1e-7)
        assert run["sections"][1]["area_inv_a2"] > run["sections"][0]["area_inv_a2"]


def test_projection_and_reference_are_separate():
    check = read("cold20_projection")
    assert check["experiment"]["frequency_t"] == pytest.approx(reference()["frequency_t"])
    p = check["projections"]
    assert p["at_L"][1] > .99
    for row, r, weights in zip(p["sampled_weights"], read("cold20")["sections"][0]["radii_inv_a"],
                               p["at_fermi_crossings"], strict=True):
        np.testing.assert_allclose(PchipInterpolator(RADII, row)(r), weights, atol=1e-9)
        assert .2 < weights[2] < .4


def test_refilled_sections_from_archived_spectrum():
    base = read("cold20")
    for mesh in (28, 36):
        result = read(f"tetra{mesh}")
        assert result["L_energy_check_ev"]
        np.testing.assert_allclose(result["L_energy_check_ev"], base["L_minus_mu_ev"]+base["scf_mu_ev"],
                                   rtol=0, atol=1e-5)
        shift = result["mu_ev"]-base["scf_mu_ev"]
        assert shift == pytest.approx(result["shift_ev"])
        e = np.array(base["sixth_band_minus_mu_ev"])-shift
        assert e[0,0,0] == pytest.approx(result["L_minus_mu_ev"])
        for row, expected in zip(e, result["sections"], strict=True):
            for key, value in section(row).items():
                np.testing.assert_allclose(value, expected[key], rtol=1e-7)
        assert result["sections"][0]["area_inv_a2"] < result["sections"][1]["area_inv_a2"]
    assert result["sections"][0]["frequency_t"]/reference()["frequency_t"] == pytest.approx(1.1483, abs=.0001)
