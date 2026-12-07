"""Tests for Stage 1 pymatgen crystal feature extraction (synthetic CIF/Structures)."""

import pytest
from wvdm_sc.feature_extractor import extract_from_structure


def test_fcc_copper_structure_extraction():
    pymatgen = pytest.importorskip("pymatgen")
    from pymatgen.core import Lattice, Structure

    # Conventional FCC Cu (a = 3.615 A -> d_nn = 2.556 A)
    lat = Lattice.cubic(3.615)
    struct = Structure.from_spacegroup("Fm-3m", lat, ["Cu"], [[0, 0, 0]])
    params = extract_from_structure(struct, name="Cu-CIF")

    assert params.dim_type == "3D"
    assert abs(params.d_inplane - 2.556) < 0.05
    assert params.bond_angle_inplane_deg <= 125.0
    assert params.mag_suscept == 0.0


def test_mgb2_honeycomb_structure_extraction():
    pytest.importorskip("pymatgen")
    from pymatgen.core import Lattice, Structure

    lat = Lattice.hexagonal(3.086, 3.524)
    struct = Structure(
        lat,
        ["Mg", "B", "B"],
        [[0.0, 0.0, 0.0], [1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.5]],
    )
    params = extract_from_structure(struct, name="MgB2-CIF")

    assert params.dim_type == "2D-Single"
    assert params.n_planes_per_cell == 1
    assert abs(params.d_inplane - 3.086) < 0.05
    assert abs(params.d_z_inter - 3.524) < 0.05
    assert params.eps_inplane > params.eps_z_inter


def test_ybco_bilayer_separates_cuo2_planes_from_1d_cuo_chains():
    pytest.importorskip("pymatgen")
    from pymatgen.core import Lattice, Structure

    # YBa2Cu3O7 Pmmm unit cell: Cu(1) 1D chain along b at z=0; Cu(2) 2D bilayer at z=0.355, 0.645
    lat = Lattice.orthorhombic(3.82, 3.89, 11.68)
    species = ["Y", "Ba", "Ba", "Cu", "Cu", "Cu", "O", "O", "O", "O", "O", "O", "O"]
    coords = [
        [0.5, 0.5, 0.5],     # Y
        [0.5, 0.5, 0.184],   # Ba
        [0.5, 0.5, 0.816],   # Ba
        [0.0, 0.0, 0.0],     # Cu(1) chain
        [0.0, 0.0, 0.355],   # Cu(2) plane 1
        [0.0, 0.0, 0.645],   # Cu(2) plane 2
        [0.0, 0.5, 0.0],     # O(1) chain oxygen ONLY along b (no oxygen at [0.5, 0, 0])
        [0.0, 0.0, 0.158],   # O(4) apical 1
        [0.0, 0.0, 0.842],   # O(4) apical 2
        [0.5, 0.0, 0.378],   # O(2) plane 1 along a
        [0.0, 0.5, 0.378],   # O(3) plane 1 along b
        [0.5, 0.0, 0.622],   # O(2) plane 2 along a
        [0.0, 0.5, 0.622],   # O(3) plane 2 along b
    ]
    struct = Structure(lat, species, coords)
    params = extract_from_structure(struct, name="YBCO-CIF")

    assert params.dim_type == "2D-Bilayer"
    assert params.n_planes_per_cell == 2
    assert 3.2 <= params.d_z_intra <= 3.6
    assert 8.0 <= params.d_z_inter <= 8.6
