"""LC01–07. Check the embedding, mirror convention and availability rules."""
import json

import numpy as np
import pytest

from scripts.cage_scf import geometry
from scripts.check_slow_pair import ROOT, analyze, clamped, expanded
from scripts.lanthanum_cage import cage
from wvdm_sc.batch import assess
from wvdm_sc.evidence import REQUIRED


def test_charge_replacement_and_mirror():
    old, points, q = geometry("lco", 2, .04)
    atoms, outer, charges = cage(.04)
    assert atoms[:9] == old and len(atoms) == 17 and sum(charges) == -26
    before = dict(zip(map(tuple, points), q, strict=True))
    for atom, point in atoms[9:]:
        assert atom == "La" and before.pop(point) == 3
    assert before == dict(zip(map(tuple, outer), charges, strict=True))
    negative, _, _ = cage(-.04)
    assert sorted(negative) == sorted((name, (x, y, -z)) for name, (x, y, z) in atoms)


def test_frozen_quadratic_diagnostic():
    for k in (-1, 0, 4):
        row = clamped(.1, k, np.ones(4), False)
        assert row["conditional_quadratic"] is None
        if k <= 0:
            assert row["fixed_oxygen_energy_ev"] is None
    for sign in (1, -1):
        row = clamped(.1, 5., np.ones(4)*sign, False)
        for b in (1, 2):
            x = b*row["uniform_ev_a2"]/5
            even = row["fixed_oxygen_energy_ev"]*(2-np.sqrt(1-x)-np.sqrt(1+x))/(4*b*b)
            assert row["conditional_quadratic"][f"frozen_b{b}_ev"] == pytest.approx(even)


def test_new_controls_cannot_certify_structures():
    saved = json.loads((ROOT/"data/slow_pair.json").read_text())
    rows = saved["lanthanum"]["points"]
    with pytest.raises(ValueError, match="distinct"):
        expanded(rows[:-1])
    with pytest.raises(ValueError, match="Mismatched"):
        expanded([*rows[:-1], dict(rows[-1], shells=3)])
    derived = analyze(rows)
    assert derived["sha256"] == saved["sha256"]
    assert derived["synthetic"] == saved["synthetic"]
    assert len(derived["displacement_requirements"]) == 5
    assert min(r["star_oxygen_must_exceed_a"] for r in derived["displacement_requirements"]) > 1.5
    assert min(r["bond_oxygen_must_exceed_a"] for r in derived["displacement_requirements"]) > 2.2
    la = derived["lanthanum"]
    assert la["linear_vertex_by_symmetry_ev_a"] == 0.
    assert max(map(abs, la["mirror_hopping_residuals_ev_a"])) < 2e-5
    assert [r["negative_point_inferred_by_mirror"] for r in la["scans"]] == [False, True]
    for new, old in zip(la["scans"], saved["lanthanum"]["scans"], strict=True):
        assert new["stiffness_ev_a2"] == pytest.approx(old["stiffness_ev_a2"])
        assert new["stiffness_ev_a2"] > 0
        assert new["uniform_ev_a2"] < 0
        assert new["material_coupling_ev"] is new["material_phonon_ev"] is None
    for name, result in derived["response"].items():
        ref = saved["response"][name]
        for case in ("bohr", "matched"):
            assert result["magnetic"][case]["mass_fraction"] == pytest.approx(
                ref["magnetic"][case]["mass_fraction"], abs=0., rel=1e-9)
        assert result["electric"][-1]["static_layer_softening_ceiling_ev_a2"] < 4e-10
    assert saved["material_pair_binding_ev"] is saved["material_tc_k"] is None
    review = assess(saved, "Auxiliary models and embedded clusters")
    assert review["material_tc_k"] is None and review["unmet_requirements"] == list(REQUIRED)
