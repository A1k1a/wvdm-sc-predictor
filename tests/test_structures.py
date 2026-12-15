import json
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from pymatgen.core import Lattice, Structure

from scripts.fetch_structures import fetch
from wvdm_sc import batch
from wvdm_sc.cli import main
from wvdm_sc.structures import analyze, parse_cif

CIFS = Path(__file__).resolve().parents[1] / "examples/cifs"


def signature(g):
    elements = g["elements"]
    pairs = sorted((elements[i], elements[j], d) for i, j, *_, d in g["edges"])
    return [(i, j) for i, j, _ in pairs], [d for _, _, d in pairs]


def check_representations(s):
    a = analyze(s, 4, 1e-5)
    translated = s.copy()
    translated.translate_sites(range(len(s)), [.22, .31, .15])
    for variant in (translated, s*[1, 1, 2], s*[2, 1, 1], s*[2, 2, 2],
                    s*[[0, 1, 0], [0, 0, 1], [1, 0, 0]], s*[[1, 1, 0], [0, 1, 0], [0, 0, 1]]):
        b = analyze(variant, 4, 1e-5)
        assert a["space_group"] == b["space_group"]
        assert a["volume_per_atom_a3"] == pytest.approx(b["volume_per_atom_a3"], rel=1e-10)
        labels, distances = signature(a)
        others, observed = signature(b)
        assert labels == others
        np.testing.assert_allclose(distances, observed, atol=1e-9, rtol=0)


@pytest.mark.parametrize("path", sorted(CIFS.glob("*.cif")))
def test_equivalent_cells(path):
    s, _ = parse_cif(path.read_bytes())
    check_representations(s)
    if path.name.startswith("01"):
        g = analyze(s, 3, 1e-5)
        assert len(g["edges"]) == 12 and len(g["elements"]) == 1
    else:
        t = s.copy()
        t.translate_sites([0], [.01, 0, 0])
        assert signature(analyze(s, 4, 1e-5)) != signature(analyze(t, 4, 1e-5))


def test_partial_occupancy_and_symmetry_ambiguity():
    s = Structure(Lattice.cubic(4), [{"Cu": .5}], [[0, 0, 0]])
    with pytest.raises(ValueError, match="Partial"):
        analyze(s, 3, 1e-5)
    s = Structure(Lattice.orthorhombic(4, 4, 4.000005), ["Cu"], [[0, 0, 0]])
    with pytest.raises(ValueError, match="sensitive") as err:
        analyze(s, 3, 1e-5)
    assert len(err.value.checks) == 2


def test_cache_reuses_geometry_only(tmp_path, monkeypatch):
    (tmp_path/"a.cif").write_bytes(next(CIFS.glob("01*")).read_bytes())
    rows = []
    def run(radius=3):
        return batch.run(tmp_path, tmp_path/"cache.db", radius, 1e-5, "fixture", rows.append)
    assert run() == {"geometry_only": 1}
    monkeypatch.setattr(batch, "REQUIRED", ("new_review",))
    assert run()["reused"] == 1
    assert rows[0]["theory_version"] != rows[1]["theory_version"]
    assert rows[1]["unmet_requirements"] == ["new_review"]
    assert rows[1]["material_tc_k"] is None
    assert run(4) == {"geometry_only": 1}
    monkeypatch.setattr(batch, "FILES", {"wvdm_sc/evidence.py": "changed"})
    with pytest.raises(ValueError, match="review"):
        run()


def test_bad_file_isolated(tmp_path, capsys):
    (tmp_path/"a.cif").write_text("invalid")
    (tmp_path/"b.cif").write_bytes(next(CIFS.glob("01*")).read_bytes())
    assert main(["structures", str(tmp_path), "--cache", str(tmp_path/"db"),
                 "--radius-a", "4", "--symprec-a", "1e-5", "--conditions", "test"]) == 1
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()]
    assert [r["status"] for r in rows] == ["unresolved", "geometry_only"]
    assert all(r["material_tc_k"] is None for r in rows)


def test_fetch_only_explicit_ids(tmp_path):
    s, _ = parse_cif(next(CIFS.glob("01*")).read_bytes())
    def search(**kwargs):
        assert kwargs["fields"] == ["material_id", "structure", "last_updated"]
        return [SimpleNamespace(material_id="mp-30", structure=s, last_updated="test")]
    api = SimpleNamespace(search=search)
    assert fetch(api, ["mp-30", "mp-149"], tmp_path/"mp", 2) == ["mp-149"]
    assert parse_cif((tmp_path/"mp/mp-30.cif").read_bytes())[0].composition == s.composition
    with pytest.raises(ValueError):
        fetch(api, ["../invalid"], tmp_path/"other", 1)

@pytest.mark.skipif("SC_AUDIT_CIFS" not in os.environ, reason="Optional external representation audit")
def test_audit_cells():
    files = sorted(Path(os.environ["SC_AUDIT_CIFS"]).rglob("*.cif"))
    assert len(files) == 26
    for path in files:
        cell, _ = parse_cif(path.read_bytes())
        check_representations(cell)
