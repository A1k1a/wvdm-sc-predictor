import json

import pytest

from wvdm_sc.benchmarks import _resolve_data_file
from wvdm_sc.cli import main
from wvdm_sc.evidence import inventory
from wvdm_sc.validation_uq import get_all_measured_systems


def registry():
    return json.loads(_resolve_data_file("independent_inputs.json").read_text())


def test_coverage_and_cli(capsys):
    assert main(["materials"]) == 0
    report = json.loads(capsys.readouterr().out)
    assert set(report["systems"]) == {m.name for m in get_all_measured_systems()}
    assert report["coverage"] == {"partial": 4, "reference_only": 3, "missing": 14}
    assert all(row["material_tc_k"] is None for row in report["systems"].values())
    assert all(e["derived"] is None for row in report["systems"].values()
               for e in row["evidence"] if e["role"] == "reference_only")


def test_orbit_calculation_does_not_use_published_answer():
    data = registry()
    record = next(r for r in data["records"] if r["kind"] == "oscillations")
    record["values"][0]["published_ef_mev"] = 999
    rows = inventory(data)["systems"][record["system"]]["evidence"][0]["derived"]
    assert [round(r["derived_ef_mev"], 2) for r in rows] == [3.66, 5.38, 9.16, 18.74]
    assert rows[0]["kf_inv_angstrom"] == pytest.approx(.042698, rel=1e-5)


def test_units_and_reference_isolation():
    rows = inventory()["systems"]
    out = {e["kind"]: e for m in rows.values() for e in m["evidence"]}
    assert out["band_structure"]["derived"]["dos_per_ev_per_spin_per_formula"] == pytest.approx(.355)
    assert out["optical_fit"]["derived"] is None
    assert rows["La3Ni2O7 (15 GPa, I4/mmm)"]["status"] == "reference_only"
    energies = [e["derived"]["log_phonon_ev"] for m in rows.values()
                for e in m["evidence"] if e["kind"] == "phonons"]
    assert sorted(energies) == pytest.approx([.0247, .09286])


@pytest.mark.parametrize("fault", ["label", "source", "negative", "duplicate", "units"])
def test_reject_invalid_inputs(fault):
    data = registry()
    r = next(r for r in data["records"] if r["kind"] == "phonons")
    if fault == "label":
        r["values"]["exp_tc_k"] = 10
    elif fault == "source":
        r["locator"] = " "
    elif fault == "negative":
        r["values"]["lambda_ep"] = -1
    elif fault == "duplicate":
        data["records"].append(r)
    else:
        r["values"]["log_phonon_ev"] = r["values"].pop("log_phonon_mev")
    with pytest.raises(ValueError):
        inventory(data)
