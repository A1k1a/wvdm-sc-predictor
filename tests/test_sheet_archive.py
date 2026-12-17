"""WB06 and WB11. Check post-solve joins, input coverage and resolution."""
import csv
import json

import pytest

from evaluation.compare_sheets import ROOT, table
from wvdm_sc.batch import theory_version
from wvdm_sc.evidence import inventory
from wvdm_sc.sheet_inputs import cases


def records(path):
    with (ROOT/path).open() as src:
        return list(csv.DictReader(src))


def inputs():
    return (json.loads((ROOT/"multiband.json").read_text()),
            json.loads((ROOT/"frozen.json").read_text()), records("labels.csv"))


def test_archived_sheets_and_virtual_exchange():
    bands, poles, labels = inputs()
    virtual = json.loads((ROOT/"virtual_exchange.json").read_text())
    assert virtual["theory_version"] == bands["theory_version"] == theory_version()
    assert virtual["wvdm_exchange_ev"] is bands["wvdm_exchange_ev"] is None
    assert virtual["material_tc_k"] is None
    assert virtual["synthetic_doublets"]["second_order_spin_ratio"] == "5"
    rows = list(table(bands, poles, labels))
    runs = list(table(bands, poles, labels, details=True))
    for data, file in [(rows, "sheet_comparison.csv"), (runs, "sheet_cases.csv")]:
        assert records(file) == [{k: "" if v is None else str(v) for k, v in r.items()}
                                 for r in data]
        assert all(r["material_tc_k"] is None for r in data)
    assert len(rows) == 21 and len(runs) == 16
    assert sum(r["excluded_k_per_thz"] is not None for r in rows) == 11
    assert sum(r["unscreened_old_pole_k"] is not None for r in rows) == 9
    assert sum(r["screened_min_k"] is not None for r in rows) == 3
    assert all(r["required_rms_above_mev"] is None for r in rows if not r["historical_k"])
    h, = [r for r in rows if r["known_pressure_mismatch"]]
    assert h["system"].startswith("H3S")
    assert (h["historical_k"], h["comparison_low_k"], h["comparison_high_k"]) == (203, 172, 184)
    systems = inventory()["systems"]
    for system in bands["systems"]:
        assert [c["name"] for c in system["cases"]] == [
            key for key, _ in cases(systems[system["system"]]["evidence"])]
        for case in system["cases"]:
            x, y = case["screened"][-2:]
            assert abs(x["lower_k"]+x["upper_k"]-y["lower_k"]-y["upper_k"])/2 < .01
            for edge in ("lower_k", "upper_k"):
                assert case["loop"][edge] == y[edge]
            assert all(r["max_normal_residual"] < 1e-11 and r["max_eigen_residual"] < 1e-9
                       for r in case["screened"])


def test_reject_unmatched_archive_and_bad_brackets():
    bands, poles, labels = inputs()
    with pytest.raises(ValueError, match="snapshots"):
        list(table(bands, dict(poles, theory_version="other"), labels))
    with pytest.raises(ValueError, match="Incomplete"):
        list(table(bands, poles, labels[:-1]))
    with pytest.raises(ValueError, match="Duplicate"):
        list(table(bands, poles, labels+[labels[0]]))
    entry = next(r for r in bands["systems"] if r["cases"])
    entry["cases"].append(entry["cases"][0])
    with pytest.raises(ValueError, match="duplicate"):
        list(table(bands, poles, labels))
    entry["cases"].pop()
    entry["cases"][0]["screened"][-1]["upper_k"] = float("nan")
    with pytest.raises(ValueError, match="bracket"):
        list(table(bands, poles, labels, details=True))
