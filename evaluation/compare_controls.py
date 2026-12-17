"""WG06 and WN04. Join the two frozen controls after solving."""
import csv
import json
import math
from statistics import mean
import sys

from .compare_sheets import ROOT, PRESSURE, by_name, midpoint
from wvdm_sc.batch import theory_version
from wvdm_sc.density import ARMS, inputs
from wvdm_sc.evidence import inventory
from wvdm_sc.source_spectrum import DIGEST, HS, MG, NB


def last(row):
    if "unresolved" in row:
        raise ValueError("Unresolved control")
    grid = row["compressed"]
    if [(r["panels"], r["span"]) for r in grid] != [
            (16, 64), (32, 64), (32, 256), (64, 256), (64, 1024), (96, 1024)]:
        raise ValueError("Incomplete refinement")
    for r in grid:
        if not (0 < r["lower_k"] < r["upper_k"] < math.inf and
                r["at_low"] >= 1 > r["at_high"] and r["max_eigen_residual"] < 1e-9 and
                r["max_normal_residual"] < 1e-11):
            raise ValueError("Invalid sign bracket")
    return (grid[-1]["lower_k"]+grid[-1]["upper_k"])/2


def secondary(source):
    if (source["system"] != NB or source["material_tc_k"] is not None or
            source["sha256"] != DIGEST):
        raise ValueError("Unreviewed spectrum")
    result = {}
    for r in source["cases"]:
        b = r["runs"][-1]
        if b["cells"] != 32 or b["splits"] != 2 or r["case"] in result:
            raise ValueError("Invalid spectrum refinement")
        result[r["case"]] = midpoint(b)
    other = source["other_poles"]
    if (set(result) != {"dispersive", "flat", "pole", "flat_pole", "loop", "no_static", "frame"}
            or [(c["system"], c["name"]) for c in other] != [
                (MG, "isotropic"), (HS, "full"), (HS, "half")]
            or any(c["material_tc_k"] is not None or "unresolved" in c for c in other)):
        raise ValueError("Incomplete spectrum comparison")
    return {NB: (result["dispersive"], result["flat"], result["pole"]),
            MG: (None, None, midpoint(other[0]["screened"][-1])),
            HS: (None, None, midpoint(other[1]["screened"][-1]),
                 midpoint(other[2]["screened"][-1]))}


def table(gas, source, labels):
    if not gas["theory_version"] == source["theory_version"] == theory_version():
        raise ValueError("Mismatched snapshots")
    systems, refs = by_name(gas["systems"]), by_name(list(labels))
    expected = inventory()["systems"]
    if not refs.keys() == systems.keys() == expected.keys() or len(systems) != 21:
        raise ValueError("Incomplete coverage")
    rpa = secondary(source)
    for name, item in systems.items():
        reference = float(refs[name]["historical_tc_k"])
        if not 0 <= reference < math.inf or item["material_tc_k"] is not None:
            raise ValueError("Invalid reference or promoted result")
        lo, hi = PRESSURE.get(name, (reference, reference))
        cases = item["cases"]
        wanted = list(inputs(expected[name]["evidence"]))
        if [(c["source"], c["pole"]) for c in cases] != [(k, v) for k, v, _ in wanted]:
            raise ValueError("Missing or ambiguous phonons")
        record = dict(system=name, historical_k=reference, comparison_low_k=lo,
                      comparison_high_k=hi, source=cases[0]["source"] if cases else None)
        for key in (*ARMS, "gwpt_point", "curve", "flat_curve", "rpa_pole", "rpa_pole_half"):
            record[key+"_k"] = None
        for c in cases:
            rows = c["controls"]
            if ([r["arm"] for r in rows] != list(ARMS)
                    or rows[-1]["compressed"][-1]["modes"] != rows[-2]["compressed"][-1]["modes"]):
                raise ValueError("Unmatched gas arms")
            values = {r["arm"]+"_k": last(r) for r in rows}
            if c["source"] == "bkbo_gwpt":
                record["gwpt_point_k"] = values["point_k"]
            else:
                record.update(values)
        for key, value in zip(("curve", "flat_curve", "rpa_pole", "rpa_pole_half"), rpa.get(name, ())):
            record[key+"_k"] = value
        for arm in ("point", "ring"):
            for edge, label in (("historical", reference), ("low", lo), ("high", hi)):
                value = record[arm+"_k"]
                record[f"{arm}_abs_error_{edge}_k"] = abs(value-label) if cases else None
        record["material_tc_k"] = None
        yield {k: round(v, 9) if isinstance(v, float) else v for k, v in record.items()}


def summary(rows):
    covered = [r for r in rows if r["point_k"] is not None]
    errors = {key: mean(r[key] for r in covered) for key in rows[0] if "_abs_error_" in key}
    return dict(covered=len(covered), total=len(rows),
                max_ring_shift_k=max(abs(r["boost_k"]-r["ring_k"]) for r in covered),
                subset_mae_k=errors)


def main():
    with (ROOT/"labels.csv").open() as stream:
        rows = list(table(json.loads((ROOT/"density_control.json").read_text()),
                          json.loads((ROOT/"source_spectrum.json").read_text()),
                          csv.DictReader(stream)))
    writer = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    print(json.dumps(summary(rows)), file=sys.stderr)


if __name__ == "__main__":
    main()
