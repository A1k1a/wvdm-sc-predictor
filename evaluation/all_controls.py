"""WG06, WG12–13. All historical rows, common positive inputs and two noble tests."""
import csv
import json
import math
from statistics import mean
import sys

from .compare_controls import ROOT, ARMS, last, table
from .compare_sheets import by_name
from wvdm_sc.evidence import inventory
from wvdm_sc.noble import DIGEST, PANELS


def joined(gas, source, noble, labels):
    if (gas["theory_version"] != noble["theory_version"] or noble["sha256"] != DIGEST
            or by_name(noble["systems"]).keys() != PANELS.keys()):
        raise ValueError("Unreviewed elemental controls")
    elements = by_name(noble["systems"])
    registry = inventory()["systems"]
    for row in table(gas, source, labels):
        name = row["system"]
        result = {k: row[k] for k in ("system", "historical_k", "comparison_low_k",
                                       "comparison_high_k", "source")}
        for arm in ARMS:
            result[arm+"_k"] = row[arm+"_k"]
        result.update(alternative=None, alternative_point_k=None)
        if row["gwpt_point_k"] is not None:
            result.update(alternative="bkbo_gwpt", alternative_point_k=row["gwpt_point_k"])
        if name in elements:
            entry = elements[name]
            cases = entry["cases"]
            if (entry["material_tc_k"] is not None or row["source"] is not None or
                    [c["source"] for c in cases] != ["table", "curve"]):
                raise ValueError("Ambiguous elemental sources")
            coupling, = [r["values"]["lambda_ep"] for r in registry[name]["evidence"]
                         if r["kind"] == "total_coupling"]
            curve = entry["moments"][-1]
            for c, expected in zip(cases, (coupling, curve["lambda_ep"]), strict=True):
                if (c["pole"] != dict(lambda_ep=expected, log_phonon_mev=curve["log_phonon_mev"])
                        or [r["arm"] for r in c["controls"]] != list(ARMS)):
                    raise ValueError("Unmatched elemental inputs")
                values = {r["arm"]+"_k": last(r) for r in c["controls"]}
                if c["source"] == "table":
                    result.update(source="table_with_curve_frequency", **values)
                else:
                    result.update(alternative="curve", alternative_point_k=values["point_k"])
        result["status"] = "conditional" if result["source"] else "missing_inputs"
        result["material_tc_k"] = None
        yield result


def read():
    def archive(key):
        return json.loads((ROOT/(key+".json")).read_text())
    with (ROOT/"labels.csv").open() as stream:
        return list(joined(archive("density_control"), archive("source_spectrum"),
                           archive("noble_control"), csv.DictReader(stream)))


def errors(rows):
    available = [r for r in rows if r["point_k"] is not None]
    if not available or any(not math.isfinite(r["point_k"]) for r in available):
        raise ValueError("No finite aggregate")
    return dict(n=len(available), **{key: mean(abs(r[key]-r["point_k"]) for r in available)
               for key in ("historical_k", "comparison_low_k", "comparison_high_k")})


if __name__ == "__main__":
    rows = read()
    writer = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    print(json.dumps({"covered_mae_k": errors(rows),
                      "positive_only_mae_k": errors([r for r in rows if r["historical_k"] > 0])}),
          file=sys.stderr)
