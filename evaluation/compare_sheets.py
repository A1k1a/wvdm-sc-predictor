"""WB06 and WB11. Join saved runs after solving, never in the material solver."""
import argparse
import csv
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import sys

from wvdm_sc.weak import row_ceiling

ROOT = Path(__file__).resolve().parent
MEV_PER_THZ = Q("6.62607015e-34")*10**15/Q("1.602176634e-19")
# WB11. Conditional tests of the displayed frequency ranges only.
PLOTS_THZ = {"FeSe (Layered chalcogenide)": Q(400*100*299792458, 10**12),
             "YBCO (YBa2Cu3O7 ruler)": 80/MEV_PER_THZ}
PRESSURE = {"H3S (200 GPa covalent hydride)": (172, 184)}


def by_name(rows):
    result = {r["system"]: r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Duplicate identifier")
    return result


def midpoint(block):
    low, high = block["lower_k"], block["upper_k"]
    if (block["modes"] != 1024 or not 0 < low <= high or not math.isfinite(high)
            or high-low > .005):
        raise ValueError("Unexpected crossing bracket")
    return (low+high)/2


def detail(name, case, lo, hi):
    if "unresolved" in case or [b["modes"] for b in case["screened"]] != [128, 256, 512, 1024]:
        raise ValueError("Unresolved or incomplete screened run")
    point = midpoint(case["screened"][-1])
    common = midpoint(case["common_phi"]) if case["bands"] > 1 else point
    return dict(system=name, case=case["name"], bands=case["bands"],
                comparison_low_k=float(lo), comparison_high_k=float(hi),
                phonons_k=round(midpoint(case["phonons"]), 4), screened_k=round(point, 4),
                loop_k=round(midpoint(case["loop"]), 4), common_phi_k=round(common, 4),
                abs_error_to_low_k=round(abs(point-float(lo)), 4),
                abs_error_to_high_k=round(abs(point-float(hi)), 4), material_tc_k=None)


def table(bands, poles, labels, *, details=False):
    if bands["theory_version"] != poles["theory_version"]:
        raise ValueError("Mismatched snapshots")
    labels, registry, single = by_name(labels), by_name(bands["systems"]), by_name(poles["systems"])
    if not labels.keys() == registry.keys() == single.keys() or len(labels) != 21:
        raise ValueError("Incomplete evaluation")
    for name, item in registry.items():
        reference = Q(labels[name]["historical_tc_k"])
        if (reference < 0 or item["material_tc_k"] is not None
                or single[name]["material_tc_k"] is not None):
            raise ValueError("Invalid reference or promoted result")
        ref = PRESSURE.get(name, (reference, reference))
        cases = single[name]["cases"]
        if len(cases) > 1 or cases and cases[0]["runs"][-1]["modes"] != 8192:
            raise ValueError("Ambiguous comparison")
        pole = cases[0]["runs"][-1]["conventional"] if cases else None
        limits = item["phonon_scale_limits"]
        lo, hi = ref
        row = dict(system=name, historical_k=float(reference),
                   known_pressure_mismatch=name in PRESSURE, comparison_low_k=float(lo),
                   comparison_high_k=float(hi), unscreened_old_pole_k=None if not pole else
                   round(pole["pair_scale_k"], 4), screened_cases=len(item["cases"]),
                   screened_min_k=None, screened_max_k=None,
                   excluded_k_per_thz=None, required_rms_above_mev=None,
                   plot_assumption_thz=None, necessary_max_row_lambda=None,
                   status=item["status"], material_tc_k=None)
        if limits:
            if [x["split"] for x in limits] != [8192, 32768]:
                raise ValueError("Unreviewed frequency certificate")
            ceiling = Q(limits[-1]["excluded_microkelvin_per_thz"], 10**6)
            row["excluded_k_per_thz"] = float(ceiling)
            if ref[0] > 0:
                row["required_rms_above_mev"] = int(ref[0]*MEV_PER_THZ/ceiling*1000)/1000
            if name in PLOTS_THZ:
                endpoint = PLOTS_THZ[name]
                row["plot_assumption_thz"] = float(endpoint)
                row["necessary_max_row_lambda"] = int(
                    10**6/row_ceiling(1, ref[0]/endpoint, 32768))/10**6
        names = [c["name"] for c in item["cases"]]
        if len(names) != len(set(names)) or item["status"] == "conditional" and not names:
            raise ValueError("Missing or duplicate screened case")
        if item["status"] == "conditional":
            runs = [detail(name, c, lo, hi) for c in item["cases"]]
            points = [r["screened_k"] for r in runs]
            row.update(screened_min_k=min(points), screened_max_k=max(points))
            if details:
                yield from runs
        if not details:
            yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true", help="One row per resolved screened case")
    args = parser.parse_args()
    with (ROOT/"labels.csv").open() as f:
        rows = list(table(json.loads((ROOT/"multiband.json").read_text()),
                          json.loads((ROOT/"frozen.json").read_text()), list(csv.DictReader(f)),
                          details=args.details))
    if not rows:
        raise SystemExit("No resolved cases")
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
