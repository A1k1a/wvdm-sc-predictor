"""WP05. Join frozen output to archived targets after solving. No model imports."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def score(report, labels):
    names = [r["system"] for r in report["systems"]]
    if len(names) != len(set(names)) or set(names) != set(labels):
        raise ValueError("Expected exactly one row per target")
    rows = []
    for system in report["systems"]:
        name = system["system"]
        target = labels[name]
        if not math.isfinite(target) or target < 0 or len(system["cases"]) > 1:
            raise ValueError("Invalid target or multiple candidate inputs")
        row = dict(system=name, historical_tc_k=target, status=system["status"],
                   conventional_k=None, loop_k=None, delta_k=None,
                   conventional_abs_error_k=None, loop_abs_error_k=None)
        if system["cases"]:
            last = system["cases"][0]["runs"][-1]
            if last["modes"] != 8192:
                raise ValueError("Mismatched cutoff")
            if last["conventional"] is None or last["loop"] is None:
                row["status"] = "unresolved"
            else:
                for model in ("conventional", "loop"):
                    value = last[model]["pair_scale_k"]
                    if not math.isfinite(value) or value <= 0:
                        raise ValueError("Invalid scale")
                    row[model+"_k"] = value
                    row[model+"_abs_error_k"] = abs(value-target)
                row["delta_k"] = row["loop_k"]-row["conventional_k"]
        rows.append(row)
    covered = [r for r in rows if r["delta_k"] is not None]
    metrics = {model+"_mae_k": (math.fsum(r[model+"_abs_error_k"] for r in covered)
                               /len(covered) if covered else None)
               for model in ("conventional", "loop")}
    metrics.update(covered=len(covered), total=len(rows),
                   covered_zero_controls=sum(r["historical_tc_k"] == 0 for r in covered))
    return rows, metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    frozen = json.loads(args.report.read_text())
    with (ROOT/"evaluation/labels.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    labels = {r["system"]: float(r["historical_tc_k"]) for r in records}
    if len(labels) != len(records) or len(labels) != 21:
        raise ValueError("Incomplete or duplicate historical labels")
    rows, metrics = score(frozen, labels)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    print(json.dumps(metrics, allow_nan=False), file=sys.stderr)
