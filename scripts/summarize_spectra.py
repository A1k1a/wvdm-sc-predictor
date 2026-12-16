"""JV11. Export deterministic per-record diagnostics without source arrays or labels."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys


def export(data, stream):
    names = ("grid", "single_pole")
    fields = ["jid", "dimension", "formula", "pressure", "status", "material_tc_k",
              "coupling_ratio", "log_energy_ratio"]
    values = ["lower_k", "upper_k", "moment_ceiling_k", "max_filter_shift_k",
              "largest_block", "width_met"]
    queries = [f"at_{t:g}K" for t in data["temperatures_k"]]
    if len(queries) != len(set(queries)):
        raise ValueError("Ambiguous query labels")
    fields += [name+"_"+col for name in names for col in values+queries]
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    summary = {k: v for k, v in data.items() if k != "rows"}
    counts = {q: Counter() for q in queries}
    for row in data["rows"]:
        if row["material_tc_k"] is not None:
            raise ValueError("Unexpected material estimate")
        record = {k: row[k] for k in fields[:6]}
        if row["status"] == "conditional":
            for key, ratio in (row["grid_over_source"] or {}).items():
                record[key+"_ratio"] = ratio
            for name in names:
                case = row[name]
                if case is None:
                    continue
                for col in values:
                    record[name+"_"+col] = case[col]
                for query, answer in zip(queries, case["queries"], strict=True):
                    record[name+"_"+query] = answer
            for query in queries:
                counts[query]["/".join(record.get(n+"_"+query, "missing") for n in names)] += 1
        writer.writerow(record)
    summary["grid_vs_single_pole"] = counts
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("scan", type=Path)
    args = parser.parse_args()
    metadata = export(json.loads(args.scan.read_text()), sys.stdout)
    print(json.dumps(metadata, indent=2, allow_nan=False), file=sys.stderr)
