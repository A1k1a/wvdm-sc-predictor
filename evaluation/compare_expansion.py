"""WX14–17. Compare frozen cases at independent reference temperatures only."""
import csv
from fractions import Fraction as Q
import json
from math import ceil, isfinite, pi
from statistics import mean
import sys

from .all_controls import read
from .compare_sheets import ROOT, MEV_PER_THZ, PLOTS_THZ, by_name
from wvdm_sc.batch import theory_version
from wvdm_sc.evidence import inventory
from wvdm_sc.expanded_screening import ORDERS, project
from wvdm_sc.frequency_blocks import evaluate
from wvdm_sc.noble import DIGEST
from wvdm_sc.sheet_inputs import _one
from wvdm_sc.spectrum import KB
from wvdm_sc.weak import row_ceiling


def upper(lam, t, mev, split):
    """Drop all repulsion and even the positive normal mass correction."""
    lam, t, mev = (Q(str(v)) for v in (lam, t, mev))
    if min(lam, t, mev) <= 0:
        raise ValueError("Positive spectrum and reference required")
    return lam + row_ceiling(lam, t*MEV_PER_THZ/mev, split)


def outward(value):
    return ceil(value*10**8)/10**8


def necessary(lam, t, split=8192):
    if lam >= 1:
        return None
    lo, hi = 0, 1
    for _ in range(64):
        if upper(lam, t, Q(hi, 1000), split) >= 1:
            break
        lo, hi = hi, 2*hi
    else:
        raise ArithmeticError("No finite comparison scale")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if upper(lam, t, Q(mid, 1000), split) < 1:
            lo = mid
        else:
            hi = mid
    if lo and upper(lam, t, Q(lo, 1000), 32768) >= 1:
        raise ArithmeticError("RMS exclusion did not survive independent tail split")
    return lo/1000 if lo else None


def midpoint(case):
    if ("unresolved" in case or
            [(r["panels"], r["span"]) for r in case["runs"]] != list(ORDERS)):
        raise ValueError("Incomplete calculation")
    for r in case["runs"]:
        if not (0 < r["lower_k"] < r["upper_k"] and isfinite(r["upper_k"])
                and r["at_low"] >= 1 > r["at_high"]
                and r["upper_k"]/r["lower_k"]-1 <= 1e-5
                and 0 <= r["max_eigen_residual"] < 1e-9
                and 0 <= r["max_normal_residual"] < 1e-11):
            raise ValueError("Missing sign bracket")
    return (r["lower_k"]+r["upper_k"])/2


def probe(case, t):
    """Use the same grid across all four charge prescriptions."""
    v = case["pole"]
    m = max(2, ceil(1024*v["log_phonon_mev"]/(2*pi*KB*t)))
    vals = []
    for mu, factor in ((case["point_mu"], 1.), (case["envelope_mu"], 1.),
                       (0., 1.), (case["envelope_mu"], 7/80)):
        pole = dict(v, lambda_ep=v["lambda_ep"]*factor)
        band = _one(case["halfwidth_mev"], pole, mu)
        vals.append(evaluate(band, t, m, 96)[0])
    if not vals[0] <= vals[1]+1e-10 <= vals[2]+2e-10:
        raise ArithmeticError("Projected repulsion order failed")
    return [round(x, 8) for x in vals]


def rows(report, references):
    if report["theory_version"] != theory_version() or report["elemental_pdf_sha256"] != DIGEST:
        raise ValueError("Unmatched sources")
    systems, refs = by_name(report["systems"]), by_name(references)
    registry = inventory()["systems"]
    if report["wvdm_spin_exchange_ev"] is not None:
        raise ValueError("Unexpected physical exchange")
    upstream = {}
    for key in ("density_control", "noble_control"):
        archive = json.loads((ROOT/(key+".json")).read_text())
        if archive["theory_version"] != report["theory_version"]:
            raise ValueError("Stale input comparison")
        for name, record in by_name(archive["systems"]).items():
            if record["cases"]:
                if name in upstream:
                    raise ValueError("Ambiguous pole reference")
                upstream[name] = [(r["source"], r["pole"]) for r in record["cases"]]
    if not systems.keys() == refs.keys() == registry.keys() or len(refs) != 21:
        raise ValueError("Incomplete evaluation")
    for name, ref in refs.items():
        entry = systems[name]
        cases = entry["cases"]
        expected = [] if ref["source"] is None else [
            "table" if ref["source"] == "table_with_curve_frequency" else ref["source"]]
        if ref["alternative"]:
            expected.append(ref["alternative"])
        if ([c["source"] for c in cases] != expected or entry["material_tc_k"] is not None or
                entry["status"] != ("conditional" if cases else "missing_inputs")):
            raise ValueError("Ambiguous or promoted run")
        if [(c["source"], c["pole"]) for c in cases] != upstream.get(name, []):
            raise ValueError("Mismatched phonon source")
        if cases:
            cell, = [r["values"] for r in registry[name]["evidence"] if r["kind"] == "valence_cell"]
            parameters = project(cell)
            for case in cases:
                if any(abs(case[k]/v-1) > 1e-10 or not isfinite(case[k]) for k, v in
                       parameters.items() if k != "quadrature_error"):
                    raise ValueError("Inconsistent static projection")
        row = dict(system=name, historical_k=ref["historical_k"],
                   comparison_low_k=ref["comparison_low_k"], comparison_high_k=ref["comparison_high_k"],
                   status=entry["status"], source=ref["source"], boosted_point_k=ref["boost_k"],
                   envelope_k=None, no_repulsion_k=None, alternative=ref["alternative"],
                   alternative_envelope_k=None, alternative_no_repulsion_k=None,
                   material_tc_k=None)
        for idx, case in enumerate(cases):
            for key in ("envelope", "no_repulsion"):
                row[("alternative_" if idx else "")+key+"_k"] = midpoint(case[key])
        yield row


def tests_at_references(report, comparisons):
    systems = by_name(report["systems"])
    registry = inventory()["systems"]
    for item in comparisons:
        name = item["system"]
        for t in sorted({item["comparison_low_k"], item["comparison_high_k"]}):
            if t <= 0:
                continue
            for case in systems[name]["cases"]:
                v = case["pole"]
                lam = v["lambda_ep"]
                point, envelope, none, both = probe(case, t)
                plot = PLOTS_THZ.get(name)
                yield dict(system=name, reference_k=t, source=case["source"],
                           lambda_assumption=lam, point=point, envelope=envelope,
                           no_repulsion=none, envelope_both_vertices=both,
                           pole_upper=outward(upper(lam, t, v["log_phonon_mev"], 32768)),
                           plot_upper=outward(upper(lam, t, plot*MEV_PER_THZ, 32768)) if plot else None,
                           rms_required_above_mev=necessary(lam, t))
            for r in registry[name]["evidence"]:
                if r["kind"] == "rigid_band_estimate":
                    lam = r["values"]["lambda_upper_estimate"]
                    yield dict(system=name, reference_k=t, source=r["kind"],
                               lambda_assumption=lam, rms_required_above_mev=necessary(lam, t))


def scores(comparisons):
    eligible = [r for r in comparisons if r["envelope_k"] is not None]
    positive = [r for r in eligible if r["historical_k"] > 0]
    return {name: dict(n=len(group), **{
        ref: {arm: mean(abs(r[arm]-r[ref]) for r in group)
              for arm in ("boosted_point_k", "envelope_k", "no_repulsion_k")}
        for ref in ("historical_k", "comparison_low_k", "comparison_high_k")})
        for name, group in (("covered", eligible), ("positive", positive))}


def main():
    data = json.loads((ROOT/"expanded_screening.json").read_text())
    comparisons = list(rows(data, read()))
    results = list(tests_at_references(data, comparisons))
    for filename, records in (("expanded_comparison.csv", comparisons),
                              ("expansion_bounds.csv", results)):
        with (ROOT/filename).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    print(json.dumps(scores(comparisons)), file=sys.stderr)


if __name__ == "__main__":
    main()
