"""JP01–10. Post-solve comparison only. Never imported by the material solver."""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re
import subprocess

from pymatgen.core import Composition, Structure

from scripts.check_shared_response import KB_EXACT, pi_bounds
from wvdm_sc.jarvis import read_source
from wvdm_sc.structures import _primitive

SUPPLEMENT = "98152ee085fbcd7ce179c8695e4e54615b996f9c0f6e76cb82f49fb7a881a686"
ROOT = Path(__file__).resolve().parent
PI_LO, PI_HI = pi_bounds()

# JP06. Manual review of the supplement's Notes, never a solver selection.
# These are flags for a separate stress test, not corrections of source data.
FLAGS = {
    18: "sample order in question",
    19: "fluorine in original structure",
    22: "relaxed structure differs",
    23: "original source inaccessible",
    26: "soft mode and off-stoichiometry",
    27: "original source unavailable",
    34: "experimental carbon deficiency",
    49: "original source inaccessible",
    53: "reported disorder",
    61: "inaccessible primary reference",
    64: "original study concerns another compound",
    66: "original source unavailable",
    74: "different tin structure",
    84: "original source unavailable",
    90: "original source unavailable",
}


@dataclass(frozen=True)
class Entry:
    page: int
    material: str
    formula: str
    group: int
    category: str
    confirmed: bool
    energy_mev: Q
    weight: Q
    target: tuple | None


def parse_page(page, raw):
    text = "\n".join(" ".join(line.split()) for line in raw.splitlines() if line.strip())

    def find(pattern):
        found = re.findall(pattern, text, re.MULTILINE)
        if len(found) != 1:
            raise ValueError(f"Unexpected field on page {page}: {pattern}")
        return found[0]

    formula = find(rf"^7\.{page-17} (.+)$").replace(" ", "")
    material, coupling = find(r"^MC3D entry (mc3d-\d+) λ ([0-9.]+)$")
    energy = find(r"ωlog\s*\[meV\] ([0-9.]+)$")
    group = find(r"^Space group .*?\((\d+)\)")
    category = find(r"^Category (\S+)$")
    confirmed = bool(re.search(r"(?im)^Structure confirmed true\b", text))
    target = None
    if category == "known-exp-structure":
        exp = find(r"Experimental Tc\s*\[K\] (\S+)(?: \[[^\n]+\])?$")
        if exp != "-":
            values = [Q(v) for v in exp.split("-")]
            if len(values) > 2 or not 0 <= values[0] <= values[-1]:
                raise ValueError(f"Bad temperature interval on page {page}")
            target = (values[0], values[-1])
    if not 1 <= int(group) <= 230 or Q(coupling) <= 0 or Q(energy) <= 0:
        raise ValueError(f"Bad phase or moment on page {page}")
    return Entry(page, material, formula, int(group), category, confirmed,
                 Q(energy), Q(coupling), target)


def dataset(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != SUPPLEMENT:
        raise ValueError("Unreviewed supplement or source revision")
    text = subprocess.run(["pdftotext", "-layout", "-", "-"], input=raw,
                          stdout=subprocess.PIPE, check=True).stdout.decode()
    pages = text.split("\f")
    records = [parse_page(p, pages[p-1]) for p in range(18, 268)]
    if (len({r.material for r in records}) != 250 or records[48-18].formula != "MgB2"
            or records[48-18].material != "mc3d-71925"):
        raise ValueError("Unexpected or duplicate MC3D identifier")
    return records


def ratio(a, b, delta):
    """JP01. Bound every positive Matsubara lag with exact source decimals."""
    t, u = a.target[1]+delta, b.target[0]-delta
    if not 0 < t < u:
        return None
    first = (1+(2*PI_LO*KB_EXACT*u/b.energy_mev)**2) / (
             1+(2*PI_HI*KB_EXACT*t/a.energy_mev)**2)
    last = (u*a.energy_mev/(t*b.energy_mev))**2
    return a.weight/b.weight * min(first, last)


def partition(records, delta):
    """JP02. Find disjoint chains, then verify every pair in every chain."""
    if delta < 0:
        raise ValueError("Negative enlargement")
    by_page = {r.page: r for r in records}
    if len(by_page) != len(records):
        raise ValueError("Duplicate page")
    edges = {x: {} for x in by_page}
    for a in records:
        for b in records:
            bound = ratio(a, b, delta)
            if bound and bound > 1:
                edges[a.page][b.page] = bound

    chains = cover(edges)
    return dict(expansion_k=delta, count=len(records),
                conflicting_pairs=sum(map(len, edges.values())),
                minimum_misses=len(records)-len(chains),
                disjoint_chains=[dict(pages=p, minimum_ratio_ppm=int(10**6*min(
                    edges[x][y] for x, y in combinations(p, 2)))) for p in chains if len(p)>1])


def cover(edges):
    """JP02. Match vertices, then verify complete chains independently."""
    left_of = {}

    def augment(x, visited):
        for y in edges[x]:
            if y not in visited:
                visited.add(y)
                if y not in left_of or augment(left_of[y], visited):
                    left_of[y] = x
                    return True
        return False

    for x in edges:
        augment(x, set())
    right_of = {x: y for y, x in left_of.items()}
    chains = []
    for start in sorted(edges.keys()-left_of.keys()):
        path = [start]
        while path[-1] in right_of:
            path.append(right_of[path[-1]])
        # Positive certificates do not rely on optimality of the matching.
        if any(j not in edges[i] for i, j in combinations(path, 2)):
            raise ArithmeticError("Failed transitivity check")
        chains.append(path)
    if sorted(x for path in chains for x in path) != sorted(edges):
        raise ArithmeticError("Incomplete chain partition")
    return chains


def score_bounds(targets, steps):
    """JP08. Staircase lower sums. No fit or point imputation for ranges."""
    n = len(targets)
    center = sum(lo+hi for lo, hi in targets)/Q(2*n)
    total = sum(max((y-center)**2 for y in interval) for interval in targets)
    last = l1 = l2 = Q(0)
    for d, count in steps:
        if not last < d or not 0 < count <= n:
            raise ValueError("Invalid lower sum")
        l1 += count*(d-last)
        l2 += count*(d*d-last*last)
        last = d
    return dict(n=n, mae_floor_microkelvin=int(10**6*l1/n),
                r2_ceiling_ppm=10**6-int(10**6*l2/total) if total else None,
                sse_floor_k2=str(l2), sst_ceiling_k2=str(total))


def windows(records, eta):
    """JP09. Verify at each edge's last passing centikelvin, including ties."""
    if not 0 <= eta < 1:
        raise ValueError("Invalid relative radius")
    threshold = (1+eta)/(1-eta)
    spans = {}
    for a in records:
        for b in records:
            gap = b.target[0]-a.target[1]
            if gap <= 0 or ratio(a, b, 0) <= threshold:
                continue
            lo, hi = 0, int(50*gap)+1
            while lo+1 < hi:
                mid = (lo+hi)//2
                r = ratio(a, b, Q(mid, 100))
                if r and r > threshold:
                    lo = mid
                else:
                    hi = mid
            if lo:
                spans[a.page, b.page] = lo
    return spans


def envelope(records, spans):
    steps = []
    for d in sorted(set(spans.values())):
        edges = {r.page: set() for r in records}
        for (i, j), width in spans.items():
            if width >= d:
                edges[i].add(j)
        steps.append((Q(d, 100), len(records)-len(cover(edges))))
    return score_bounds([r.target for r in records], steps)


def scores(records):
    """JP10. Rebuild all chains and the reference variance after each deletion."""
    spans = windows(records, Q(0))
    deleted = {}
    for omit in records:
        retained = [r for r in records if r != omit]
        subgraph = {pair: d for pair, d in spans.items() if omit.page not in pair}
        deleted[omit.page] = envelope(retained, subgraph)["r2_ceiling_ppm"]
    return dict(fixed=envelope(records, spans),
                ten_percent=envelope(records, windows(records, Q(1, 10))),
                single_deletion_max_r2_ppm=max(deleted.values()),
                without_page_48_r2_ppm=deleted[48])


def jarvis_scores():
    """JP09. Use only the largest single JV17 witness per representation."""
    frozen = json.loads((ROOT/"shared_response.json").read_text())
    valid = {r["jid"] for r in frozen["rows"] if "checks" in r}
    with (ROOT/"jarvis_targets.csv").open() as file:
        targets = {r["jid"]: (Q(r["reference_k"]),)*2 for r in csv.DictReader(file)
                   if r["jid"] in valid}
    if set(targets) != valid:
        raise ValueError("Missing JARVIS reference")
    bounds = {}
    for kind in ("grid", "pole", "either"):
        width = max(r["tests"][kind]["window_k"] for r in frozen["contradictions"]
                    if kind in r["tests"] and r["lower_target"] in valid
                    and r["higher_target"] in valid)
        bounds[kind] = score_bounds(list(targets.values()), [(Q(width), 1)] if width else [])
    return bounds


def worst_pair(records):
    """JP05. Largest certified integer miss over the supplied intervals."""
    best = None
    for a in records:
        for b in records:
            d = best["expansion_k"]+1 if best else 0
            while (r := ratio(a, b, d)) and r > 1:
                best = dict(pages=[a.page, b.page], expansion_k=d, ratio_floor_ppm=int(r*10**6))
                d += 1
    return best


def phase_links(records, bulk):
    """JP04. A lookup key cannot certify a low-temperature phase."""
    frozen = json.loads((ROOT/"static_scan.json").read_text())
    subset = [r for r in frozen["rows"] if r["temperature_k"] == "10"
              and set(r["witnesses"]) == {"grid", "pole"}]
    inputs = {r["jid"]: r for r in read_source(bulk, "3D")}
    results = []
    for r in subset:
        match = dict(jid=r["jid"], dimension=r["dimension"], candidates=[])
        results.append(match)
        if r["dimension"] != "3D":
            match["status"] = "different_dimension"
            continue
        a = inputs[r["jid"]]["atoms"]
        cell = Structure(a["lattice_mat"], a["elements"], a["coords"],
                         coords_are_cartesian=a["cartesian"])
        checks = [_primitive(cell, tol) for tol in (1e-5, 1e-6)]
        match.update(formula=cell.composition.reduced_formula,
                     symmetry=[[len(c), g] for c, g in checks])
        if match["symmetry"][0] != match["symmetry"][1]:
            match["status"] = "symmetry_sensitive"
            continue
        for entry in records:
            if (entry.group == checks[0][1] and
                    Composition(entry.formula).reduced_composition == cell.composition.reduced_composition):
                match["candidates"].append(dict(page=entry.page, id=entry.material,
                                                source_category=entry.category))
        match["status"] = "possible_link" if match["candidates"] else "no_link"
    return results


def audit(records, bulk):
    tagged = [r for r in records if r.category == "known-exp-structure"]
    positive = [r for r in tagged if r.target and r.target[0] > 0]
    if (len(tagged), len(positive), sum(r.confirmed for r in positive)) != (82, 69, 27):
        raise ValueError("Check the extracted categories, intervals and structure flags")
    # Keep the supplement as printed. A second scenario tests the published
    # calorimetry observation without changing any phonon input.
    disputed = [r for r in positive if r.material == "mc3d-15473"]
    if (len(disputed) != 1 or disputed[0].formula != "YB2C2" or
            disputed[0].target != (Q("3.6"), Q("3.6"))):
        raise ValueError("Unexpected identity or disputed reference")
    corrected = [replace(r, target=(Q(1), Q(1))) if r == disputed[0] else r for r in positive]
    groups = dict(as_printed=positive, calorimetry=corrected,
                  confirmed=[r for r in positive if r.confirmed])
    confirmed = groups["confirmed"]
    if not FLAGS.keys() <= {r.page for r in confirmed}:
        raise ValueError("Changed source note coverage")
    reviewed = [r for r in confirmed if r.page not in FLAGS]
    groups["note_review"] = reviewed
    deletion = {}
    for d in (0, 1, 2, 5):
        deletion[str(d)] = min(partition([r for r in reviewed if r != omit], d)["minimum_misses"]
                               for omit in reviewed)
    return dict(review_flags=FLAGS, single_deletion_minimum=deletion,
                supplement_sha256=SUPPLEMENT, posthoc=True, material_tc_k=None,
                total=len(records), source_categories=dict(Counter(r.category for r in records)),
                missing=sum(r.target is None for r in tagged),
                includes_zero=sum(r.target is not None and r.target[0] == 0 for r in tagged),
                intervals={k: [partition(v, d) for d in (0, 1, 2, 5)] for k, v in groups.items()},
                score_bounds={k: scores(v) for k, v in groups.items()},
                jarvis_single_pair=jarvis_scores(),
                worst_witness={k: worst_pair(v) for k, v in groups.items()},
                lookup_only=phase_links(records, bulk))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("supplement", type=Path)
    parser.add_argument("bulk", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(dataset(args.supplement), args.bulk), indent=2, allow_nan=False))
