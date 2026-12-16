"""JV11–17. Post-solve falsification only. Never imported by the predictor."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, product
import json
import math
from pathlib import Path

import numpy as np
from pymatgen.core import Structure

from wvdm_sc.jarvis import measure, read_source
from wvdm_sc.spectrum import KB, _matrix, _trial, eigen_bounds, shift_norm
from wvdm_sc.structures import _primitive

ROOT = Path(__file__).resolve().parents[1]
J = 64
UNIT = 10**12
KB_EXACT = Q("1.380649e-23")*1000/Q("1.602176634e-19")


def _atan_bounds(n):
    terms = [Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(11)]
    return sum(terms[:-1]), sum(terms)


def pi_bounds():
    a, b = _atan_bounds(5)
    c, d = _atan_bounds(239)
    return 16*a-4*d, 16*b-4*c


def exact_measures(record):
    """JV06, JV17. Use decimal source strings and the actual nonuniform grid."""
    x, y = ([Q(a) for a in record["a2F_original_"+key]] for key in "xy")
    steps = [b-a for a, b in zip(x, x[1:])]
    widths = [steps[0], *((a+b)/2 for a, b in zip(steps, steps[1:])), steps[-1]]
    if (len(x) != len(y) or min(steps) <= 0 or min(y) < 0 or max(y) == 0 or
            any(e <= 0 and f for e, f in zip(x, y))):
        raise ValueError("Invalid exact spectrum")
    grid = [(e/KB_EXACT, 2*f*h/e) for e, f, h in zip(x, y, widths) if f]
    return grid, [(Q(record["wlog"]), Q(record["lamb"]))]


def certificate_side(measure_k, temperature, lower):
    """JV13, JV17. Dimensionless integer bounds and tail coefficients."""
    pi = pi_bounds()[int(lower)]
    xw = [((e/(2*pi*temperature))**2, w) for e, w in measure_k]
    prefix = [0]*(J-1)
    for x, w in xw:
        # A/(B + C*j*j) = UNIT * w*x/(x+j*j).
        a = UNIT*w.numerator*x.numerator
        b, c = w.denominator*x.numerator, w.denominator*x.denominator
        for j in range(1, J):
            den = b+c*j*j
            prefix[j-1] += a//den if lower else (a+den-1)//den
    return prefix, sum(x*w for x, w in xw), max(x for x, w in xw)


def dominance(left, right):
    """Guaranteed ratio for all transfers, including j >= J, rounded down."""
    a, ma, xmax = left
    b, mb, _ = right
    prefix = min(Q(x, y) for x, y in zip(a, b, strict=True))
    tail = ma*J**2/(mb*(xmax+J**2))
    return min(prefix, tail)


def conflicts(spectra, temps):
    result = []
    cache = {}

    def side(jid, t, lower):
        key = jid, t, lower
        if key not in cache:
            cache[key] = [certificate_side(m, t, lower) for m in spectra[jid]]
        return cache[key]

    for a, b in combinations(sorted(spectra, key=temps.get), 2):
        ta, tb = temps[a], temps[b]
        best = {}
        for delta in range(1+int((tb-ta)/2)):
            left, right = side(a, ta+delta, True), side(b, tb-delta, False)
            tests = [dominance(x, y) for x, y in product(left, right)]
            for key, ratio in (("grid", tests[0]), ("pole", tests[-1]), ("either", min(tests))):
                if ratio > 1:
                    best[key] = dict(window_k=delta, ratio_floor_ppm=int(ratio*10**6),
                                     relative_radius_ppm=int((ratio-1)*10**6/(ratio+1)))
            if not delta and not best:
                # Increasing the window weakens both sides of every pointwise test.
                break
        if best:
            result.append(dict(lower_target=a, higher_target=b, tests=best))
    return result


def inverse_check(e, w, t, n):
    """JV14–15. A finite witness suffices. No measured quantity goes back to a solver."""
    h = 2*math.pi*KB*t
    z = h*np.arange(1, 2*n)
    d = (w*e**2) @ (1/(e[:, None]**2 + z**2))
    lower, _ = eigen_bounds(e, w, t, n)
    filtered = lower-shift_norm(float(w @ (e*e)), t)
    if filtered <= 1:
        return None

    def excludes(gap):
        matrix = _matrix(np.r_[0., d/(1+(z/gap)**2)**2])
        v = _trial(matrix)
        return min((matrix @ v)/v) > 1

    low, high = 0., h
    while not excludes(high):
        high *= 2
        if not math.isfinite(high):
            raise ArithmeticError("Could not bracket excluded gap")
    for _ in range(32):
        mid = (low+high)/2
        if excludes(mid):
            high = mid
        else:
            low = mid
    return dict(block=n, missing_norm_at_least=lower-1,
                static_fraction_below_rest_at_least=1-1/math.sqrt(filtered),
                gap_must_be_below_mev=high)


def audit(bulk):
    with (ROOT/"evaluation/jarvis_targets.csv").open() as stream:
        targets = list(csv.DictReader(stream))
    temps = {r["jid"]: Q(r["reference_k"]) for r in targets}
    if len(temps) != len(targets) or len(temps) != 14:
        raise ValueError("Incomplete source Table 1")
    records = {r["jid"]: r for r in read_source(bulk, "3D", decimal_text=True)
               if r["jid"] in temps}
    spectra, rows = {}, []
    for label in targets:
        jid = label["jid"]
        r = records[jid]
        atom = r["atoms"]
        cell = Structure(np.asarray(atom["lattice_mat"], float), atom["elements"],
                         np.asarray(atom["coords"], float),
                         coords_are_cartesian=atom["cartesian"])
        if cell.composition.reduced_formula != label["formula"]:
            raise ValueError("Mismatched composition")
        groups = [_primitive(cell, tol)[1] for tol in (1e-5, 1e-6)]
        row = dict(jid=jid, formula=label["formula"], groups=groups)
        rows.append(row)
        try:
            e, w = measure(r)
        except ValueError as exc:
            row["unavailable"] = str(exc)
            continue
        if groups != [int(label["space_group"])]*2:
            row["unavailable"] = "unresolved_space_group"
            continue
        spectra[jid] = exact_measures(r)
        row["checks"] = [inverse_check(e, w, float(temps[jid]), n) for n in (64, 128)]
    return dict(posthoc_only=True, source="arXiv:2205.00060 Table 1, ambient JIDs",
                rows=rows, contradictions=conflicts(spectra, temps))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("bulk", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.bulk), indent=2, allow_nan=False))
