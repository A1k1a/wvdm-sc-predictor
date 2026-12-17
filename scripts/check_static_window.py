"""JC01–05. Rational witnesses against arbitrary flat static repulsion."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

from scripts.check_shared_response import KB_EXACT, ROOT, UNIT, exact_measures, pi_bounds
from wvdm_sc.jarvis import measure, read_source
from wvdm_sc.loop_kernel import operator
from wvdm_sc.spectrum import KB


def propose(e, w, t, n):
    """JC03. Numerical proposals only. A failed search gives no exclusion."""
    b = 1/np.sqrt(2*np.arange(n)+1)
    unit = b/np.linalg.norm(b)

    def project(v):
        return v-unit*(unit @ v)

    z = 2*np.pi*KB*t*np.arange(2*n)
    d = (w*e**2) @ (1/(e[:, None]**2+z**2))
    h = operator(d)
    projected = LinearOperator((n, n), matvec=lambda v: project(h @ project(v)), dtype=float)
    value, v = eigsh(projected, k=1, which="LA", tol=1e-11, v0=np.ones(n))
    if value[0] <= 1:
        return None
    u = project(v[:, 0])*b
    if u[0] < 0:
        u = -u
    trial = [round(float(x)*10**7) for x in u]
    trial[0] = -sum(trial[1:])
    return trial


def coefficients(trial):
    """JC04. Integer autocorrelation, reflection and normal diagonal."""
    if not trial or any(type(x) is not int for x in trial) or sum(trial):
        raise ValueError("Expected an integer trial of zero sum")
    norm = sum(x*x for x in trial)
    if not 0 < 5*norm < 2**63:
        raise ValueError("Unsafe integer contraction")
    u = np.asarray(trial, dtype=np.int64)
    q = np.convolve(u, u)
    n = len(trial)
    q[:n-1] += 2*(np.correlate(u, u, mode="full")[n:] - np.cumsum((u*u)[::-1])[-2::-1])
    return [int(x) for x in q], sum((2*i+1)*x*x for i, x in enumerate(trial))


def transfer_integers(spectrum, t, count, lower):
    """JV17, JC05. Enclose both ordinary and rest-gapped mixtures."""
    if t <= 0 or not spectrum or any(e <= 0 or w <= 0 for e, w in spectrum):
        raise ValueError("Expected a positive rational spectrum and temperature")
    h = 2*pi_bounds()[int(lower)]*t
    values = [0]*count
    for energy_k, weight in spectrum:
        x = (energy_k/h)**2
        num = UNIT*weight.numerator*x.numerator
        b = weight.denominator*x.numerator
        c = weight.denominator*x.denominator
        for j in range(1, count+1):
            den = b+c*j*j
            values[j-1] += num//den if lower else (num+den-1)//den
    if lower:
        # Conservative rational floor for m_e c^2 expressed in meV.
        z = (h*KB_EXACT/500_000_000)**2
        for j, value in enumerate(values, 1):
            values[j-1] = value*z.denominator**2//(z.denominator+j*j*z.numerator)**2
    return values


def verify(spectrum, t, trial):
    """No eigensolver or floating point enters this lower bound."""
    q, norm = coefficients(trial)
    low = transfer_integers(spectrum, t, len(q), True)
    high = transfer_integers(spectrum, t, len(q), False)
    value = sum(x*(a if x >= 0 else b) for x, a, b in zip(q, low, high, strict=True))
    return Q(value, UNIT*norm)


def witness(spectrum, t, limit):
    e = np.array([float(energy*KB_EXACT) for energy, _ in spectrum])
    w = np.array([float(weight) for _, weight in spectrum])
    # Principal spaces are nested. Descending search avoids repeated failed solves.
    candidate = None
    n = limit
    while n >= 2:
        trial = propose(e, w, float(t), n)
        if trial is None:
            break
        candidate = trial
        n //= 2
    if candidate is None:
        return None
    lower = verify(spectrum, t, candidate)
    if lower <= 1:
        return None
    top = pi_bounds()[1]*KB_EXACT*t*(2*len(candidate)-1)
    return dict(modes=len(candidate), sufficient_span_mev=math.ceil(top),
                lower_ppm=int(lower*10**6), trial=candidate)


def scan(bulk, sheet, *, posthoc=False):
    if posthoc:
        with (ROOT/"evaluation/jarvis_targets.csv").open() as stream:
            references = {r["jid"]: Q(r["reference_k"]) for r in csv.DictReader(stream)}
    rows, counts = [], Counter()
    for kind, path in (("3D", bulk), ("2D", sheet)):
        if posthoc and kind != "3D":
            continue
        for r in read_source(path, kind, decimal_text=True):
            if posthoc and r["jid"] not in references:
                continue
            try:
                measure(r)
            except ValueError:
                continue
            grid, pole = exact_measures(r)
            for t in ([references[r["jid"]]] if posthoc else [Q(10), Q(20)]):
                counts[str(t)] += 1
                results = {}
                for name, data in (("grid", grid), ("pole", pole)):
                    found = witness(data, t, 8192 if posthoc else 2048)
                    if found:
                        results[name] = found
                if results:
                    rows.append(dict(dimension=kind, jid=r["jid"], temperature_k=str(t),
                                     witnesses=results))
    return dict(posthoc=posthoc, limit=8192 if posthoc else 2048,
                source="10.6084/m9.figshare.21370572.v4",
                eligible_by_temperature=dict(counts), rows=rows, material_tc_k=None)


def recheck(bulk, sheet, report):
    """Check each sufficient witness without regenerating or trusting its vector."""
    rows = report["rows"]
    targets = {(r["dimension"], r["jid"]) for r in rows}
    sources = {}
    for kind, path in (("3D", bulk), ("2D", sheet)):
        for record in read_source(path, kind, decimal_text=True):
            if (kind, record["jid"]) in targets:
                measure(record)
                sources[kind, record["jid"]] = exact_measures(record)
    seen = set()
    for row in rows:
        key = row["dimension"], row["jid"]
        t = Q(row["temperature_k"])
        for name, entry in row["witnesses"].items():
            trial = entry["trial"]
            if not 2 <= len(trial) == entry["modes"] <= report["limit"]:
                raise ValueError("Invalid witness order")
            spec = sources[key][{"grid": 0, "pole": 1}[name]]
            lower = verify(spec, t, trial)
            span = pi_bounds()[1]*KB_EXACT*t*(2*len(trial)-1)
            claim = (key, t, name)
            if (claim in seen or lower <= 1 or int(lower*10**6) != entry["lower_ppm"]
                    or entry["sufficient_span_mev"] != math.ceil(span)):
                raise ValueError("Unverified static-window claim")
            seen.add(claim)
    if not seen:
        raise ValueError("Missing witnesses")
    return dict(verified_trials=len(seen))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("bulk", type=Path)
    parser.add_argument("sheet", type=Path)
    parser.add_argument("--posthoc", action="store_true")
    parser.add_argument("--verify", type=Path, help="Recheck archived integer trials only")
    args = parser.parse_args()
    if args.verify:
        print(json.dumps(recheck(args.bulk, args.sheet, json.loads(args.verify.read_text()))))
    else:
        print(json.dumps(scan(args.bulk, args.sheet, posthoc=args.posthoc),
                         separators=(",", ":"), allow_nan=False))
