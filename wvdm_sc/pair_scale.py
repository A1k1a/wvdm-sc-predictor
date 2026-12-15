"""EP01–04. Conditional single-mode instability in the absence of repulsion."""
import math

import numpy as np
from scipy import constants as c
from scipy.linalg import eigvalsh

from .evidence import inventory
from .physics import _positive


def kernel(x, n):
    """EP02, symmetric positive-frequency block with diagonal self-energy."""
    j = np.arange(n)
    weights = np.sqrt(2*j + 1)
    d = 1 / (1 + (x * np.arange(2*n))**2)
    h = d[np.abs(j[:, None]-j)] + d[j[:, None]+j+1]
    h[j, j] -= 1 + 2*(np.cumsum(d[:n])-1)
    return h / np.outer(weights, weights)


def solve(coupling, energy_mev, n):
    """EP03. Search for a bracket, retaining unresolved finite truncations."""
    _positive(coupling=coupling, energy_mev=energy_mev)
    if type(n) is not int or n < 1:
        raise ValueError("Expected a positive integer frequency count")

    def residual(x):
        largest = eigvalsh(kernel(x, n), subset_by_index=[n-1, n-1])[0]
        return float(coupling * largest - 1)

    lo, hi = 0., 1.
    if residual(lo) <= 0:
        return None
    while residual(hi) > 0:
        hi *= 2
    for _ in range(40):
        mid = (lo+hi)/2
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid
    scale = energy_mev * 1e-3 * c.e / (2*math.pi*c.k)
    return dict(pair_scale_k=(lo+hi)/2*scale, bracket_width_k=(hi-lo)*scale,
                residual=residual((lo+hi)/2))


def scenario(coupling, energy_mev):
    if coupling <= 0:
        return None
    runs = [dict(modes=n, root=solve(coupling, energy_mev, n)) for n in (32, 64, 128)]
    a, b = [r["root"] for r in runs[-2:]]
    return dict(coupling=coupling, truncations=runs,
                pair_scale_k=b["pair_scale_k"] if b else None,
                last_change_k=b["pair_scale_k"]-a["pair_scale_k"] if a and b else None)


def report(data=None):
    from .batch import theory_version
    records = inventory(data)["systems"]
    rows = []
    for name, system in records.items():
        cases = []
        for record in system["evidence"]:
            if record["kind"] != "phonons":
                continue
            coupling = record["values"]["lambda_ep"]
            energy = record["values"]["log_phonon_mev"]
            cases.append(dict(input=record, phonon_only=scenario(coupling, energy),
                              sensitivity_minus_alpha=scenario(coupling-c.alpha, energy),
                              sensitivity_plus_alpha=scenario(coupling+c.alpha, energy)))
        rows.append(dict(system=name, cases=cases, material_tc_k=None,
                         status="conditional" if cases else "missing_phonon_record"))
    return dict(theory_version=theory_version(), alpha_em=c.alpha,
                scope="EP01-04. Single Einstein mode, no Coulomb repulsion. "
                      "Alpha shifts test sensitivity only. No WvdM vertex or bulk Tc.",
                systems=rows)
