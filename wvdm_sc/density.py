"""WG01–05. Nominal valence gas controls, with the same phonons in each arm."""
from math import hypot, log1p, pi, sin, sqrt

import numpy as np
from scipy import constants as c
from scipy.integrate import quad
from scipy.sparse.linalg import ArpackError

from .chiral import RADIUS
from .dielectric_screening import lindhard
from .evidence import inventory
from .microscopic import density_limit
from .multiband import crossing
from .physics import _positive
from .sheet_inputs import _one
from .spectrum import KB

ARMS = ("point", "lindhard", "boost", "ring")


def screen(valence_per_formula, volume_a3_per_formula, arm):
    """WG01–04. SI until output conversion. No adjustable charge count."""
    _positive(valence=valence_per_formula, volume=volume_a3_per_formula)
    if arm not in ARMS:
        raise ValueError("Unknown gas control")
    n = valence_per_formula/volume_a3_per_formula
    k = density_limit(n)["k_inv_angstrom"]/c.angstrom
    z = 2*k*RADIUS
    if not 0 < z <= 1:
        raise ValueError("Outside the compact form-factor check")
    gamma = hypot(1, z) if arm in ("boost", "ring") else 1.
    slope = c.hbar**2*k/(c.m_e*gamma)
    dos = k*k/(2*pi*pi*slope)
    b = k*slope/3
    x = 2*c.e**2*dos/c.epsilon_0/(4*k*k)

    def integrand(y):
        u = z*sqrt(y)
        f = sin(u)/u if arm == "ring" and u else 1.
        response = lindhard(sqrt(y)) if arm == "lindhard" else 1.
        return x*f*f/(2*(y+x*f*f*response))

    ref = x*log1p(1/x)/2
    value, err = quad(integrand, 0, 1, epsabs=1e-13, epsrel=1e-13)
    bound = ref*z*z/3 if arm == "ring" else 0.
    if (not 0 < value < 1 or err > 1e-12 or
            (arm != "lindhard" and not ref-bound-1e-12 <= value <= ref+1e-12)):
        raise ArithmeticError("Unresolved angular screening projection")
    return dict(k_inv_a=k*c.angstrom, halfwidth_mev=1000*b/c.e, mu=value,
                angular_error_estimate=err, point_tf=ref, ring_mu_change_bound=bound)


def inputs(evidence):
    items = {}
    for r in evidence:
        kind = r["kind"]
        if kind not in ("valence_cell", "phonons", "bkbo_dfpt", "bkbo_gwpt"):
            continue
        if kind in items:
            raise ValueError("Ambiguous gas inputs")
        items[kind] = r["values"]
    if "valence_cell" not in items:
        return
    for key in ("phonons", "bkbo_dfpt", "bkbo_gwpt"):
        if key in items:
            v = items[key]
            if key != "phonons":
                v = dict(lambda_ep=v["lambda_ep"], log_phonon_mev=KB*v["log_phonon_k"])
            yield key, v, items["valence_cell"]


def solve(pole, cell, arm, orders):
    params = screen(**cell, arm=arm)
    band = _one(params["halfwidth_mev"], pole, params["mu"])
    result = dict(arm=arm, **params, checks=[])
    for order in orders:
        try:
            result["checks"].append(crossing(band, order, width_k=.0001))
        except (ArithmeticError, ArpackError, np.linalg.LinAlgError) as exc:
            result["checks"].append(dict(modes=order, unresolved=str(exc)))
    return result


def compare(pole, cell):
    from .frequency_blocks import locate
    results = []
    shared = None
    for arm in ARMS:
        row = solve(pole, cell, arm, (512, 2048) if arm == "point" else ())
        band = _one(row["halfwidth_mev"], pole, row["mu"])
        runs = row["compressed"] = []
        start = None
        try:
            for p, span in ((16, 64), (32, 64), (32, 256), (64, 256), (64, 1024), (96, 1024)):
                # Use the identical final grid for both boosted arms.
                fine = p == 96
                if fine and arm == "boost":
                    shared = start
                if fine and arm == "ring" and shared is not None:
                    start = shared
                run = locate(band, p, span, start, relative_width=1e-7 if fine else 1e-5)
                runs.append(run)
                start = (run["lower_k"]+run["upper_k"])/2
        except (ArithmeticError, ArpackError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
        results.append(row)
    return results


def systems():
    for name, entry in inventory()["systems"].items():
        cases = [dict(source=key, pole=pole, controls=compare(pole, cell))
                 for key, pole, cell in inputs(entry["evidence"])]
        yield dict(system=name, cases=cases, material_tc_k=None)


def report():
    from .batch import theory_version
    return dict(theory_version=theory_version(), systems=list(systems()),
                scope="WG01–09. Nominal valence, isotropic band, no empirical pseudopotential.",
                wvdm_spin_exchange_ev=None)
