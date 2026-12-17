"""WX12–15. Separating a charge envelope from the internally normalized field."""
from math import pi
import numpy as np
from scipy import constants as c
from scipy.integrate import quad
from scipy.sparse.linalg import ArpackError

from . import density, noble
from .evidence import inventory
from .frequency_blocks import locate
from .sheet_inputs import _one

ORDERS = ((16, 64), (32, 256), (64, 256), (64, 1024), (96, 1024))


def form(s):
    """WX12. Intersection fraction of two equal balls, s=q/(2kF)."""
    if not 0 <= s < np.inf:
        raise ValueError("Expected nonnegative wave number")
    return (1-s)**2*(1+s/2) if s < 1 else 0.


def project(cell):
    ref = density.screen(**cell, arm="boost")
    k = ref["k_inv_a"]/c.angstrom
    b = ref["halfwidth_mev"]*c.e/1000
    n_spin = k**3/(6*pi*pi*b)
    x = 2*c.e**2*n_spin/(4*k*k*c.epsilon_0)

    def integrand(s):
        square = form(s)**2
        return x*s*square/(s*s+x*square)

    mu, error = quad(integrand, 0, 1, epsabs=1e-13, epsrel=1e-13)
    if not 0 < mu < ref["mu"] or not error < 1e-12:
        raise ArithmeticError("Unresolved envelope projection")
    return dict(k_inv_a=ref["k_inv_a"], halfwidth_mev=ref["halfwidth_mev"],
                point_mu=ref["mu"], envelope_mu=mu, quadrature_error=error)


def cases(pdf):
    """Use all registered pole alternatives and independently replay the elemental plots."""
    extra = {}
    if pdf is not None:
        for name, path in noble.outlines(pdf):
            v = noble.moments(name, path, 2048)
            if v["negative_increment_weight"] > 0:
                raise ValueError("Unreviewed sign in cumulative source")
            extra[name] = v
    for name, item in inventory()["systems"].items():
        evidence = item["evidence"]
        regular = list(density.inputs(evidence))
        if name in extra:
            if regular:
                raise ValueError("Conflicting elemental inputs")
            cell, = [r["values"] for r in evidence if r["kind"] == "valence_cell"]
            tab, = [r["values"] for r in evidence if r["kind"] == "total_coupling"]
            v = extra[name]
            regular = [(key, dict(lambda_ep=src["lambda_ep"], log_phonon_mev=v["log_phonon_mev"]),
                        cell) for key, src in (("table", tab), ("curve", v))]
        yield name, regular


def solve(band):
    row = dict(runs=[])
    start = None
    try:
        for panels, span in ORDERS:
            r = locate(band, panels, span, start)
            row["runs"].append(r)
            start = (r["lower_k"]+r["upper_k"])/2
    except (ArithmeticError, ArpackError, np.linalg.LinAlgError) as exc:
        row["unresolved"] = str(exc)
    return row


def compare(source, pole, cell):
    v = project(cell)
    b = v["halfwidth_mev"]
    return dict(source=source, pole=pole, **v,
                envelope=solve(_one(b, pole, v["envelope_mu"])),
                no_repulsion=solve(_one(b, pole, 0.)))


def report(pdf=None):
    from .batch import theory_version
    version = theory_version()
    systems = []
    for name, data in cases(pdf):
        rows = [compare(*case) for case in data]
        status = "conditional" if rows else "missing_inputs"
        if any("unresolved" in c[key] for c in rows for key in ("envelope", "no_repulsion")):
            status = "unresolved"
        systems.append(dict(system=name, cases=rows, status=status, material_tc_k=None))
    return dict(theory_version=version, elemental_pdf_sha256=noble.DIGEST if pdf else None,
                systems=systems, assumption="Band-limited orbital as a static charge profile",
                wvdm_spin_exchange_ev=None)
