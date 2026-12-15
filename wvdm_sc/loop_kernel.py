"""WP01–03. Matched conditional phonon and loop-filtered instabilities."""
import math

import numpy as np
from scipy import constants as c
from scipy.fft import rfft, irfft
from scipy.sparse.linalg import LinearOperator, eigsh

from .evidence import inventory
from .pairing_checks import REST
from .physics import _positive


def transfer(x, n, energy_mev, loop):
    """Imaginary transfer in units of the Einstein energy. Static weight is one."""
    k = x * np.arange(2*n, dtype=float)
    d = 1 / (1 + k*k)
    if loop:
        ratio = k * (energy_mev * 1e-3 * c.e / REST)
        d /= (1 + ratio**2)**2
    return d


def operator(d, mass=None):
    """WP03. Even reflection around -1/2 followed by a Toeplitz product."""
    n = len(d)//2
    weights = np.sqrt(2*np.arange(n)+1)
    # YB04 allows distinct pairing and normal self-energy projections.
    mass = d if mass is None else mass
    if len(mass) != 2*n or len(d) != 2*n or n < 1:
        raise ValueError("Expected equal, even transfer grids")
    diagonal = 2*np.cumsum(mass[:n])-mass[0]
    spectrum = rfft(np.r_[d, 0., d[:0:-1]])

    def apply(v):
        u = v.reshape(n) / weights
        extended = np.concatenate((u[::-1], u))
        conv = irfft(spectrum * rfft(extended, 4*n))[n:2*n]
        return (conv - diagonal*u) / weights

    return LinearOperator((n, n), matvec=apply, dtype=float)


def root(coupling, energy_mev, n, loop):
    """EP03. A finite block lacking a bracket yields no temperature."""
    _positive(coupling=coupling, energy_mev=energy_mev)
    if type(n) is not int or n < 2:
        raise ValueError("Need at least two frequencies")

    return _crossing(lambda x: operator(transfer(x, n, energy_mev, loop)), coupling, energy_mev, n)


def _crossing(build, coupling, energy_mev, n):
    """EP03, YB06. x uses energy_mev as its reference energy."""
    def evaluate(x):
        h = build(x)
        values, vectors = eigsh(h, k=1, which="LA", v0=np.ones(n), tol=1e-13)
        v = vectors[:, 0]
        return float(coupling*values[0]-1), float(np.linalg.norm(h @ v - values[0]*v))

    lo, hi = 0., 1.
    if evaluate(lo)[0] <= 0:
        return None
    while evaluate(hi)[0] > 0:
        hi *= 2
    for _ in range(48):
        mid = (lo+hi)/2
        if evaluate(mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    scale = energy_mev*1e-3*c.e/(2*math.pi*c.k)
    mid = (lo+hi)/2
    residual, error = evaluate(mid)
    return dict(pair_scale_k=mid*scale, bracket_width_k=(hi-lo)*scale,
                residual=residual, eigen_residual=error)


def eigen_shift_bound(coupling, energy_mev, n):
    """WP06. Uniform bound on the dimensionless instability eigenvalue change."""
    ratio = energy_mev * 1e-3 * c.e / REST
    weights_squared = 1 / (2*np.arange(n) + 1)
    return float(coupling*ratio**2*(4*weights_squared.sum()+2))


def compare(coupling, energy_mev, sizes=(128, 512, 2048, 8192)):
    results = []
    for n in sizes:
        base, loop = (root(coupling, energy_mev, n, flag) for flag in (False, True))
        delta = loop["pair_scale_k"]-base["pair_scale_k"] if base and loop else None
        results.append(dict(modes=n, conventional=base, loop=loop, delta_k=delta,
                            eigen_shift_bound=eigen_shift_bound(coupling, energy_mev, n)))
    return results


def report():
    from .batch import theory_version
    version = theory_version()
    rows = []
    for name, system in inventory()["systems"].items():
        cases = []
        for r in system["evidence"]:
            if r["kind"] == "phonons":
                v = r["values"]
                cases.append(dict(record=r, runs=compare(v["lambda_ep"], v["log_phonon_mev"])))
        rows.append(dict(system=name, cases=cases, material_tc_k=None,
                         status="conditional" if cases else "missing_matched_phonon_inputs"))
    return dict(theory_version=version, loop_energy_ev=REST/c.e, systems=rows,
                scope="WP01-03. Hypothetical rest-frequency vertex versus EP01-03. "
                      "No Coulomb term, no bulk Tc. Inspect truncation changes before interpreting differences.")
