"""YB04–08. Discrete phonon spectra and a signed-channel exclusion test."""
import math

import numpy as np
from scipy import constants as c

from .loop_kernel import _crossing, operator
from .pairing_checks import REST


def _spectrum(energy_mev, weights):
    e, w = (np.asarray(a, dtype=float) for a in (energy_mev, weights))
    if (e.ndim != 1 or not e.size or w.shape != e.shape
            or not np.isfinite([e, w]).all() or (e <= 0).any()):
        raise ValueError("Expected finite line weights and matched positive energies")
    return e, w


def transfers(x, n, e, weights, loop):
    """YB04. The input weights already include the energy bin width."""
    y = np.arange(2*n)*(x*e.max())
    result = np.zeros_like(y)
    for energy, weight in zip(e, weights, strict=True):
        result += weight/(1+(y/energy)**2)
    if loop:
        result /= (1+(y*1e-3*c.e/REST)**2)**2
    return result


def isotropic_root(energy_mev, weights, n, loop):
    """YB06. The normal and pairing spectra coincide in this projection."""
    e, w = _spectrum(energy_mev, weights)
    if type(n) is not int or n < 2 or min(w) < 0 or max(w) <= 0:
        raise ValueError("Require a nonzero positive spectrum and at least two frequencies")
    return _crossing(lambda x: operator(transfers(x, n, e, w, loop)), 1., float(e.max()), n)


def signed_bound(energy_mev, weights, split):
    """YB05, YB07–08. Nonnegative normal transfer and |vertex| <= 1."""
    e, w = _spectrum(energy_mev, weights)
    if type(split) is not int or split < 1:
        raise ValueError("Expected a positive integer split")
    b = math.fsum(abs(w))
    h = math.fsum(abs(w)*e)*1e-3*c.e/c.k
    finite = 2*b*math.fsum(1/(2*j+1) for j in range(split))
    constant = finite+b/(2*split+1)
    tail_k = h/(2*(2*split+1))
    return dict(split=split, absolute_weight=b, finite_upper=finite,
                infinite_constant=constant, tail_coefficient_k=tail_k,
                excluded_strictly_above_k=tail_k/(1-constant) if constant < 1 else None)
