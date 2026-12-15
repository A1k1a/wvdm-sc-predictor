"""FC09–16, FC20–21. A sufficient energy test with explicit quantum oscillators."""
from fractions import Fraction
import math

import numpy as np

from .physics import _positive, _check


def trial_matrix(t, coupling, w, onsite, neighbor):
    """FC13. Vacuum d pair and two normalized one-phonon configurations."""
    _check(t=t, onsite=onsite, neighbor=neighbor)
    _positive(coupling=coupling, w=w)
    single = -math.sqrt(11*coupling*w/2)
    double = -math.sqrt(5*coupling*w)
    return np.array([[neighbor, single, double], [single, w, 0.], [double, 0., w+onsite]])


def finite_pair(t, coupling, w, onsite, neighbor):
    """All inputs have the same energy unit. Failure leaves binding unresolved."""
    matrix = trial_matrix(t, coupling, w, onsite, neighbor)
    energy = float(np.linalg.eigvalsh(matrix)[0])
    # FC21. Compare rational values of the supplied decimals to avoid
    # declaring a strict inequality from a rounded eigenvalue at equality.
    t0, lam, w0, u, v = [Fraction(str(x)) for x in (t, coupling, w, onsite, neighbor)]
    edge = -2*max(lam+4*t0, 5*lam)
    gain = lam*w0*(Fraction(11, 2)/(w0-edge)+5/(w0+u-edge))
    margin = gain-(v-edge)
    return dict(inputs=dict(t=t, coupling=coupling, phonon=w, onsite=onsite, neighbor=neighbor),
                separated_lower=float(edge), trial_upper=energy, schur_margin=float(margin),
                status="below_two_separated_carriers" if margin > 0 else "unresolved",
                material_pair_binding_ev=None, material_tc_k=None)


def necessary_scales(t, neighbor):
    """FC14, FC20. Necessary for this variational proof only."""
    _check(t=t, neighbor=neighbor)
    return dict(phonon_must_exceed_kinetic_bound=(8*t+neighbor)/1.05,
                coupling_must_exceed=2*neighbor, phonon_must_exceed_neighbor_bound=400*neighbor)


def positive_spring_check(t_ev, derivative_ev_a, critical_ratio):
    """FC22. Counterfactual stable oxygen oscillator with fixed electronic inputs."""
    from scipy import constants as c
    from .collective import MASS
    _positive(t_ev=t_ev, critical_ratio=critical_ratio)
    if not math.isfinite(derivative_ev_a):
        raise ValueError("Require finite signed derivative")
    b = (c.hbar*derivative_ev_a*c.e/c.angstrom)**2/(2*MASS*(t_ev*c.e)**3)
    return dict(t_ev=t_ev, fixed_derivative_ev_a=derivative_ev_a,
                max_dynamic_ratio_at_transfer_t=b,
                necessary_w_over_t_below=math.sqrt(b/critical_ratio) if b else None,
                zero_v_instantaneous_threshold=critical_ratio,
                scope="Any hypothetical positive spring. No spring assigned to the scan.")
