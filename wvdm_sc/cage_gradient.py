"""FC06–08. Ionic Hessian slope and a conditional electric quadrupole bound."""
import math

import numpy as np
from scipy import constants as c

from .collective import MATCHED
from .pairing_checks import REST
from .physics import _positive


def gradient(a, b, height):
    """Differentiate the potential Hessian at an empty expansion center."""
    _positive(a=a, b=b)
    if not math.isfinite(height):
        raise ValueError("Require finite oxygen height")
    # Opposite ions cancel xz and yz exactly. Evaluate pairs together.
    h = height*c.angstrom
    tensor = np.zeros((3, 3))
    vertical = np.array([0., 0., 1.])
    for axis, diameter, sign in ((0, a, 1.), (1, b, -1.)):
        side = np.eye(3)[axis]*diameter*c.angstrom/2
        distance = math.hypot(np.linalg.norm(side), h)
        zz = np.outer(vertical, vertical)
        tensor += sign*h*((6*zz+3*np.eye(3))/distance**5
                          - 15*(np.outer(side, side)+h*h*zz)/distance**7)
    return tensor*(-2*c.e/(4*math.pi*c.epsilon_0))


def report(a, b, height):
    h = gradient(a, b, height)
    slope = float(max(abs(np.linalg.eigvalsh(h))))
    # The fourth radial moment bound and gap floor are hypotheses.
    radius = MATCHED/(c.e*c.c)
    softening = (c.e*radius**2*slope)**2/(2*REST)
    return dict(potential_hessian_slope_v_m3=h.tolist(), norm_v_m3=slope,
                assumed_fourth_root_m=radius, assumed_gap_ev=REST/c.e,
                conditional_softening_ceiling_ev_a2=softening*c.angstrom**2/c.e,
                intrinsic_quadrupole_in_isolated_spin_half=0.,
                material_quadrupole_response=None)
