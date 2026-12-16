"""YR05–06, YR10–12. Virtual hopping in a symmetric dimer with a charge-transfer bath."""
import math

import numpy as np
from scipy.integrate import quad

from .physics import _positive


def virtual_exchange(hopping, bare, omega, strengths, gap, *, tolerance=1e-12):
    """Return the order-t² kinetic contribution. All input energies are in eV."""
    _positive(bare=bare, gap=gap, tolerance=tolerance)
    w, s = np.asarray(omega, dtype=float), np.asarray(strengths, dtype=float)
    if (not math.isfinite(hopping) or w.ndim != 1 or w.shape != s.shape
            or not np.isfinite(w).all() or not np.isfinite(s).all()
            or np.any(w < gap) or np.any(s < 0)):
        raise ValueError("Need positive gapped energies and nonnegative spectral weights")
    shift = math.fsum(s)
    cost = bare-shift
    if cost <= 0:
        raise ValueError("Charge transfer is not gapped")

    def factor(x, energies, weights):
        # x = D(0) tau. expm1 avoids subtracting close numbers near x = 0.
        return math.exp(-x+weights@np.expm1(-energies*(x/cost)))

    static = 4*hopping**2/cost
    integral, error = quad(factor, 0., np.inf, args=(w, s/w),
                           epsabs=tolerance, epsrel=tolerance)
    lower, _ = quad(factor, 0., np.inf, args=(np.array([gap]), np.array([shift/gap])),
                    epsabs=tolerance, epsrel=tolerance)
    return dict(hopping_ev=hopping, bare_cost_ev=bare, static_cost_ev=cost,
                bare_second_order_ev=4*hopping**2/bare,
                dynamic_second_order_ev=static*integral, gap_lower_ev=static*lower,
                static_second_order_ev=static, quadrature_error_estimate_ev=static*error,
                material_exchange_ev=None)
