"""Conditional outgoing scalar response outside a spherical core, vacuum SI."""
import math
from cmath import exp

from scipy import constants as c
from scipy.integrate import quad

from .pairing_checks import positive


def radial_change(order, energy_ev, core_m, radius_m):
    """Fractional change from the static radial multipole ratio, exp(-iωt).

    For l=0 normalize r² E_r and for l=1 normalize r³ E_r at the core.
    Integrate the derivative to retain small corrections without subtracting 1.
    """
    if order not in (0, 1) or not math.isfinite(energy_ev) or energy_ev < 0:
        raise ValueError("Need monopole or dipole and a nonnegative real energy")
    if positive(radius_m) < positive(core_m):
        raise ValueError("The exterior starts at the core")
    k = energy_ev*c.e/(c.hbar*c.c)
    a, r = k*core_m, k*radius_m
    denominator = exp(1j*a)*(1-1j*a-order*a*a/2)

    def derivative(t):
        x = a+(r-a)*t
        return (r-a)*exp(1j*x)*(x if order == 0 else -1j*x*x/2)

    def integrate(part):
        value, error = quad(lambda t: part(derivative(t)), 0, 1, epsabs=0, epsrel=1e-12)
        if error > abs(value)*1e-12:
            raise ArithmeticError("Unresolved oscillatory integral")
        return value

    return complex(integrate(lambda z: z.real), integrate(lambda z: z.imag))/denominator


def monopole_power_per_coulomb_squared(energy_ev, core_m):
    """Cycle-averaged outgoing power divided by squared peak core flux charge."""
    if not math.isfinite(energy_ev) or energy_ev < 0:
        raise ValueError("Need a nonnegative real energy")
    w = energy_ev*c.e/c.hbar
    return w**2/(8*math.pi*c.epsilon_0*c.c*(1+(w*positive(core_m)/c.c)**2))
