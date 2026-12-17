"""WE01–20. Electric virtual exchange for two identical stationary doublets."""
from fractions import Fraction
import math
from math import exp, factorial, pi

import numpy as np
from scipy import constants as c
from scipy.optimize import brentq

from .collective import BOHR, MASS, MATCHED
from .pairing_checks import COULOMB
from .physics import _positive


def even_block(gaps, strengths, handed, principal):
    """WE01–04. Exact branches in common energy and dipole units.

    Input T is diagonal in a common principal frame, in energy/dipole².
    This calculation assumes no excited-to-excited dipole matrix elements.
    """
    d, u, v, t = (np.asarray(z, float) for z in (gaps, strengths, handed, principal))
    if (d.ndim != 1 or not d.size or d.shape != u.shape or d.shape != v.shape
            or t.shape != (3,) or not all(np.isfinite(z).all() for z in (d, u, v, t))
            or np.any(d <= 0) or np.any(u < 0) or np.any(v < -u/2) or np.any(v > u)):
        raise ValueError("Invalid doublet spectrum, transition Gram or principal tensor")
    # WE17. A Cartesian triplet reverses one principal value in the
    # singlet expression. Sum nonnegative terms even at exact cancellation.
    a, b = np.outer(u, u), np.outer(v, v)
    q = t@t
    den = d[:, None]+d
    branches = []
    for axes in np.vstack((t, t*(1-2*np.eye(3)))):
        diff = axes-np.roll(axes, 1)
        norm2 = np.where(b >= 0, (a-b)*q+b*math.fsum(axes)**2,
                         (a+2*b)*q-b*(diff@diff))
        if not np.isfinite(norm2).all() or np.any(norm2 < 0):
            raise ArithmeticError("Invalid squared transition norm")
        if not np.any(norm2):
            branches.append(0.)
            continue
        # WE15–16. The perturbative shift diverges as gaps close. Each
        # transition alone has a finite root. Their sum bounds the true root.
        scale = np.sum(norm2/(den/2 + np.hypot(den/2, np.sqrt(norm2))))
        if not 0 < scale < math.inf:
            raise ArithmeticError("Unresolved scale for the even block")

        def residual(y):
            return y-np.sum(norm2/(den+scale*y))/scale

        ratio = brentq(residual, .5/norm2.size, 2., xtol=1e-15)
        if not abs(residual(ratio)) <= 1e-12*ratio:
            raise ArithmeticError("Unresolved even-block root")
        branches.append(float(-scale*ratio))
    return dict(singlet=branches[0], triplets=branches[1:])


def moment(coefficients, offset=0):
    """Integral of x^offset exp(-2x) times an ascending polynomial, WE06."""
    return sum(Fraction(int(a)*factorial(j+offset), 2**(j+offset+1))
               for j, a in enumerate(coefficients))


def bridge_bounds(distance_a, oscillator_mev):
    """WE08–11. A single isotropic oscillator at the bond midpoint. SI internally."""
    _positive(distance_a=distance_a, oscillator_mev=oscillator_mev)
    r = distance_a*c.angstrom
    w = oscillator_mev*1e-3*c.e
    gap = c.m_e*c.c**2
    radius = MATCHED/(c.e*c.c)
    if r <= 2*radius:
        raise ValueError("Overlapping core scales outside this comparison")
    k = 1/(4*pi*c.epsilon_0)
    h = c.hbar*c.c/(r*gap)
    volume = 2*k*(c.e*radius)**2/(3*gap)
    scale = c.hbar*c.c*volume**2*h*h/(pi*r**7*c.e)
    eta = 64*k*(2*c.e*c.hbar)**2/(MASS*r**3*w*w)
    delta = 64*k*(2*c.e)**2/(MASS*r*c.c**2)

    # p, q and the two half-distance squares. Keep 16*P integral.
    p, q = [1, 1, 1], [2, 2]
    p16 = np.convolve([4, 2, 1], [4, 2, 1])
    q2 = np.convolve([2, 1], [2, 1])
    transverse = moment(np.convolve(p, q), 2)
    longitudinal = moment(np.convolve(p, p), 2)
    positive = moment(np.convolve(p16, q))/16 + eta*moment(np.convolve(p16, q2))/16
    error_t = delta*(positive + moment(np.convolve(p, q2)))
    error_l = delta*(moment(np.convolve(p, p16))/8 + eta*moment(np.convolve(p16, p16))/256)
    sign = -2*exp(-2)/(3*(1+h*h)**4) + delta*positive
    span = 2*scale*(2*(transverse+error_t)+longitudinal+error_l)
    if not np.isfinite([eta, delta, sign, span]).all() or span <= 0:
        raise ArithmeticError("Unresolved bridge scales")
    return dict(oscillator_mev=oscillator_mev, eta_static=eta, x2_eta_bound=delta,
                instantaneous_definite=bool(eta > 1), transverse_integral_upper=sign,
                ordered_spectrum_triplet_below_singlet=True if sign < 0 else None,
                vacuum_spin_span_upper_ev=2*scale*(2*transverse+longitudinal),
                bridge_spin_span_upper_ev=span)


def static_bounds(distance_a):
    """WE12–14. Two independent instantaneous controls without a gap floor."""
    _positive(distance_a=distance_a)
    r = distance_a*c.angstrom
    radius = MATCHED/(c.e*c.c)
    if r <= 2*radius:
        raise ValueError("Disjoint support required")

    def span(a):
        return 4*COULOMB*a*a/(c.e*(r-2*a)**3)

    # Independent comparison only. FC16 and EX05 equivalent-site dimer.
    cost = 4.995-1.109
    reference = (math.hypot(cost, 4*.482)-cost)/2
    lo, hi = 0., r/2
    for _ in range(80):
        mid = (lo+hi)/2
        if mid in (lo, hi):
            break
        if span(mid) < reference:
            lo = mid
        else:
            hi = mid
    return dict(assumed_radius_a=radius/c.angstrom,
                even_dipole_span_upper_ev=math.sqrt(6)*COULOMB*radius**2/(3*c.e*r**3),
                full_coulomb_span_upper_ev=span(radius), conventional_dimer_ev=reference,
                necessary_support_for_dimer_a=lo/c.angstrom)


def ambiguity(b):
    """WE19. Exact synthetic coefficients in d0^4/E0, no material inputs."""
    if type(b) is not int or b < 2:
        raise ValueError("Integer spacing index of at least two required")
    gaps = (1, b, 2*b-1)
    x = []
    for line in ((1, -1, 0), (0, 1, -1)):
        v = [Fraction(w, b-1) for w in line]
        x.append(sum(v[i]*v[j]/(gaps[i]+gaps[j]) for i in range(3) for j in range(3)))
    return dict(gaps_in_E0=gaps, x_in_d0_fourth_per_E0=list(map(str, x)),
                second_order_spin_ratio=str(x[0]/x[1]))


def report(distance_a):
    """WE02 and WE07–11 have distinct premises and are separate tests."""
    return dict(distance_a=distance_a, wvdm_exchange_ev=None, material_tc_k=None,
                synthetic_doublets=ambiguity(2),
                static_controls=static_bounds(distance_a),
                orbital_only=dict(moment_target_in_bohr=MATCHED/BOHR,
                                  maximum_antialigned_in_bohr=1/2,
                                  minimum_weight_ratio=2*MATCHED/BOHR),
                illustrative_bridge=[bridge_bounds(distance_a, w) for w in (31, 32, 33)])
