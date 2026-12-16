"""SX01–13. What a prescribed magnetic current fixes about spin exchange."""
from fractions import Fraction
import math

import numpy as np
from scipy import constants as c
from scipy.integrate import quad

from .collective import BOHR, MATCHED
from .physics import _positive


def phase_minima(even, odd):
    """SX06. Energy contributions of a single freely sliding relative phase."""
    if not all(np.isfinite(v) for v in (even, odd)):
        raise ValueError("Need finite complex amplitudes")
    parallel, antiparallel = abs(even+odd), abs(even-odd)
    return dict(parallel=-float(parallel), antiparallel=-float(antiparallel),
                parallel_minus_antiparallel=(-4*float((even.conjugate()*odd).real)
                                             /(parallel+antiparallel)
                                             if parallel+antiparallel else 0.))


def axial(transverse, longitudinal):
    """SX05. Quantization along and perpendicular to the separation vector."""
    if not all(math.isfinite(a) for a in (transverse, longitudinal)):
        raise ValueError("Expected finite axial tensor coefficients")
    trace = 2*transverse+longitudinal
    return dict(transverse=transverse, longitudinal=longitudinal,
                parallel_axis_flip=2*transverse, perpendicular_axis_flip=transverse+longitudinal,
                singlet=-trace, triplet_centroid=trace/3, isotropic_gap=4*trace/3)


def separated(distance_a):
    """SX11, SX13. Conditional compact magnetic support. All energies in eV."""
    _positive(distance_a=distance_a)
    r = distance_a*c.angstrom
    radius = MATCHED/(c.e*c.c)
    if not 2*radius < r:
        raise ValueError("Separated magnetic support assumption fails")

    def pair(moment):
        scale = c.mu_0*moment**2/(4*math.pi*r**3*c.e)
        return axial(scale, -2*scale)

    return dict(distance_a=distance_a, assumed_support_ceiling_a=radius/c.angstrom,
                bohr_ev=pair(BOHR), matched_ev=pair(MATCHED))


def gaussian_moments(x):
    """SX07. Coefficients of (-a² Laplacian)^n G / G, evaluated exactly."""
    x = Fraction(x)
    p = [Fraction(1)]
    out = []
    for _ in range(7):
        out.append(sum(a*x**j for j, a in enumerate(p)))
        q = [Fraction(0)]*(len(p)+1)
        for j, a in enumerate(p):
            q[j+1] -= a
            q[j] += (Fraction(3, 2)+2*j)*a
            if j:
                q[j-1] -= j*(j+Fraction(1, 2))*a
        p = q
    return out


def profile_witness():
    """SX08–10. R = 4a is a dimensionless counterexample, with no lattice match."""
    def moments(x):
        l = gaussian_moments(x)
        return l[3]-Fraction(7, 2)*l[2], l[6]-7*l[5]+Fraction(49, 4)*l[4]

    mean, variance = moments(0)
    linear, square = moments(4)
    common, split = 1+square/variance, 2*linear
    if mean or variance <= 0 or common**2 >= split**2/variance:
        raise ArithmeticError("Sign witness failed")
    result = []
    for branch in (1, -1):
        ratio = float(common)+branch*float(split)/math.sqrt(variance)

        def integrand(t):
            y = t*t
            poly = 1+branch*y*y*(y-3.5)/math.sqrt(variance)
            return 4*math.exp(4-y)*y*poly**2*np.sinc(4*t/math.pi)/math.sqrt(math.pi)

        checks = []
        for tol in (1e-9, 1e-12):
            value, err = quad(integrand, 0., np.inf, epsabs=tol, epsrel=tol)
            checks.append(dict(tolerance=tol, ratio=value, quadrature_error_estimate=err))
        result.append(dict(branch=branch, overlap_over_gaussian=ratio,
                           isotropic_gap_over_mu0_moment_squared_gaussian=-8*ratio/3,
                           independent_integrals=checks))
    return dict(separation_over_width=4, variance=str(variance), common=str(common),
                numerator=str(split), branches=result)


def report(distance_a):
    return dict(scope="conditional_magnetic_interaction", separated=separated(distance_a),
                dimensionless_counterexample=profile_witness(),
                wvdm_two_body_flip_ev=None, wvdm_exchange_ev=None, material_tc_k=None)
