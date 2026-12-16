"""JV01–10. Conditional positive-spectrum pairing intervals, with infinite tails."""
from fractions import Fraction
from functools import lru_cache
import math

import numpy as np
from scipy import constants as c
from scipy.linalg import eigh

from .pairing_checks import REST, positive

KB = c.k * 1000 / c.e  # meV/K
GAP = REST * 1000 / c.e  # meV, WP01 hypothesis only


def _matrix(d):
    """JV01. d[0] cancels between pairing and normal self-energy."""
    n = len(d) // 2
    i = np.arange(n)
    q = np.sqrt(2*i + 1)
    h = d[np.abs(i[:, None] - i)] + d[i[:, None] + i + 1]
    h[i, i] -= d[0] + 2*np.r_[0., np.cumsum(d[1:n])]
    return h / q[:, None] / q


def _trial(h):
    n = len(h)
    v = np.abs(eigh(h, subset_by_index=(n-1, n-1))[1][:, 0])
    if not np.all(v > 0):
        raise ArithmeticError("Could not construct a strictly positive trial vector")
    return v


def _tail(n, b, s, harmonic):
    """JV04. Upper bounds for tail and squared cross-block norm."""
    tail = s / (2*n+1)
    return tail, tail*(8*b*harmonic/(n*n) + s/(n+1))


@lru_cache
def gamma_bounds(n=128):
    """JV02–04. Exact rational check of a floating trial for the j^-2 kernel."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("Expected an even certificate order")
    j = np.arange(1, 2*n)
    v = _trial(_matrix(np.r_[0., 1./j**2]))
    # Arbitrary positive integers work. Only enclosure width depends on this choice.
    u = [round(float(x)*2**60) for x in v/np.sqrt(2*np.arange(n)+1)]
    if min(u) <= 0:
        raise ArithmeticError("Nonpositive rational certificate")
    scale = math.lcm(*range(1, 2*n))**2
    d = [0] + [scale//(k*k) for k in range(1, 2*n)]
    ratios = []
    for i, x in enumerate(u):
        conv = sum((d[abs(i-m)]+d[i+m+1])*y for m, y in enumerate(u))
        ratios.append(Fraction(conv-2*x*sum(d[1:i+1]), scale*(2*i+1)*x))
    a = max(ratios)
    tail, cross = _tail(n, Fraction(1), Fraction(4),
                        sum(Fraction(1, 2*i+1) for i in range(n//2)))
    if a <= tail:
        raise ArithmeticError("Insufficient certificate order")
    return min(ratios), a + cross/(a-tail)


def _spectrum(energy, mass):
    e, w = (np.asarray(x, dtype=float) for x in (energy, mass))
    if (not e.size or e.ndim != 1 or e.shape != w.shape or
            not np.all(np.isfinite(e) & (e > 0) & np.isfinite(w) & (w >= 0))
            or not np.any(w > 0)):
        raise ValueError("Need positive energies and a nonzero nonnegative measure")
    return e, w


def shift_norm(moment, temperature, gap=GAP):
    """JV05. Common bounded self-adjoint terms are allowed for this norm only."""
    h = 2*math.pi*KB*positive(temperature)
    a, b = 2*positive(moment)/positive(gap)**2, moment/h**2
    split = math.ceil(gap/(math.sqrt(2)*h))
    return a*(3+math.log(2*split-1)) + 2*(a*split+b/split)/(2*split+1)


def eigen_bounds(energy, mass, temperature, n):
    """JV10. Floating enclosures for the unfiltered infinite eigenvalue."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("Expected an even block order")
    e, w = _spectrum(energy, mass)
    h = 2*math.pi*KB*positive(temperature)
    b = float(w @ (e*e))/h**2
    z = h*np.arange(1, 2*n)
    d = np.r_[0., (w*e**2) @ (1/(e[:, None]**2 + z**2))]
    matrix = _matrix(d)
    v = _trial(matrix)
    ratios = (matrix @ v)/v
    a = float(max(ratios))
    s = min(4*b, math.pi*float(w @ e)/h)
    tail, cross = _tail(n, b, s, sum(1/(2*i+1) for i in range(n//2)))
    upper = a + cross/(a-tail) if a > tail else max(a, tail)+math.sqrt(cross)
    return float(min(ratios)), min(upper, b*float(gamma_bounds()[1]))


def temperature_shift(energy, mass, low, high, gap=GAP):
    """JV08–09. Requires a finite lower witness and an infinite upper exclusion."""
    e, w = _spectrum(energy, mass)
    if low == 0:
        return None
    if not 0 < low < high:
        raise ValueError("Invalid temperature enclosure")
    h0, h1 = (2*math.pi*KB*t for t in (low, high))
    s = math.pi*float(w @ e)/h0
    gain = h0**2*float(w @ (e/(e*e+h1*h1))**2)
    loss = shift_norm(float(w @ (e*e)), low/2, gap)
    epsilon = 2*s*math.ceil(s)*loss/gain
    return high*epsilon if epsilon <= 0.5 else None


def interval(energy, mass, *, width_k=0.1, max_n=256):
    """JV07–10. Joint interval for the reference and all allowed WP01 filters."""
    e, w = _spectrum(energy, mass)
    positive(width_k)
    if type(max_n) is not int or max_n < 32 or max_n & (max_n-1):
        raise ValueError("Maximum block order must be a power of two >= 32")
    moment = float(w @ (e*e))
    cap = math.sqrt(float(gamma_bounds()[1])*moment)/(2*math.pi*KB)
    low, high = 0., math.nextafter(cap, math.inf)
    n = 32
    while True:
        # Search the finite lower witness. A failed witness never reduces high.
        probe = high
        while probe-low > width_k/4:
            mid = (probe+low)/2
            if mid in (probe, low):
                raise ArithmeticError("Requested sub-floating interval")
            left, right = eigen_bounds(e, w, mid, n)
            if left-shift_norm(moment, mid) > 1:
                low = mid
            else:
                probe = mid
                if right < 1:
                    high = mid
        # Search the separate infinite upper exclusion from the other side.
        probe = low
        while high-low > width_k and high-probe > width_k/4:
            mid = (probe+high)/2
            if mid in (probe, high):
                raise ArithmeticError("Requested sub-floating interval")
            if eigen_bounds(e, w, mid, n)[1] < 1:
                high = mid
            else:
                probe = mid
        if high-low <= width_k or n >= max_n:
            break
        n *= 2
    return dict(lower_k=low or None, upper_k=high, largest_block=n,
                width_met=high-low <= width_k, moment_ceiling_k=cap,
                max_filter_shift_k=temperature_shift(e, w, low, high))


def threshold(energy, mass, bounds, temperature, max_n):
    """JV10. A query temperature is a reporting choice, never a model input."""
    positive(temperature)
    if bounds["upper_k"] < temperature:
        return "below"
    if (bounds["lower_k"] or 0) >= temperature:
        return "reaches"
    e, w = _spectrum(energy, mass)
    lower, upper = eigen_bounds(e, w, temperature, max_n)
    if lower-shift_norm(float(w @ (e*e)), temperature) > 1:
        return "reaches"
    return "below" if upper < 1 else "unresolved"
