"""WB07–08. A necessary phonon scale from the total coupling alone."""
from fractions import Fraction as Q

from .physics import _positive


def _atan_bounds(n):
    terms = [Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(11)]
    return sum(terms[:-1]), sum(terms)


def pi_bounds():
    a, b = _atan_bounds(5)
    c, d = _atan_bounds(239)
    return 16*a-4*d, 16*b-4*c


# Exact SI definitions. Ordinary frequency f = 1 THz sets only the unit.
UNIT_K = Q("6.62607015e-34")*10**12/Q("1.380649e-23")
PI_LO = pi_bounds()[0]


def row_ceiling(coupling, kelvin_per_thz, m):
    """WB07. Every summand rounds up. Tail is a positive integral bound."""
    if type(m) is not int or m < 1 or coupling <= 0 or kelvin_per_thz <= 0:
        raise ValueError("Positive coupling, temperature and integer split required")
    x2 = (UNIT_K/(2*PI_LO*Q(kelvin_per_thz)))**2
    a, b = x2.numerator, x2.denominator
    unit = 10**15
    total = 0
    for j in range(1, m+1):
        denominator = (4*j*j-1)*(a+b*j*j)
        total += (unit*4*j*a+denominator-1)//denominator
    return Q(str(coupling))*(Q(total, unit)+2*x2/(3*m*m))


def scale(coupling, m):
    """Smallest found excluded positive integer microkelvin per THz."""
    _positive(coupling=coupling)
    low, high = 0, 10**6
    for _ in range(32):
        if row_ceiling(coupling, Q(high, 10**6), m) < 1:
            break
        high *= 2
    else:
        raise ArithmeticError("Could not verify an upper exclusion")
    while high-low > 1:
        mid = (low+high)//2
        if row_ceiling(coupling, Q(mid, 10**6), m) < 1:
            high = mid
        else:
            low = mid
    return dict(split=m, excluded_microkelvin_per_thz=high)
