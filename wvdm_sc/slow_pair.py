"""SL01–22. Two-carrier energy bounds with an untruncated phonon cloud."""
from fractions import Fraction as F
import math

from .physics import _check, _positive

# SL09. Per two signs per lattice center. Columns multiply exp(-c Lambda/w).
# c, norm, onsite, neighbor, coupling. The bare hopping cancels by sublattice parity.
TERMS = (
    (0, 1, F(5, 16), F(1, 2), -5),
    (3, 1, F(1, 2), F(1, 2), F(-37, 4)),
    (F(9, 2), F(1, 4), F(1, 8), 0, F(-23, 8)),
    (F(19, 4), F(1, 16), F(1, 16), 0, F(-47, 64)),
    (F(21, 4), F(-1, 16), F(-1, 16), 0, F(33, 64)),
    (F(11, 2), F(-1, 4), F(-1, 8), 0, F(17, 8)),
    (7, 0, F(-1, 2), F(1, 2), 0),
    (10, 0, F(-5, 16), F(1, 2), 0),
)


# SL20. One oscillator per undirected bond.
BOND_TERMS = (
    (0, 1, F(5, 16), F(1, 2), -4),
    (3, 1, F(1, 2), F(1, 2), -7),
    (5, 0, F(-1, 2), F(1, 2), 0),
    (8, 0, F(-5, 16), F(1, 2), 0),
)


def _outward(value, upper):
    rounded = float(value)
    if (rounded < value if upper else rounded > value):
        rounded = math.nextafter(rounded, math.inf if upper else -math.inf)
    if not math.isfinite(rounded):
        raise ValueError("Rescale all energies to a common representable unit")
    return rounded


def _interval(lam, w, u, v, subdivisions, terms):
    """SL08, SL12. All quantities in the strict comparison are rational."""
    norm_lo = norm_hi = num_lo = num_hi = F(0)
    for exponent, norm, onsite, neighbor, coupling in terms:
        x = exponent*lam/(w*subdivisions)
        low = max(0, 1-x)**subdivisions
        high = (1+x)**(-subdivisions)
        energy = onsite*u+neighbor*v+coupling*lam
        norm_lo += min(norm*low, norm*high)
        norm_hi += max(norm*low, norm*high)
        num_lo += min(energy*low, energy*high)
        num_hi += max(energy*low, energy*high)
    quotients = [a/b for a in (num_lo, num_hi) for b in (max(F(1), norm_lo), norm_hi)]
    return min(quotients), max(quotients)


def slow_pair(t, coupling, w, onsite, neighbor, *, lattice):
    """Test the FC09 or SL16 model in one common energy unit. No material mapping."""
    _check(t=t, onsite=onsite, neighbor=neighbor)
    _positive(coupling=coupling, w=w)
    hop, lam, omega, u, v = [F(str(x)) for x in (t, coupling, w, onsite, neighbor)]
    if lattice == "star":
        # SL04. Minimize the single-electron lower bound on [-4,4].
        x = min(4, 13*hop/(2*lam))
        local = -2*lam-13*omega/2-hop*x+lam*x*x/13
        square = -max(lam+4*hop, 5*lam)
        terms = TERMS
    elif lattice == "bond":
        # SL17. Each edge has its own shared coordinate.
        local = -4*hop-lam-8*omega
        square = -4*hop-4*lam
        terms = BOND_TERMS
    else:
        raise ValueError("Select star or bond oscillators")
    edge = 2*max(local, square)
    lo, hi = _interval(lam, omega, u, v, 32, terms)
    return dict(lattice=lattice, inputs=dict(t=t, coupling=coupling, phonon=w, onsite=onsite, neighbor=neighbor),
                separated_lower=_outward(edge, False),
                separated_local_lower=_outward(2*local, False),
                separated_square_lower=_outward(2*square, False),
                trial_interval=[_outward(lo, False), _outward(hi, True)],
                guaranteed_energy_gain_lower=_outward(edge-hi, False) if hi < edge else None,
                status="below_two_separated_carriers" if hi < edge else "unresolved",
                scope="Zero momentum, combined d symmetry. Auxiliary model only.",
                material_pair_binding_ev=None, material_tc_k=None)
