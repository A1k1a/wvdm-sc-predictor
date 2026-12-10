"""Necessary conditions and counterexamples. No material transition estimator."""
import math

import numpy as np
from scipy import constants as c
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal

REST = c.m_e*c.c**2
OMEGA = REST/c.hbar
PERIOD = c.h/REST
RADIUS = c.c/(2*OMEGA)
COULOMB = c.e**2/(4*math.pi*c.epsilon_0)


def positive(x):
    if isinstance(x, bool) or not math.isfinite(x) or x <= 0:
        raise ValueError("Expected a finite positive scale")
    return x


def charge_window(radius_m):
    """Finite-time Gauss charge bound for the smooth scalar-only extension."""
    volume = 4*math.pi*positive(radius_m)**3/3
    time = 2*math.sqrt(2*c.epsilon_0*REST*volume)/(c.c*c.e)
    return dict(radius_m=radius_m, max_seconds_for_unit_mean_charge=time,
                max_cycles=time/PERIOD)


def phonon_response(wavenumber_cm):
    """Single undamped oscillator normalized to its own static susceptibility."""
    energy = c.h*c.c*100*positive(wavenumber_cm)
    ratio = energy/REST
    if ratio == 1:
        raise ValueError("Lossless resonance is singular")
    return dict(wavenumber_cm=wavenumber_cm, energy_mev=energy/c.e*1000,
                signed_real_drive_ratio=ratio**2/(ratio**2-1),
                imaginary_axis_ratio=ratio**2/(ratio**2+1),
                fractional_detuning_for_difference_drive=ratio)


def vacuum_channel(distance_a):
    """Retarded resonant exchange and off-resonant dispersion, distinct controls."""
    r = positive(distance_a)*c.angstrom
    x = OMEGA*r/c.c
    # Identical weak electric dipoles. Exchange in units of single-emitter
    # decay rate and mutual damping in the same units, for both eigenaxes.
    axes = {}
    for name, u2 in (("transverse", 0), ("longitudinal", 1)):
        a, b = 1-u2, 1-3*u2
        exchange = 3/4*(-a*math.cos(x)/x+b*(math.sin(x)/x**2+math.cos(x)/x**3))
        damping = 3/2*(a*math.sin(x)/x+b*(math.cos(x)/x**2-math.sin(x)/x**3))
        axes[name] = dict(exchange_over_decay=exchange, mutual_over_decay=damping,
                          slow_decay_over_single=1-abs(damping))
    # Positive unit oscillator budget at or above OMEGA, ordinary dipole response.
    # Volume polarizability includes the factor 1/(4 pi epsilon_0).
    alpha0 = COULOMB/(c.m_e*OMEGA**2)
    def integrand(t):
        return math.exp(-2*t)*(3+6*t+5*t*t+2*t**3+t**4)/(1+(t/x)**2)**2
    integral, error = quad(integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12)
    dispersion = c.hbar*c.c*alpha0**2*integral/(math.pi*r**7)
    return dict(distance_a=distance_a, kr=x, resonant_axes=axes,
                integral=integral, quadrature_error=error,
                max_dispersion_magnitude_ev=dispersion/c.e,
                vacuum_repulsion_ev=COULOMB/(r*c.e),
                dispersion_fraction=dispersion*r/COULOMB)


def ring_sector(n, spacing_a, flux, momentum):
    """Hard-core ring. Lowest symmetric and antisymmetric spatial energies.

    Flux is in h/e, momentum is the integer total translation sector.
    The relative open chain has no double occupancy. Reflection parity
    times (-1)**momentum gives spatial exchange parity.
    """
    if type(n) is not int or n < 4 or type(momentum) is not int or not math.isfinite(flux):
        raise ValueError("Need an integer ring size >=4, integer momentum and finite flux")
    a = positive(spacing_a)*c.angstrom
    hop = c.hbar**2/(2*c.m_e*a*a*c.e)
    d = np.arange(1, n)
    chord = a*np.sin(np.pi*d/n)/math.sin(math.pi/n)
    diagonal = 4*hop+COULOMB/(chord*c.e)
    off = np.full(n-2, -2*hop*math.cos(math.pi*(momentum+2*flux)/n))
    # For even n, changing the hopping sign preserves reflection parity.
    # For odd n it interchanges the two parities. Diagonal degeneracy at
    # zero hopping is immaterial for the two lowest partner energies.
    values, vec = eigh_tridiagonal(diagonal, off, select="i", select_range=(0, 1))
    swap = momentum%2 ^ int(n%2 and off[0] > 0)
    return dict(singlet_ev=float(values[swap]), triplet_ev=float(values[1-swap]),
                mean_chord_a=float((vec[:, 0]**2)@chord/c.angstrom))


def ring_ground(n, spacing_a, flux):
    rows = [ring_sector(n, spacing_a, flux, m) for m in range(n)]
    best = min(rows, key=lambda row: min(row["singlet_ev"], row["triplet_ev"]))
    singlet = min(row["singlet_ev"] for row in rows)
    triplet = min(row["triplet_ev"] for row in rows)
    return dict(flux_over_h_e=flux, ground_ev=min(singlet, triplet),
                singlet_ev=singlet, triplet_ev=triplet, mean_chord_a=best["mean_chord_a"])


def bridge_geometry(span_a, height_a):
    """Equal radial forces on a shared harmonic bridge, with independent axes.

    A positive normalized cross energy raises the two-source energy relative
    to the two independent relaxations. No stiffness magnitude is assumed.
    """
    half = positive(span_a)/2
    if not math.isfinite(height_a):
        raise ValueError("Expected finite bridge height")
    h = abs(height_a)
    return dict(span_a=span_a, height_a=h,
                equal_stiffness_cross_in_force_squared_over_k=(half**2-h**2)/(half**2+h**2),
                attraction_requires_k_parallel_over_k_perp_above=(half/h)**2 if h else None,
                attractive_possible_for_positive_stiffness=bool(h))


def harmonic_cross(force_1, force_2, stiffness):
    """Exact static cross energy after relaxation, in the caller's consistent units."""
    f, g, k = (np.asarray(x, dtype=float) for x in (force_1, force_2, stiffness))
    if (f.ndim != 1 or not f.size or g.shape != f.shape or k.shape != (f.size, f.size)
            or not all(np.isfinite(x).all() for x in (f, g, k)) or not np.array_equal(k, k.T)):
        raise ValueError("Expected compatible finite forces and symmetric stiffness")
    # Remove rigid translations before calling. Never regularize an unstable mode.
    try:
        lower = np.linalg.cholesky(k)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Stiffness must be positive definite on the active subspace") from exc
    return -float(np.linalg.solve(lower, f) @ np.linalg.solve(lower, g))


def bond_ring(n, flux):
    """Fast independent bond oscillators, only the leading induced operator.

    Energies in lambda = g^2/(2K), never assigned a material value. The ordered
    up/down basis includes double occupancy. Construct B on both coordinates
    before squaring so pair transfer and exchange emerge from the same vertex.
    """
    if type(n) is not int or n < 4 or not math.isfinite(flux):
        raise ValueError("Expected an integer ring size >=4 and finite flux")
    phase = np.exp(-2j*np.pi*flux/n)
    one = np.zeros((n, n), complex)
    two = np.zeros((n*n, n*n), complex)
    identity = np.eye(n)
    for i in range(n):
        j = (i+1)%n
        b = np.zeros_like(one)
        b[j, i], b[i, j] = phase, phase.conjugate()
        one -= b@b
        total = np.kron(b, identity)+np.kron(identity, b)
        two -= total@total
    same = np.arange(n)*(n+1)
    separate = np.setdiff1d(np.arange(n*n), same)
    e1 = np.linalg.eigvalsh(one)[0]
    e2 = np.linalg.eigvalsh(two)[0]
    return dict(flux_over_h_e=flux, single=float(e1), ground=float(e2),
                binding_vs_two_singles=float(2*e1-e2),
                distinct_site_min=float(np.linalg.eigvalsh(two[np.ix_(separate, separate)])[0]),
                pair_transfer=[float(two[n+1, 0].real), float(two[n+1, 0].imag)])


def chain_binding_ev(t, lam, onsite, neighbor):
    """Infinite 1D fast-bond model, dilute singlet at zero total momentum.

    Supply all four energies independently in eV. A zero result denotes
    absence of a level strictly below the two-particle continuum in this model.
    """
    from scipy.optimize import brentq

    if not all(math.isfinite(v) and v >= 0 for v in (t, lam, onsite, neighbor)):
        raise ValueError("Supply nonnegative finite energies")
    d = onsite-4*lam
    w = neighbor-2*lam
    if t == 0:
        return max(0., -d, -w)
    a, b = d+4*t, w+2*t
    if a >= 0 and b >= 0 and a*b >= 8*t*t:
        return 0.

    def lowest(binding):
        # Eliminate the semi-infinite relative-coordinate tail exactly.
        diag = b+(binding+math.sqrt(binding*(8*t+binding)))/2
        return np.linalg.eigvalsh([[a+binding, -math.sqrt(8)*t],
                                  [-math.sqrt(8)*t, diag]])[0]

    # The threshold matrix grows at least as fast as binding times identity.
    start = lowest(0.)
    if start >= 0:
        raise ArithmeticError("Threshold sign unresolved at machine precision")
    return brentq(lowest, 0., -2*start, xtol=np.finfo(float).tiny, maxiter=2048)
