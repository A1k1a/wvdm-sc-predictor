"""WX01–11. Coherent source-free fields and conditional equal-energy exchange."""
from math import pi, sqrt

import numpy as np
from scipy import constants as c

from .orientation import PAULI
from .physics import _positive

K0 = c.m_e*c.c/c.hbar                  # Test carrier, inverse metres.
PAULI4 = np.concatenate((np.eye(2)[None], PAULI))


def plus(n):
    """Positive eigenvector of sigma.n away from the south pole."""
    x, y, z = n
    if z < 0 or not np.isclose(n@n, 1, atol=1e-13, rtol=0):
        raise ValueError("Unit direction in the upper hemisphere required")
    return np.array([1+z, x+1j*y])/sqrt(2*(1+z))


def reverse(v):
    return 1j*PAULI[1]@v.conj()


def wave(n, w):
    return 2*np.outer(plus(n), w.conj())


def unpack(z):
    """WX04. Return P+iQ followed by E+iB in the original real field convention."""
    return np.einsum("aij,...ji->...a", PAULI4, z)/2


def envelope(ratio, samples, transverse=False):
    """WX05 and WX11. Reconstruct the real fields before taking products.

    The phase mesh spans one fast period and one slow beat. Derivatives
    below are in units of K0 with respect to ct and the three coordinates.
    """
    if type(samples) is not int or samples < 5 or not 0 < ratio < 1:
        raise ValueError("Unresolved phases or invalid wave vector")
    phase = 2*pi*np.arange(samples)/samples
    n = np.array([[s*ratio/2, 0., sqrt(1-(ratio/2)**2)] for s in (-1, 1)])
    waves = [wave(v, reverse(plus(v)) if transverse else np.array([1., 0.])) for v in n]
    modes = np.exp(1j*(phase[None, :, None]+phase[:, None, None]*np.arange(2)))
    pieces = modes[..., None, None]*np.array(waves)/sqrt(2)
    z = unpack(pieces.sum(axis=2))
    p, f = z[..., 0], z[..., 1:]
    dz = unpack(1j*np.einsum("xykij,ka->xyaij", pieces, np.column_stack((-np.ones(2), n))))
    div = np.trace(dz[..., 1:, 1:], axis1=-2, axis2=-1)
    curl = (dz[..., [2, 3, 1], [3, 1, 2]]-dz[..., [3, 1, 2], [2, 3, 1]])
    scalar = dz[..., 0, 0]+div
    vector = dz[..., 0, 1:]+dz[..., 1:, 0]+1j*curl
    energy = (abs(p)**2+(abs(f)**2).sum(axis=-1))/2
    flux = np.cross(f.real, f.imag)+p.real[..., None]*f.real+p.imag[..., None]*f.imag
    profile = energy.mean(axis=1)
    beat = 2*np.mean(profile*np.exp(-1j*phase))
    expected = 1-(ratio/2)**2
    error = max(float(np.max(abs(scalar))), float(np.max(abs(vector))))
    if (error > 1e-12 or abs(profile.mean()-1) > 1e-12 or
            abs(abs(beat)-(expected if transverse else sqrt(expected))) > 1e-12):
        raise ArithmeticError("Unresolved field equations or envelope")
    return dict(samples=samples, transverse=transverse, max_field_residual=error,
                energy_contrast=float(abs(beat)), mean_energy=float(profile.mean()),
                mean_flux_over_cu=flux.mean(axis=(0, 1)).tolist(),
                max_abs_charge_mean=float(np.max(abs(div.real.mean(axis=1)))),
                peak_abs_charge=float(np.max(abs(div.real))),
                peak_abs_pivot=float(np.max(abs(p.real))))


def vertices(left, right):
    """Transition density and three current components in units of -e and -ec."""
    return np.einsum("i,kij,j->k", left.conj(), PAULI4, right)


def contraction(v, w):
    # The conjugate legs are supplied by the states at the two vertices.
    return v[0]*w[0]-v[1:]@w[1:]


def pair_matrices(ratio, count):
    """WX08. Matrices in e²/(epsilon_0 V kappa²); omit only direct q=0."""
    if type(count) is not int or count < 4 or count % 2 or not 0 < ratio < 1:
        raise ValueError("Even angular set and 0 < kappa/K < 1 required")
    phi = 2*pi*np.arange(count)/count
    n = np.column_stack((ratio*np.cos(phi), ratio*np.sin(phi),
                         np.full(count, sqrt(1-ratio**2))))
    states = [(plus(v), reverse(plus(v))) for v in n]
    direct = np.zeros((count, count), complex)
    swap = np.zeros_like(direct)
    for i, (p, tp) in enumerate(states):
        for j, (k, tk) in enumerate(states):
            if i != j:
                q = n[j]-n[i]
                direct[i, j] = ratio**2*contraction(vertices(p, k), vertices(tp, tk))/(q@q)
            q = n[j]+n[i]
            swap[i, j] = ratio**2*contraction(vertices(p, tk), vertices(tp, k))/(q@q)
    return direct, swap


def harmonics(ratio, count):
    direct, swap = pair_matrices(ratio, count)
    index = np.arange(count)
    theta = 2*pi*index/count
    expected = -(index*(count-index))
    dft = np.exp(1j*np.outer(index, theta))
    shift = dft@direct[0]-direct[0].sum()
    # Keep the much smaller crossed term separate.
    cross = dft@swap[0]-swap[0].sum()
    exact = -2*ratio**2/(4-4*ratio**2*np.sin(theta/2)**2)
    error = max(float(np.max(abs(shift-expected))), float(np.max(abs(swap[0]-exact))))
    if error > 1e-10 or np.max(abs(cross.imag)) > 1e-12:
        raise ArithmeticError("Unresolved angular sum")
    return dict(directions=count, direct_shift=expected.tolist(), crossed_shift=cross.real.tolist(),
                max_error=error, analytic_ordering_certified=bool(count*ratio**2 < 1-ratio**2),
                symmetric_minimum=int(np.argmin((shift+cross).real)),
                antisymmetric_minimum=int(np.argmin((shift-cross).real)))


def report(period_a):
    from .batch import theory_version
    _positive(period_a=period_a)
    ratio = 2*pi/(period_a*c.angstrom*K0)
    if ratio >= 1:
        raise ValueError("Probe requires a beat wave vector smaller than the carrier")
    scale = c.e/(2*c.epsilon_0*K0**2*c.angstrom**3)
    dilation = period_a*c.angstrom*2*K0
    return dict(theory_version=theory_version(), period_a=period_a, kappa_over_carrier=ratio,
                simultaneous_dilation=dilation, remaining_energy_fraction=1/dilation,
                field_checks=[envelope(ratio, n, tr) for tr in (False, True) for n in (8, 32)],
                static_exchange_times_volume_ev_a3=-scale,
                label_triplet_minus_singlet_times_volume_ev_a3=2*scale,
                angular_checks=[harmonics(ratio, n) for n in (4, 8, 12, 16)],
                hypothesis="Normalized energy and flux assigned -e, extra fermionic statistics",
                charge_from_field_c=None, physical_spin_exchange_ev=None, material_tc_k=None)
