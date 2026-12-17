"""WF01–14. Conditional guided electromagnetic modes and mobile controls."""
from math import hypot, pi, sqrt

import numpy as np
from scipy import constants as c
from scipy.integrate import quad

from .physics import _positive
from .virtual_exchange import moment

RADIUS = c.hbar/(2*c.m_e*c.c)


def fields(modes, samples, circular=True):
    """WF06. Dimensionless E, cB in a transported transverse frame.

    Use the positive one-photon energy normalization. Integrate against
    dtheta/(2 pi). The stored fields have already been divided by sqrt(E).
    """
    if type(modes) is not int or type(samples) is not int or modes < 2 or samples <= 2*modes:
        raise ValueError("Insufficient modes or angular resolution")
    theta = 2*pi*np.arange(samples)/samples
    labels = [(s, h, n) for s in (1, -1) for h in (1, -1) for n in range(modes)]
    electric, magnetic = [], []
    for s, h, n in labels:
        p = (np.array([1., 1j*h])/sqrt(2) if circular
             else np.array([float(h == 1), float(h == -1)]))
        field = np.exp(1j*s*(n+.5)*theta[:, None])*p
        electric.append(field)
        magnetic.append(s*field[:, ::-1]*[-1, 1])
    e, b = np.array(electric), np.array(magnetic)

    def gram(x, y):
        return np.einsum('mai,nai->amn', x.conj(), y)

    energy = (gram(e, e)+gram(b, b))/2
    flow = gram(e, b[..., ::-1]*[1, -1])
    return theta, labels, energy, (flow+flow.conj().transpose(0, 2, 1))/2


def probe(modes, samples, circular=True):
    """WF07–09. Reconstruct the dipoles and transition residues from E and B."""
    theta, labels, f, j = fields(modes, samples, circular)
    x = np.stack((np.cos(theta), np.sin(theta)))
    dipole = -np.einsum('ia,amn->imn', x, f)/samples
    error = float(np.max(abs(f.mean(axis=0)-np.eye(len(labels)))))
    gaps = np.array([n for _, _, n in labels])
    # dF/dt + dJ/dtheta = 0 in units of c/R, j in units of c.
    derivative = np.fft.ifft(1j*np.fft.fftfreq(samples, 1/samples)[:, None, None]
                             *np.fft.fft(j, axis=0), axis=0)
    continuity = np.max(abs(1j*(gaps[:, None]-gaps)*f+derivative))
    ground = np.flatnonzero(gaps == 0)
    residues = []
    for idx in ground:
        s, h, _ = labels[idx]
        weights = []
        for k in range(1, modes):
            a = dipole[:, idx, :][:, gaps == k]
            weights.append(float((a@a.conj().T)[0, 1].imag))
        residues.append(dict(direction=s, polarization=h, v_over_e2r2=weights,
                             current_over_c=float(j[:, idx, idx].mean().real)))
    # A Fourier mode raising a clockwise ground state. A sharp angular
    # position would give a unitary here. Test only the bottom edge.
    shift = np.mean(np.exp(1j*theta)[:, None, None]*f, axis=0)
    comm = shift.conj().T@shift-shift@shift.conj().T
    mixed = np.not_equal.outer([s for s, _, _ in labels], [s for s, _, _ in labels])
    return dict(modes=modes, samples=samples, circular=circular,
                normalization_error=error, continuity_error=float(continuity),
                direction_flip_norm=float(np.max(abs(dipole[:, mixed]))),
                commutator_on_first_ground=float(comm[0, 0].real), residues=residues)


def retarded(distance_a, tolerance):
    """WF10–12. The two coefficients multiply s1*s2 in perpendicular geometries."""
    _positive(distance_a=distance_a, tolerance=tolerance)
    r = distance_a*c.angstrom
    if r <= 2*RADIUS:
        raise ValueError("Disjoint rings required")
    h = RADIUS/r
    gap = c.hbar*c.c/RADIUS
    a = c.e*RADIUS/2
    k = 1/(4*pi*c.epsilon_0*r**3)
    raw = a**4*k*k/(gap*c.e)
    factor = 4*raw*h**3/pi
    p, q = [1, 1, 1], [2, 2]
    pp, pq = np.convolve(p, p), np.convolve(p, q)

    def integrate(poly):
        value, err = quad(lambda x: np.exp(-2*x)*x*x*np.polynomial.polynomial.polyval(
            x, poly)/(1+(h*x)**2)**2, 0, np.inf, epsabs=tolerance, epsrel=tolerance)
        high = float(moment(poly, 2))
        low = high-2*h*h*float(moment(poly, 4))
        if (not low-err <= value <= high+err or err > tolerance*max(1, value)
                or not 0 < value < np.inf):
            raise ArithmeticError("Retarded integral failed the independent moment check")
        return factor*value

    bound = factor*float(moment(pp, 2)+moment(pq, 2))
    if not 0 < bound < np.inf:
        raise ArithmeticError("Unresolved energy scale")
    return dict(tolerance=tolerance, static_axial_ev=raw, static_in_plane_ev=-2*raw,
                retarded_axial_ev=integrate(pp), retarded_in_plane_ev=-integrate(pq),
                arbitrary_shape_abs_bound_ev=bound)


def mobile(t, u, v, j):
    """WF13. Equivalent sites. All inputs and energies in the same units."""
    if not np.isfinite([t, u, v, j]).all() or u <= v:
        raise ValueError("Finite equivalent-site parameters with U > V required")
    cost = u-v+j
    size = hypot(cost, 4*t)
    gap = 8*t*t/(size+cost) if cost > 0 else (size-cost)/2
    return dict(singlet=v-j-gap, other_singlets=[u, v-j+(size+cost)/2],
                triplets=[v+j, v-j, v+j], t0_minus_s=gap,
                unique_singlet=bool(gap > 0 and gap+2*j > 0))


def report(distance_a):
    """Keep the exact selection rule separate from a particular charge map."""
    from .batch import theory_version
    version = theory_version()
    runs = [retarded(distance_a, t) for t in (1e-8, 1e-12)]
    bound = runs[-1]["arbitrary_shape_abs_bound_ev"]
    # FC16 comparison only. Do not form a sub-resolution subtraction.
    t, u, v = .482, 4.995, 1.109
    return dict(theory_version=version, distance_a=distance_a, material_tc_k=None,
                wvdm_spin_exchange_ev=None, spin_assignment=None,
                assumption="Guided one-photon sector with charge proportional to normalized energy",
                radius_a=RADIUS/c.angstrom, gap_ev=c.hbar*c.c/(RADIUS*c.e),
                current_moment_in_bohr=c.m_e*c.c*RADIUS/c.hbar,
                field_checks=[probe(4, 32), probe(8, 64), probe(4, 32, False)],
                orientation_interactions=runs,
                mobile_control=dict(input_t_ev=t, input_u_ev=u, input_v_ev=v,
                                    conventional_gap_ev=mobile(t, u, v, 0.)["t0_minus_s"],
                                    splitting_change_bound_ev=2*bound,
                                    worst_threshold_ev=sqrt(bound*(u-v+bound)/2)))
