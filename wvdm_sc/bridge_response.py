"""Zero-temperature harmonic bridge controls. Energies in eV, lengths in Å."""
import math

import numpy as np
from scipy import constants as c

from .pairing_checks import positive


def displacement_scan(step_a, energy_ev, hopping_ev):
    """Matched gauge samples at (-2h,-h,0,h,2h). Keep both resolutions."""
    h = positive(step_a)
    values = np.asarray([energy_ev, hopping_ev], dtype=float)
    if values.shape != (2, 5) or not np.isfinite(values).all():
        raise ValueError("Need five finite energies and five real signed hoppings")
    rows = []
    for i in (2, 1):
        left, right = values[:, 2-i], values[:, 2+i]
        slope = (right-left)/(2*i*h)
        curvature = ((right-values[:, 2])+(left-values[:, 2]))/(i*h)**2
        rows.append(dict(step_a=i*h, force_ev_a=-float(slope[0]),
                         stiffness_ev_a2=float(curvature[0]),
                         g_ev_a=float(slope[1]), curvature_ev_a2=float(curvature[1])))
    return rows


def pole_fraction(gap, transfer):
    """Imaginary-axis response divided by the static value, same energy units."""
    positive(gap)
    if not math.isfinite(transfer):
        raise ValueError("Need finite transfer")
    return (gap/math.hypot(gap, transfer))**2


def bond_kernel(stiffness_ev_a2, mass_u, g_ev_a, curvature_ev_a2, transfer_ev):
    """Coefficients of minus B B for one independent oscillator, second order."""
    k = positive(stiffness_ev_a2)
    mass = positive(mass_u)*c.atomic_mass
    if not all(math.isfinite(x) for x in (g_ev_a, curvature_ev_a2)):
        raise ValueError("Need both signed derivatives")
    w = c.hbar*math.sqrt(k*c.e/c.angstrom**2/mass)/c.e
    variance = w/(2*k)
    shift = curvature_ev_a2*variance/2
    return dict(phonon_ev=w, variance_a2=variance, hopping_shift_ev=shift,
                linear_ev=g_ev_a**2/(2*k)*pole_fraction(w, transfer_ev),
                quadratic_ev=shift**2/w*pole_fraction(2*w, transfer_ev),
                stable_all_bond_sectors=k > 2*abs(curvature_ev_a2))


def sector_shift_ev(stiffness_ev_a2, phonon_ev, g_ev_a, curvature_ev_a2, b):
    """Exact oscillator ground shift for fixed hopping eigenvalue b."""
    k = positive(stiffness_ev_a2)
    w = positive(phonon_ev)
    if b not in (-2, -1, 0, 1, 2) or not math.isfinite(g_ev_a):
        raise ValueError("Invalid spinful bond sector or slope")
    kb = positive(k-b*curvature_ev_a2)
    return -w*b*curvature_ev_a2/(2*k*(1+math.sqrt(kb/k))) - (b*g_ev_a)**2/(2*kb)


def quadratic_dimer_margin_ev(stiffness_ev_a2, phonon_ev, curvature_ev_a2, hopping_ev):
    """Signed 2E1-E2-E0 on independent identical dimers, g=U=V=0."""
    if not math.isfinite(hopping_ev):
        raise ValueError("Need finite hopping")

    def energy(n):
        return min(sector_shift_ev(stiffness_ev_a2, phonon_ev, 0, curvature_ev_a2, b)
                   - hopping_ev*b for b in (-n, n))

    return 2*energy(1)-energy(2)


def quadratic_dimer_ceiling_ev(phonon_ev):
    """Strict supremum with stable quadratic sectors and nonnegative U,V."""
    return positive(phonon_ev)*(math.sqrt(2)-1)/2
