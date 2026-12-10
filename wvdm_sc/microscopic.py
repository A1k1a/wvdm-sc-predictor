"""Conditional tests of a double-loop electron picture. No material Tc fit.

Only the leading loop geometry and apparent charge estimate are taken from
Williamson & van der Mark (1997). See docs/MICROSCOPIC_TESTS.md for assumptions.
"""
import math

import numpy as np
from scipy import constants as c
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from .field_response import twist_response

REST_EV = c.m_e * c.c**2 / c.e
HBARC = c.hbar * c.c / (c.e * c.angstrom)  # eV angstrom
MU_B = c.e * c.hbar / (2 * c.m_e)


def positive(x):
    if type(x) not in (float, int) or not math.isfinite(x) or x <= 0:
        raise ValueError("Expected a finite positive scale")
    return x


def single_electron():
    wavelength = c.h / (c.m_e * c.c)
    radius = wavelength / (4 * math.pi)
    # Eq. (5) of the original paper assumes a particular field distribution.
    charge = math.sqrt(3 * c.epsilon_0 * c.hbar * c.c) / (2 * math.pi)
    return dict(input_rest_ev=REST_EV, wavelength_m=wavelength, radius_m=radius,
                angular_momentum_over_hbar=radius * c.m_e * c.c / c.hbar,
                estimated_abs_charge_over_e=charge / c.e,
                implied_alpha=charge**2 / (4 * math.pi * c.epsilon_0 * c.hbar * c.c),
                observed_alpha=c.alpha)


def kinetic_ev(k_inv_angstrom):
    """Free relativistic energy above rest, rationalized for small k."""
    pc = HBARC * np.asarray(k_inv_angstrom)
    return pc**2 / (np.hypot(REST_EV, pc) + REST_EV)


def loop_translation_ev(radius_m, k_inv_angstrom):
    """Conditional boost of a loop with rest energy hbar*c/(2R)."""
    radius = positive(radius_m) / c.angstrom
    k = np.asarray(k_inv_angstrom)
    return 2*HBARC*radius*k**2 / (np.hypot(1, 2*radius*k) + 1)


def density_limit(density_per_angstrom3):
    """One isotropic mobile species, two spin states, exclusion, zero temperature."""
    k = (3 * math.pi**2 * positive(density_per_angstrom3))**(1/3)
    return dict(density_per_angstrom3=density_per_angstrom3, k_inv_angstrom=k,
                kinetic_fermi_ev=float(kinetic_ev(k)),
                loop_boost_ev=float(loop_translation_ev(single_electron()["radius_m"], k)),
                nonrelativistic_ev=(HBARC*k)**2/(2*REST_EV))


def box_addition(density_per_angstrom3, electrons):
    """Exact free box removal/addition energies above rest at fixed volume."""
    if type(electrons) is not int or electrons < 1:
        raise ValueError("Expected a positive integer electron count")
    side = (electrons / positive(density_per_angstrom3))**(1/3)
    # Expand until every omitted momentum lies above the first empty state.
    bound = math.ceil((3*(electrons+1)/(8*math.pi))**(1/3))
    while True:
        squares = np.arange(-bound, bound+1)**2
        shells = (squares[:, None, None] + squares[None, :, None] + squares).ravel()
        i, j = (electrons-1)//2, electrons//2
        levels = np.partition(shells, [i, j])
        if levels[j] < (bound+1)**2:
            break
        bound += 1
    energies = kinetic_ev(2*math.pi*np.sqrt(levels[[i, j]])/side)
    return dict(electrons=electrons, side_angstrom=side,
                removal_ev=float(energies[0]), addition_ev=float(energies[1]))


def free_orbit(frequency_t):
    """Test the bare dispersion using only the area of a circular orbit."""
    k = math.sqrt(2*c.e*positive(frequency_t)/c.hbar)*c.angstrom
    energy = float(kinetic_ev(k))
    return dict(bare_depth_mev=1000*energy, bare_cyclotron_mass_me=1+energy/REST_EV)


def vacuum_terms(distance_angstrom):
    """Vacuum monopole and most attractive classical point dipoles of magnitude mu_B."""
    r = positive(distance_angstrom) * c.angstrom
    electric = c.e/(4*math.pi*c.epsilon_0*r)
    magnetic = -2*c.mu_0*MU_B**2/(4*math.pi*r**3*c.e)
    return dict(distance_angstrom=distance_angstrom, repulsion_ev=electric,
                best_dipole_ev=magnetic, attraction_fraction=-magnetic/electric,
                minimum_net_ev=electric+magnetic)


def two_body_control(size, spacing_angstrom, steps):
    """Two mobile charges on an auxiliary periodic cubic grid, total momentum zero.

    Exclude coincident sites, where the far-field expansion is inapplicable.
    Minimize the dipole term independently at every separation to favor binding.
    Twist h is a single-electron boundary phase per x hop, not a pair phase.
    """
    if type(size) is not int or size < 4:
        raise ValueError("Use a periodic size of at least four sites per axis")
    a = positive(spacing_angstrom)
    if vacuum_terms(a)["minimum_net_ev"] <= 0:
        raise ValueError("Spacing is outside the repulsive far-field control")
    t = HBARC**2/(2*REST_EV*a*a)
    sites = np.arange(size**3).reshape((size,)*3)
    coord = np.indices(sites.shape).reshape(3, -1)[:, 1:]
    distances = a*np.linalg.norm(np.minimum(coord, size-coord), axis=0)
    v = np.array([vacuum_terms(float(r))["minimum_net_ev"] for r in distances])
    diagonal = diags(12*t+v)
    hops = []
    for axis in range(3):
        source = sites.ravel()[1:]
        target = np.roll(sites, -1, axis=axis).ravel()[1:]
        keep = target != 0
        hop = coo_matrix((np.ones(keep.sum()), (source[keep]-1, target[keep]-1)),
                         shape=(len(v), len(v))).tocsr()
        hops.append(hop+hop.T)
    base = diagonal-2*t*(hops[1]+hops[2])

    def ground(h):
        operator = base-2*t*math.cos(h)*hops[0]
        energy, state = eigsh(operator, k=1, which="SA", v0=np.ones(len(v)))
        psi = state[:, 0]
        return float(energy[0]), float((psi**2)@distances), float(np.linalg.norm(operator@psi-energy[0]*psi))

    zero, mean_r, residual = ground(0)
    # The relative operator depends on cos(h), so the odd response vanishes identically.
    samples = []
    for h in steps:
        if positive(h)*size >= math.pi/2:
            raise ValueError("Use small twists within the selected total momentum branch")
        value = ground(h)[0]
        samples.append(dict(rad_per_link=h, plus_ev=value, minus_ev=value))
    response = twist_response("x", zero, size**3, samples)
    return dict(size=size, spacing_angstrom=a, hopping_ev=t, potential_lower_bound_ev=float(v.min()),
                ground_ev_above_free_threshold=zero, mean_separation_angstrom=mean_r,
                eigen_residual_ev=residual, electron_twist_samples=samples,
                electron_twist_response=response, material_tc_k=None)
