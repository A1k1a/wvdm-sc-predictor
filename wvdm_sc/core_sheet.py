"""PL01–08. Conditional electric dipoles on a single layer of fixed sites."""
import math

import numpy as np
from scipy import constants as c

from .pairing_checks import OMEGA, REST
from .physics import _positive, _check

KE = 1/(4*math.pi*c.epsilon_0)
POLAR = c.e**2/(c.m_e*OMEGA**2)


def shared_metric(qx, qy):
    """PL08. Kinetic weight of two shared oxygen displacements per Cu."""
    if not all(math.isfinite(x) for x in (qx, qy)):
        raise ValueError("Need finite lattice momenta")
    return 1+(math.cos(qx)+math.cos(qy))/2


def field_slopes(a, b, height, shells):
    """PL06. Signed static field derivatives in V/m², lengths in angstroms."""
    _positive(a=a, b=b)
    if not math.isfinite(height) or type(shells) is not int or shells < 1:
        raise ValueError("Need finite height and a positive number of shells")
    axis = np.arange(-shells, shells+1)
    x, y = np.meshgrid(axis*a, axis*b, indexing="ij")
    field = np.zeros((*x.shape, 3))
    for dx, dy, weight in ((a/2, 0, .5), (-a/2, 0, .5), (0, b/2, -.5), (0, -b/2, -.5)):
        r = np.stack((x-dx, y-dy, np.full_like(x, -height, dtype=float)), axis=-1)*c.angstrom
        length = np.linalg.norm(r, axis=-1, keepdims=True)
        field += weight*(3*r*r[..., 2:]/length**2-[0, 0, 1])/length**3
    return (-2*c.e*KE)*field


def sheet(a, b, height, shells, probe_mev):
    """PL03–07. Imaginary axis for the layer, real axis for the finite patch."""
    _check(probe_mev=probe_mev)
    if probe_mev*1e-3*c.e >= REST:
        raise ValueError("Real probe must be below the assumed gap")
    drive = field_slopes(a, b, height, shells)
    spacing = min(a, b)*c.angstrom
    prefactor = POLAR*KE/spacing**3
    static_sum = 16*(math.fsum(m**-2 for m in range(1, shells+1))+1/shells)
    eta = prefactor*static_sum
    omega = probe_mev*1e-3*c.e/c.hbar
    kappa = omega*spacing/c.c
    retarded_sum = 8*math.fsum(2/m**2+2*kappa/m+kappa**2 for m in range(1, 2*shells+1))
    finite = prefactor*retarded_sum/(1-(omega/OMEGA)**2)
    factor = POLAR*c.angstrom**2/c.e
    local = factor*float(np.sum(drive**2))
    center = factor*float(np.sum(drive[shells, shells]**2))
    tail = (factor*32*(2*c.e*KE/spacing**3)**2
            / (shells**4*(1-1/(2*(shells+1)))**6))
    return dict(a_a=a, b_a=b, height_a=height, shells=shells,
                assumed_internal_gap_floor_ev=REST/c.e,
                layer_imaginary_axis_feedback_ceiling=eta,
                fractional_change_ceiling=eta/(1-eta) if eta < 1 else None,
                patch_width_sites=2*shells+1, patch_probe_ceiling_mev=probe_mev,
                patch_real_axis_feedback_ceiling=finite,
                patch_real_axis_excludes_free_dipole_mode=finite < 1,
                isolated_center_ceiling_ev_a2=center,
                uncoupled_patch_ceiling_ev_a2=local, omitted_uncoupled_tail_ceiling_ev_a2=tail,
                static_layer_softening_ceiling_ev_a2=(local+tail)/(1-eta) if eta < 1 else None,
                material_internal_response=None)


def magnetic_square(a, b, height, moment, probe_mev):
    """PL09–12. Fixed spin orientations coupled to the alternating edge velocities."""
    from .collective import MASS, MODES, sources
    _positive(probe_mev=probe_mev)
    _, impulse = sources(a, b, height, moment)
    field = np.einsum("a,iaj->ij", MODES[1], impulse)
    momentum_norm = float(np.linalg.norm(field, axis=1).sum())
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    spins = np.array([[np.kron(np.eye(2**i), np.kron(m, np.eye(2**(3-i))))
                       for m in pauli] for i in range(4)])
    velocity = np.einsum("ia,iajk->jk", field, spins)
    positions = c.angstrom*np.array([[0, 0, 0], [a, 0, 0], [a, b, 0], [0, b, 0]])
    h = np.zeros_like(velocity)
    total = 0.
    for i, pos in enumerate(positions):
        for j in range(i):
            delta = pos-positions[j]
            r = float(np.linalg.norm(delta))
            tensor = np.eye(3)-3*np.outer(delta/r, delta/r)
            scale = c.mu_0*moment**2/(4*math.pi*r**3)
            total += scale
            h += scale*np.einsum("ab,aij,bjk->ik", tensor, spins[i], spins[j])
    energy, vec = np.linalg.eigh(h)
    residual = float(np.linalg.norm(h@vec-vec*energy))
    gaps = energy-energy[0]
    if gaps[1] <= 2*residual:
        raise ValueError("Ground state unresolved for the spectral sum")
    weights = abs(vec.conj().T@velocity@vec[:, 0])**2
    z = probe_mev*c.e*1e-3
    return dict(moment_j_t=moment, gaps_uev=(gaps/c.e*1e6).tolist(),
                spectral_residual_uev=residual/c.e*1e6, width_ceiling_uev=8*total/c.e*1e6,
                imaginary_probe_mev=probe_mev, momentum_norm_si=momentum_norm,
                momentum_norm_check_si=float(np.max(abs(np.linalg.eigvalsh(velocity)))),
                mass_fraction=float(np.sum(2*gaps*weights/(gaps**2+z**2))/MASS),
                any_spectrum_ceiling=momentum_norm**2/(MASS*z),
                dipole_spectrum_ceiling=momentum_norm**2/MASS*min(1/z, 16*total/z**2))
