"""KV01–11, KV20, KV23–26. Conditional electromagnetic and hopping vertices for a Cu4O4 square."""
import math

import numpy as np
from scipy import constants as c

from .physics import _positive, _check
from .pairing_checks import COULOMB, OMEGA

# NIST Atomic Weights and Isotopic Compositions for Oxygen, neutral 16O.
O16_U = 15.99491461957
MASS = O16_U*c.atomic_mass
BOHR = c.e*c.hbar/(2*c.m_e)
MATCHED = BOHR*(1+c.alpha/(2*math.pi))
MODES = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                  [1, 0, -1, 0], [0, 1, 0, -1]], dtype=float)
MODES /= np.linalg.norm(MODES, axis=1)[:, None]
NAMES = ("uniform", "alternating", "opposite_x", "opposite_y")


def sources(a, b, height, moment):
    """KV03, KV07. SI forces and momenta per electron and vertical oxygen."""
    _positive(a=a, b=b, moment=moment)
    if not math.isfinite(height):
        raise ValueError("Expected finite bridge height")
    cu = np.array([[0., 0., 0.], [a, 0., 0.], [a, b, 0.], [0., b, 0.]])
    oxygen = (cu+np.roll(cu, -1, axis=0))/2 + [0., 0., height]
    radius = (oxygen[None, :, :]-cu[:, None, :])*c.angstrom
    inverse = np.linalg.norm(radius, axis=-1)**-3
    charge = -2*c.e
    force = -c.e*charge/(4*math.pi*c.epsilon_0)*radius[:, :, 2]*inverse
    momentum = (-charge*c.mu_0*moment/(4*math.pi)*inverse[:, :, None]
                * np.cross(radius, [0., 0., 1.]))
    return force, momentum


def mode_coefficients(force, momentum, basis):
    """KV05. Two sites. Rows of basis are orthonormal oxygen motions."""
    f, b, o = (np.asarray(x, dtype=float) for x in (force, momentum, basis))
    if (o.ndim != 2 or o.shape[0] != o.shape[1] or not len(o)
            or f.shape != (2, len(o)) or b.shape != (2, len(o), 3)
            or not all(np.isfinite(x).all() for x in (f, b, o))
            or not np.allclose(o@o.T, np.eye(len(o)), atol=1e-13, rtol=0)):
        raise ValueError("Need two matching sources and a complete orthonormal basis")
    f1, f2 = f@o.T
    b1, b2 = o@b
    electric = -f1*f2*(c.angstrom/c.e)**2
    magnetic = -np.sum(b1*b2, axis=1)/(MASS*c.e)
    return electric, magnetic


def screened_cross(force, momentum, stiffness_ev_a2, transfer_ev):
    """KV04–05. Equal-mass 16O subspace, real symmetric positive K in eV/Å²."""
    _check(transfer_ev=transfer_ev)
    k = np.asarray(stiffness_ev_a2, dtype=float)
    if (k.ndim != 2 or k.shape[0] != k.shape[1] or not len(k)
            or not np.isfinite(k).all() or not np.array_equal(k, k.T)):
        raise ValueError("Require real symmetric stiffness")
    values, vectors = np.linalg.eigh(k)
    if min(values) <= 0:
        raise ValueError("Remove zero modes and resolve instabilities before elimination")
    electric, magnetic = mode_coefficients(force, momentum, vectors.T)
    w = c.hbar*np.sqrt(values*c.e/(MASS*c.angstrom**2))/c.e
    norm = np.hypot(w, transfer_ev)
    # Evaluate 1-R directly to preserve the low-frequency cancellation.
    return dict(density_ev=float((electric/values) @ ((w/norm)**2)),
                spin_singlet_ev=float(magnetic @ ((transfer_ev/norm)**2)))


def bridge(a, b, height, moment):
    """KV02–07. Report projections and bounds without assigning a stiffness."""
    force, momentum = sources(a, b, height, moment)
    result = {}
    for j, axis, span in ((1, "x", a), (3, "y", b)):
        pair = [0, j]
        f, m = mode_coefficients(force[pair], momentum[pair], MODES)
        b1, b2 = momentum[pair]
        sym = -(b1@b2.T+b2@b1.T)/(2*MASS*c.e)
        eigen = np.linalg.eigvalsh(sym)
        scale = c.mu_0*moment**2/(4*math.pi*(span*c.angstrom)**3*c.e)
        # KV20. A necessary displacement for offsetting bare repulsion.
        cost = COULOMB/(span*c.angstrom)
        norm = np.sum(np.abs(force[0]))
        result[axis] = dict(
            bare_ev=cost/c.e,
            min_peak_displacement_to_cancel_bare_a=float(cost/norm/c.angstrom) if norm else None,
            parallel_axial_ev=-2*scale, parallel_transverse_ev=scale,
            static_singlet_dipole_ev=0.,
            vertical_modes={name: dict(density_numerator_ev2_a2=float(fi),
                                       spin_prefactor_ev=float(mi))
                            for name, fi, mi in zip(NAMES, f, m, strict=True)},
            spin_singlet_enclosure_ev=[float(eigen[eigen < 0].sum()),
                                       float(eigen[eigen > 0].sum())],
            spin_norm_bound_ev=float(np.linalg.norm(b1)*np.linalg.norm(b2)/(MASS*c.e)),
            spin_static_ev=0., screened_material_interaction_ev=None)
    return result


def edge_kernel(weights, phases=(0., 0., 0., 0.)):
    """KV08–09. Four singlet edges, connected part in units of Lambda."""
    w, phi = (np.asarray(a, dtype=float) for a in (weights, phases))
    if w.shape != (4,) or phi.shape != (4,) or not np.isfinite([w, phi]).all():
        raise ValueError("Require four real weights and phases")
    hop = np.zeros((4, 4), complex)
    edge = np.zeros((16, 4))
    for i in range(4):
        j = (i+1) % 4
        hop[j, i] = w[i]*np.exp(1j*phi[i])
        edge[4*i+j, i] = edge[4*j+i, i] = 1/math.sqrt(2)
    hop += hop.conj().T
    return -2*edge.T@np.kron(hop, hop)@edge


def projections():
    """KV10–11. Normalized tests only. No material coupling assigned."""
    u, d = MODES[:2]
    matrices = dict(independent_linear=sum(edge_kernel(x) for x in np.eye(4)),
                    uniform_linear=edge_kernel(u), alternating_linear=edge_kernel(d),
                    alternating_quadratic=edge_kernel(d*d))
    return {name: dict(s=float(u@h.real@u), d=float(d@h.real@d),
                       opposite_edge=float(h.real[2, 0]), adjacent_edge=float(h.real[1, 0]))
            for name, h in matrices.items()}


def cage(a, b, height):
    """KV24–25. Incremental electric field at one Cu with four incident bonds."""
    _positive(a=a, b=b)
    if not math.isfinite(height):
        raise ValueError("Expected finite bridge height")
    h = height*c.angstrom

    def slope(span):
        r = span*c.angstrom/2
        return 2*c.e*(r*r-2*h*h)/(4*math.pi*c.epsilon_0*(r*r+h*h)**2.5)

    x, y = slope(a), slope(b)
    return {name: dict(slope_v_m2=value, max_softening_ev_a2=(
                (c.e*value/OMEGA)**2/c.m_e*c.angstrom**2/c.e))
            for name, value in (("uniform", x+y), ("alternating", x-y))}


def enhancement_bound(k_ev_a2, softening_cap_ev_a2, transfer_ev):
    """KV25. Bound for a nonzero linear vertex and a pure 16O coordinate."""
    _positive(k_ev_a2=k_ev_a2)
    _check(softening_cap_ev_a2=softening_cap_ev_a2, transfer_ev=transfer_ev)
    if k_ev_a2 <= softening_cap_ev_a2:
        raise ValueError("This upper bound cannot certify static stability")
    nu = transfer_ev*c.e/c.hbar
    delta = softening_cap_ev_a2/(1+(nu/OMEGA)**2)
    return delta/(k_ev_a2-delta+MASS*nu**2*c.angstrom**2/c.e)


def report(a, b, height):
    """Explicit rectangular geometry only. No material defaults."""
    from .star_pair import critical_ratio, demonstration
    return dict(
        scope="KV01–26. Four vertical oxygen coordinates and a separate instantaneous "
              "square-lattice control. No physical scale connects the two.",
        geometry_a=dict(a=a, b=b, height=height), oxygen16_mass_u=O16_U,
        moment_j_per_t=dict(bohr=BOHR, matched=MATCHED, literal_ring=MATCHED/2),
        matched=bridge(a, b, height, MATCHED), bohr=bridge(a, b, height, BOHR),
        central_cage=cage(a, b, height),
        plaquette_in_lambda=projections(), star_in_lambda=demonstration(),
        zero_v_threshold=[critical_ratio(n) for n in (32, 64, 128, 256, 512)],
        material_lambda_ev=None, material_pair_binding_ev=None,
        material_pair_stiffness_ev=None, material_tc_k=None)
