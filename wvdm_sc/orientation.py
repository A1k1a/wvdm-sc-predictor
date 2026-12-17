"""WR01–08. Conditional orientation spinors for a single guided charge."""
from math import comb, pi, sqrt

import numpy as np

from .chiral import retarded
from .virtual_exchange import moment

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def sphere(order):
    """WR04 and WR08. Integrate the spinor bilinears with unit total measure."""
    if type(order) is not int or order < 4:
        raise ValueError("At least four polar nodes required")
    x, w = np.polynomial.legendre.leggauss(order)
    t = np.repeat((x+1)/2, 2*order)
    weights = np.repeat(w/(4*order), 2*order)
    phi = np.tile(pi*np.arange(2*order)/order, order)
    z = np.column_stack((np.sqrt(1-t), np.sqrt(t)*np.exp(1j*phi)))
    return z, weights


def monomials(z, degree):
    """Normalized orientation sections for the doublet and quartet."""
    return np.column_stack([sqrt((degree+1)*comb(degree, b))
                            *z[:, 0]**(degree-b)*z[:, 1]**b
                            for b in range(degree+1)]).conj()


def amplitudes(z, weights):
    """First electric transition in units of a=eR/2, independent of the Gram formula."""
    g, q = monomials(z, 1), monomials(z, 3)
    eps = np.einsum("pi,ijk,pk->pj", z, (1j*PAULI[1]@PAULI).transpose(1, 0, 2), z)
    return -np.einsum("pa,pi,pb,p->iab", q.conj(), eps.conj(), g, weights)


def pair_block(d):
    """The 16 by 4 two-site transition, then the second-order four-state operator."""
    transition = sum(t*np.kron(a, a) for t, a in zip((1., 1., -2.), d))
    return -transition.conj().T@transition/2


def verify(order):
    z, weights = sphere(order)
    g = monomials(z, 1)
    n = np.einsum("pi,kij,pj->pk", z.conj(), PAULI, z)
    first = np.einsum("pa,pi,pb,p->iab", g.conj(), n, g, weights)
    d = amplitudes(z, weights)
    gram = np.einsum("iam,jab->ijmb", d.conj(), d)
    skew = (gram-gram.swapaxes(0, 1))/(2j)
    tensor = np.einsum("iab,kba->ik", skew[[1, 2, 0], [2, 0, 1]], PAULI)/2
    matrix = pair_block(d)
    basis = [np.kron(a, a) for a in PAULI]
    expected = -4*np.eye(4)/3+(-2*basis[0]-2*basis[1]+basis[2])/9
    errors = [np.max(abs(first-PAULI/3)), np.max(abs(tensor+np.eye(3)/3)),
              np.max(abs(matrix-expected))]
    if not max(errors) < 1e-12:
        raise ArithmeticError("Orientation identities failed")
    return dict(polar_nodes=order, azimuthal_nodes=2*order,
                maximum_identity_error=float(max(errors)),
                spin_tensor_over_a2=tensor.real.tolist(),
                static_pair_eigenvalues_in_a4k2_over_d=np.linalg.eigvalsh(matrix).tolist(),
                flip_in_a4k2_over_d=float(matrix[1, 2].real))


def splittings(a, b):
    return dict(transverse_ev=a, longitudinal_ev=b, isotropic_pauli_ev=(2*a+b)/3,
                flip_ev=2*a, t0_minus_s_ev=4*a, parallel_minus_s_ev=2*(a+b))


def interaction(distance_a):
    """WR06. Unit spinor projection on each center. No fitted amplitude."""
    run = retarded(distance_a, 1e-12)
    return dict(distance_a=distance_a,
                static=splittings(run["static_in_plane_ev"]/9, run["static_axial_ev"]/9),
                retarded=splittings(run["retarded_in_plane_ev"]/9, run["retarded_axial_ev"]/9))


def report(distance_a):
    from .batch import theory_version
    version = theory_version()
    p = np.array([1, 1, 1])
    trace = moment(np.convolve(p, p-2*np.array([2, 2, 0])), 2)
    return dict(theory_version=version, material_tc_k=None, wvdm_spin_exchange_ev=None,
                assumption="Additional covariant spinor orientation and a complete first quartet",
                projected_flow_over_required_spin=1/3, projected_moment_in_bohr=-1/6,
                trace_moment=str(trace), checks=[verify(j) for j in (4, 8)],
                interactions=[interaction(d) for d in (distance_a, 2*distance_a)])
