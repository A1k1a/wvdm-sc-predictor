"""WX18–21. Post-solve audit of a two-direction extension of a frozen field."""
import json
from math import hypot, isfinite, pi

import numpy as np
from scipy import constants as c

from .compare_sheets import ROOT
from wvdm_sc.batch import theory_version
from wvdm_sc.extended_fields import K0, PAULI, plus, unpack, vertices


def cone(ratio):
    z = 1/hypot(1, ratio)
    r = ratio*z
    if not 0 < r < 1:
        raise ValueError("Both wave numbers must be nonzero and resolved")
    return [plus(np.array([x, y, z])) for x, y in ((r, 0.), (0., r), (-r, 0.))]


def edges(states):
    return list(zip(states, states[1:]+states[:1], strict=True))


def real_check(p, k, n):
    """Recover the complex axial vertex from two real-field interference tests."""
    phase = np.exp(2j*pi*np.arange(n)/n)[:, None]

    def spinor(v):
        return (phase*v+phase.conj()*(PAULI[0]@v.conj()))/np.sqrt(2.)

    def flux(v):
        z = unpack(2*np.stack([v, np.zeros_like(v)], axis=-1))
        a, b = z[:, 0], z[:, 1:]
        return np.mean(np.cross(b.real, b.imag)[:, 2]+a.real*b[:, 2].real+a.imag*b[:, 2].imag)

    v, w = spinor(p), spinor(k)
    dc = flux(v)+flux(w)
    cross = (flux(v+w)-dc)/2-1j*(flux(v+1j*w)-dc)/2
    return max(abs(flux(v)), abs(flux(w)), abs(cross-1j*vertices(p, k)[3].imag))


def audit(row):
    period = row["period_a"]
    eta = row["kappa_over_carrier"]
    if (row["theory_version"] != theory_version() or row["material_tc_k"] is not None or
            min(period, eta) <= 0 or not isfinite(period+eta) or
            abs(eta*period*c.angstrom*K0/(2*pi)-1) > 1e-13):
        raise ValueError("Incompatible upstream field")
    states = cone(eta)
    axial = np.array([vertices(p, k)[3] for p, k in edges(states)])
    z = 1/hypot(1, eta)
    r = eta*z
    product = axial.prod()
    target = axial/axial.conj()
    mismatch = abs(1-target.prod())
    bound = min(abs(axial))*mismatch/6
    # Match the first two edges. Closure then fixes the last one.
    matched = target.copy()
    matched[-1] = 1/matched[:2].prod()
    residual = abs(axial-axial.conj()*matched)/2
    grids = [dict(samples=n, error=float(max(real_check(p, k, n) for p, k in edges(states))))
             for n in (8, 32)]
    if (abs(product-(z-.5j*r*r)) > 1e-14 or max(g["error"] for g in grids) > 1e-13
            or not 0 < bound <= max(abs(axial.imag)) or max(residual[:2]) > 1e-13
            or residual[-1] < bound):
        raise ArithmeticError("Axial interference did not resolve")
    return dict(theory_version=row["theory_version"], period_a=period,
                assumption="Prescribed opposite axial wave numbers, no confining boundary",
                planar_speed_over_c=r, carrier_increment_ev=c.hbar*c.c*K0*eta**2/(hypot(1, eta)+1)/c.e,
                product=[float(product.real), float(product.imag)], closure_error=float(mismatch),
                max_axial_vertex_lower_bound=float(bound), fixed_max_axial_vertex=float(max(abs(axial.imag))),
                last_edge_if_two_cancel=float(residual[-1]), field_checks=grids,
                charge_from_field_c=None, physical_spin_exchange_ev=None, material_tc_k=None)


if __name__ == "__main__":
    print(json.dumps(audit(json.loads((ROOT/"extended_fields.json").read_text())), indent=2,
                     allow_nan=False))
