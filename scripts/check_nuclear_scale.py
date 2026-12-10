"""Fixed-background Cu nuclear size bound and a separate geometric spin test."""
import json
import math
from pathlib import Path

from scipy.integrate import quad

from wvdm_sc.dielectric_screening import ScreenedFCC
from wvdm_sc.periodic import COULOMB


def orbital_spin(aspect):
    """J/hbar for a uniform single-wavelength stream on a (2,3) torus path."""
    if not 0 <= aspect < 1:
        raise ValueError("Require 0 <= minor/major radius < 1")
    length = quad(lambda t: math.hypot(2*(1+aspect*math.cos(3*t)), 3*aspect),
                  0, math.tau, epsabs=1e-12, epsrel=1e-12)[0]
    return 8*math.pi**2*(1+aspect**2/2)/length**2


def cu_bound():
    source = Path(__file__).resolve().parents[1]/"data/cu_screening.json"
    data = json.loads(source.read_text())
    row = next(r for r in data["cases"] if r["response"] == "lindhard"
               and not r["two_stars"] and r["cutoff"] == 5 and r["mesh"] == 32)
    a = data["a_angstrom"]
    # 63Cu evaluated rms radius, NNDC ENSDF. See docs/PARTICLE_SCALES.md.
    rms = 3.8823e-5
    z = 29
    q = 2*math.pi*math.sqrt(3)/a
    element = 4*math.pi*COULOMB*(4/a**3)*z*rms**2/6
    model = ScreenedFCC(a, row["cutoff"], row["response"])
    dimension = max(map(len, model.blocks))
    return dict(rms_angstrom=rms, q111_inv_angstrom=q,
                form_factor_deviation_bound=(q*rms)**2/6,
                matrix_element_bound_ev=element, sector_dimension_bound=dimension,
                separation_change_bound_ev=2*(dimension-1)*element,
                separation_ev=row["L_minus_mu_ev"])


if __name__ == "__main__":
    print(json.dumps(dict(copper=cu_bound(),
                          illustrative_orbital_spin={x: orbital_spin(x) for x in (0, .25, .5)}),
                     indent=2, allow_nan=False))
