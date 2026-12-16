"""Reproduce the slow-pair, expanded La boundary and collective response controls."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy import constants as c

from scripts.cage_scf import dimensions
from scripts.check_four_oxygen import ROOT, reduce_points
from scripts.lco_bridge import EV
from wvdm_sc.collective import BOHR, MASS, MATCHED
from wvdm_sc.core_sheet import magnetic_square, sheet
from wvdm_sc.retarded_pair import finite_pair
from wvdm_sc.slow_pair import slow_pair

SHIFTS = (-.04, 0, .04, .08)
SOURCE = ROOT/"data/four_oxygen.json"


def clamped(step, k, curvatures, mirror):
    """LC03–07. The local curvature already contains electronic relaxation."""
    if not (np.isfinite(curvatures).all() and math.isfinite(k)):
        raise ValueError("Need finite curvatures")
    h = float(sum(curvatures)/2)
    w = c.hbar*math.sqrt(k*c.e/c.angstrom**2/MASS)/c.e if k > 0 else None
    diagnostic = None
    if k > 2*abs(h):
        def even(b):
            x = b*h/k
            return w*(h/k)**2/(2*(1+math.sqrt(1-x*x))*(2+math.sqrt(1-x)+math.sqrt(1+x)))
        diagnostic = dict(two_phonon_ev=w*(h/k)**2/16, frozen_b1_ev=even(1), frozen_b2_ev=even(2))
    return dict(step_a=step, negative_point_inferred_by_mirror=mirror,
                stiffness_ev_a2=k, fixed_oxygen_energy_ev=w,
                hopping_curvatures_ev_a2=curvatures.tolist(), uniform_ev_a2=h,
                spread_ev_a2=float(np.ptp(curvatures)), conditional_quadratic=diagnostic,
                material_phonon_ev=None, material_coupling_ev=None)


def expanded(rows):
    """LC01–04. Keep the second resolution distinct from the signed scan."""
    if sorted(p["u_a"] for p in rows) != list(SHIFTS):
        raise ValueError("Need four distinct La cage samples")
    minus, origin, plus, farther = sorted(rows, key=lambda p: p["u_a"])
    for p in rows:
        if (p["system"] != "lco_la8" or p["shells"] != 2 or p["basis"] != "sp"
                or p["nelec"] != [121, 118] or p["nao"] != 331
                or any(p[key] != origin[key] for key in ("charges", "pyscf"))
                or not (p["anchor_min"] > 0 and p["local_spin"][0] < 0 < min(p["local_spin"][1:]))
                or not np.isfinite(p["gradient_norm"])
                or np.shape(p["hopping_ev"]) != (4,)):
            raise ValueError("Mismatched La environment or spin branch")
    signed = reduce_points([minus, origin, plus], .04)
    t0 = np.array(origin["hopping_ev"])
    dt = (plus["hopping_ev"]-t0)+(minus["hopping_ev"]-t0)
    fine = clamped(.04, signed["stiffness_ev_a2"], dt/.04**2, False)
    k = (farther["energy_hartree"]-origin["energy_hartree"])*2*EV/.08**2
    coarse = clamped(.08, k, 2*(farther["hopping_ev"]-t0)/.08**2, True)
    return dict(points=rows, scans=[fine, coarse], mirror_force_residual_ev_a=signed["force_ev_a"],
                mirror_hopping_residuals_ev_a=signed["g_ev_a"],
                linear_vertex_by_symmetry_ev_a=0., material_tc_k=None)


def response(source):
    """PL01–12. A frequency scale from a separate calculation, never a spring."""
    reference = source["literature"]
    energy = reference["phonon_mev"]
    limit = energy+reference["reported_error_mev"]
    results = {}
    for name in ("lco", "ybco"):
        a, b, _, h = dimensions(name)
        results[name] = dict(electric=[sheet(a, b, h, n, limit) for n in (8, 16, 32, 64, 128)],
                             magnetic={key: magnetic_square(a, b, h, mu, energy) for key, mu in
                                       (("bohr", BOHR), ("matched", MATCHED))})
    return results


def scales(source):
    """SL14–15, SL21–22. A length consistency check only."""
    results = []
    for r in source["scans"]:
        if r["system"] == "ybco":
            for d, check in zip(r["derivatives"], r["hypothetical_positive_springs"], strict=True):
                t = check["t_ev"]
                g = abs(d["alternating_ev_a"])
                if not g:
                    raise ValueError("A nonzero derivative is required for a length comparison")
                results.append(dict(basis=r["basis"], shells=r["shells"], refined=r["refined"],
                                    step_a=d["step_a"], star_oxygen_must_exceed_a=2*t/g,
                                    bond_oxygen_must_exceed_a=32*t/(11*g),
                                    star_w_over_t_must_be_below=math.sqrt(check["max_dynamic_ratio_at_transfer_t"])))
    return results


def analyze(points):
    source = json.loads(SOURCE.read_text())
    paths = [SOURCE, ROOT/"scripts/check_slow_pair.py", ROOT/"scripts/lanthanum_cage.py",
             ROOT/"scripts/check_four_oxygen.py", ROOT/"scripts/cage_scf.py", ROOT/"scripts/lco_bridge.py",
             ROOT/"wvdm_sc/slow_pair.py", ROOT/"wvdm_sc/core_sheet.py", ROOT/"wvdm_sc/collective.py",
             ROOT/"wvdm_sc/retarded_pair.py"]
    cases = [(1, lam, w, 1, 1/8) for lam in (1, 4, 8) for w in (1/64, 1/32, 1/16)]
    return dict(scope="Independent controls only. No spring, interaction or spectrum is a bulk input.",
                sha256={str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in paths},
                synthetic=[dict(star=slow_pair(*case, lattice="star"),
                                bond=slow_pair(*case, lattice="bond"),
                                star_three_state=finite_pair(*case)) for case in cases],
                displacement_requirements=scales(source), response=response(source),
                lanthanum=expanded(points), material_pair_binding_ev=None, material_tc_k=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?")
    folder = parser.parse_args().folder
    if folder:
        points = [json.loads((folder/f"sp_{u}.json").read_text()) for u in SHIFTS]
    else:
        points = json.loads((ROOT/"data/slow_pair.json").read_text())["lanthanum"]["points"]
    print(json.dumps(analyze(points), allow_nan=False, indent=2))
