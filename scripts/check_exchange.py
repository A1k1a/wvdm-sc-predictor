"""EX03–24 and YC01–06. Replay the correlated and displacement controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from scripts.check_four_oxygen import reduce_points
from scripts.fixtures import ROOT, YBCO
from scripts.ybco_cage import cage
from wvdm_sc.exchange import dimer, full_integrals, lattice, removal, report


def active_space(point, verify=False):
    """YC03–04. Same frozen orbitals for all three electron numbers."""
    active = point["active"]
    h = np.asarray(active["one_ev"])
    eri = np.asarray(active["eri_ev"])
    filled, empty = active["core_edges"]
    if not (h.shape == (5, 5) and eri.shape == (5,)*4 and active["frozen_count"] == 117
            and active["naux"] > 0 and 0 <= active["orthogonality_residual"] < 1e-9
            and 2+1e-9 >= filled > empty >= -1e-9
            and np.linalg.eigvalsh(eri.reshape(25, 25)).min() > -1e-9):
        raise ValueError("Unresolved frozen space or invalid Coulomb metric")
    edges = [(0, i+1, i % 2) for i in range(4)]
    cluster = removal(5, edges, lambda count: full_integrals(h, eri, count))
    if verify:
        from pyscf.fci import direct_spin1
        for level in cluster["sectors"]:
            n = level["electrons"]
            reference, _ = direct_spin1.kernel(h, eri, 5, ((n+1)//2, n//2), tol=1e-13)
            np.testing.assert_allclose(level["energy"], reference, rtol=0., atol=1e-9)
    bonds = [dimer(h, eri, i, j) for i, j, _ in edges]
    u = [float(eri[i, i, i, i]) for i in range(5)]
    tx, ty = np.reshape(point["hopping_ev"], (2, 2)).mean(axis=0)
    torus = lattice(8, float(tx), float(ty), float(np.mean(u)),
                    float(np.mean([d["v_ev"] for d in bonds])))
    return dict(u_a=point["u_a"], bare_onsite_ev=u, restricted_dimers=bonds,
                five_orbital_ev=cluster, repeated_density_model_ev=torus)


def check_points(points):
    if [p["u_a"] for p in points] != [-.04, 0., .04]:
        raise ValueError("Need three independent signed displacements")
    for p in points:
        if not (p["system"] == "ybco_y4ba4" and p["shells"] == 2 and p["basis"] == "sp"
                and p["charges"] == len(cage(p["u_a"])[2]) and p["nelec"] == [121, 118]
                and 0 <= p["gradient_norm"] < 1e-5 and np.isfinite(p["spin_square"])
                and np.allclose(p["hopping_ev"], -np.asarray(p["fock_ev"])[0, 1:], rtol=0., atol=1e-10)):
            raise ValueError("Mismatched Y/Ba scan, convergence or hopping gauge")
    return reduce_points(points, .04)


def check_ten(rows):
    """Cross-check independent starts and Krylov dimensions for both geometries."""
    if [(r["diagonal"], r["roots"], r["seed"]) for r in rows] != [
            (d, k, s) for d in (False, True) for k, s in ((12, 0), (20, 1))]:
        raise ValueError("Need both ten-site controls and repeats")
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        for x, y in zip(a["sectors"], b["sectors"], strict=True):
            if x["multiplicity"] != y["multiplicity"]:
                raise ValueError("Ten-site multiplicity changed")
            np.testing.assert_allclose(x["energy"], y["energy"], rtol=0, atol=1e-9)
        for name in ("dx2_y2", "extended_s"):
            for key in ("ground_weight", "total_weight"):
                np.testing.assert_allclose(a["pair_removal"][name][key], b["pair_removal"][name][key],
                                           rtol=0, atol=1e-9)
    return rows


def modulation(active, scan):
    """YC06. Per-bond linear exchange in a separate square singlet problem."""
    step = scan["step_a"]
    if step <= 0 or [p["u_a"] for p in active] != [-step, 0., step]:
        raise ValueError("Need the same displacements as the force scan")
    j = np.array([[d["triplet_minus_singlet_ev"] for d in p["restricted_dimers"]] for p in active])
    if j.shape != (3, 4) or not np.isfinite(j).all():
        raise ValueError("Need four finite restricted dimer gaps per point")
    slopes = (j[2]-j[0])/(2*step)
    x, y = (slopes[:2]+slopes[2:])/2
    alternating = (x-y)/2
    k = scan["stiffness_ev_a2"]
    return dict(x_ev_a=float(x), y_ev_a=float(y), uniform_per_bond_ev_a=float((x+y)/2),
                alternating_per_bond_ev_a=float(alternating),
                singlet_square_lowering_ceiling_ev=float(3*alternating**2/(2*k)) if k > 0 else None,
                material_spin_phonon_vertex_ev_a=None)


def compare_restart(points, restart):
    """YC05. Keep the original scan and quantify sensitivity to restarting."""
    origin = points[1]
    check_points([points[0], restart, points[2]])

    def gaps(p):
        h = np.asarray(p["active"]["one_ev"])
        eri = np.asarray(p["active"]["eri_ev"])
        return np.array([dimer(h, eri, 0, j)["triplet_minus_singlet_ev"] for j in range(1, 5)])

    return dict(point=restart, energy_difference_hartree=abs(origin["energy_hartree"]-restart["energy_hartree"]),
                max_hopping_change_ev=float(np.max(abs(np.subtract(origin["hopping_ev"], restart["hopping_ev"])))),
                max_gap_change_ev=float(np.max(abs(gaps(origin)-gaps(restart)))))


def analyze(points, ten, restart, verify=False):
    paths = [YBCO, "scripts/fixtures.py", "scripts/lco_bridge.py", "scripts/cage_scf.py",
             "scripts/ybco_cage.py", "scripts/check_exchange.py", "scripts/check_ten_sites.py",
             "scripts/check_four_oxygen.py", "wvdm_sc/exchange.py", "wvdm_sc/collective.py",
             "wvdm_sc/bridge_response.py", "data/four_oxygen.json"]
    scan = check_points(points)
    active = [active_space(p, verify) for p in points]
    return dict(scope="Finite controls. Energies in eV except the unit hopping sweep and SCF hartrees.",
                sha256={name: sha256((ROOT/name).read_bytes()).hexdigest() for name in paths},
                restart=compare_restart(points, restart),
                controls=report(), ten_site_ev=check_ten(ten), points=points, scan=scan,
                active=active, exchange_response=modulation(active, scan),
                material_exchange_ev=None, material_pair_binding_ev=None, material_tc_k=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?")
    parser.add_argument("--verify-fci", action="store_true")
    args = parser.parse_args()
    if args.folder:
        points = [json.loads((args.folder/f"yb_{u}.json").read_text()) for u in (-.04, 0, .04)]
        restart = json.loads((args.folder/"checkpoints/zero.json").read_text())
        ten = [json.loads(line) for line in (args.folder/"ten.jsonl").read_text().splitlines()]
    else:
        archive = json.loads((ROOT/"data/exchange.json").read_text())
        restart = archive["restart"]["point"]
        points, ten = archive["points"], archive["ten_site_ev"]
    print(json.dumps(analyze(points, ten, restart, args.verify_fci), allow_nan=False, indent=2))
