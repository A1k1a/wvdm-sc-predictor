"""FC01–26. Reproduce the signed scans and isolate material evidence from tests."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from scripts.cage_scf import MODE, dimensions
from scripts.fixtures import YBCO, fixture
from scripts.lco_bridge import EV
from wvdm_sc.bridge_response import bond_kernel
from wvdm_sc.cage_gradient import report
from wvdm_sc.collective import O16_U
from wvdm_sc.retarded_pair import finite_pair, necessary_scales, positive_spring_check
from wvdm_sc.star_pair import critical_ratio

ROOT = Path(__file__).resolve().parents[1]
SCANS = (("def2-svp", 2, (.04, .08)), ("def2-svp", 3, (.04,)), ("oxygen-tzvp", 2, (.04,)))


def series():
    for system in ("lco", "ybco"):
        for basis, shells, steps in SCANS:
            yield system, basis, shells, steps, False
    for system, step in (("lco", .08), ("ybco", .04)):
        yield system, "def2-svp", 2, (step,), True


def reduce_points(rows, step):
    """FC04. Use a single signed mode and orbital convention."""
    ordered = sorted(rows, key=lambda r: r["u_a"])
    if (not np.isfinite(step) or step <= 0 or [r["u_a"] for r in ordered] != [-step, 0., step]
            or len({r.get("gradient_tol") for r in ordered}) != 1
            or any(len({r[key] for r in ordered}) != 1 for key in
                   ("system", "shells", "basis", "pyscf", "nao", "charges"))):
        raise ValueError("Need a matched signed triplet")
    for r in ordered:
        if "gradient_tol" in r and not (0 <= r["gradient_norm"] < r["gradient_tol"] == 1e-10):
            raise ValueError("Refined orbital gradient did not converge")
        spin = np.array(r["local_spin"])
        if not (spin.shape == (5,) and np.isfinite(spin).all()
                and spin[0] < 0 < min(spin[1:]) and r["anchor_min"] > 0):
            raise ValueError("Magnetic branch changed or anchors lost")
    t = np.asarray([r["hopping_ev"] for r in ordered])
    e = np.asarray([r["energy_hartree"] for r in ordered])
    if t.shape != (3, 4) or e.shape != (3,) or not np.isfinite(t).all() or not np.isfinite(e).all():
        raise ValueError("Need finite energies and four signed hoppings")
    g = (t[2]-t[0])/(2*step)
    k = float(((e[2]-e[1])+(e[0]-e[1]))*EV/step**2)
    ref = float(np.mean(abs(t[1])))
    response = None
    if k > 0:
        # FC19. External linear counterforce assumed only for this diagnostic.
        static, dynamic = [bond_kernel(k, O16_U, float(MODE@g), 0., z) for z in (0., ref)]
        response = dict(clamped_phonon_ev=static["phonon_ev"], static_ev=static["linear_ev"],
                        transfer_ev=ref, dynamic_ev=dynamic["linear_ev"])
    return dict(step_a=step, force_ev_a=float(-(e[2]-e[0])*EV/(2*step)),
                stiffness_ev_a2=k, g_ev_a=g.tolist(), alternating_ev_a=float(MODE@g),
                uniform_ev_a=float(sum(g)/2), max_opposite_mismatch_ev_a=float(max(abs(g[:2]-g[2:]))),
                status="nonpositive_curvature" if k <= 0 else "externally_clamped_control",
                conditional_response=response, material_lambda_ev=None)


def jobs():
    for system, basis, shells, steps, tight in series():
        tag = system if (basis, shells) == ("def2-svp", 2) else f"{system}_{basis}_{shells}"
        if tight:
            tag += "_tight"
        for shift in [0, *[s*step for step in steps for s in (-1, 1)]]:
            screen = shift == 0 and tag == system
            yield system, basis, shells, shift, screen, tight, f"{tag}_{'weighted' if screen else shift}"


def launch(folder):
    folder.mkdir(parents=True, exist_ok=False)
    for system, basis, shells, shift, screen, tight, tag in jobs():
        cmd = [sys.executable, "-m", "scripts.cage_scf", system, str(shift),
               str(folder/(tag+".json")), "--basis", basis, "--shells", str(shells)]
        if tight:
            cmd.append("--tight")
        with (folder/(tag+".log")).open("x") as stream:
            subprocess.run(cmd+(["--screen"] if screen else []), stdout=stream,
                           stderr=subprocess.STDOUT, check=True)


def load_points(folder):
    points = []
    for system, basis, shells, shift, screen, tight, tag in jobs():
        row = json.loads((folder/(tag+".json")).read_text())
        if ((row["system"], row["basis"], row["shells"], row["u_a"]) != (system, basis, shells, shift)
                or tight != ("gradient_tol" in row)
                or screen != ("screening" in row)):
            raise ValueError("Mismatched sample "+tag)
        points.append(row)
    return points


def analyze(points):
    expected = {(m, b, n, u, flag, tight) for m, b, n, u, flag, tight, _ in jobs()}
    actual = {(r["system"], r["basis"], r["shells"], r["u_a"], "screening" in r, "gradient_tol" in r)
              for r in points}
    if actual != expected or len(points) != len(actual):
        raise ValueError("Expected all signed scans and both baseline screening runs")
    scans = []
    ratio = critical_ratio(512)["lambda_over_t"]
    for system, basis, shells, steps, tight in series():
        rows = [r for r in points if (r["system"], r["basis"], r["shells"], "gradient_tol" in r)
                == (system, basis, shells, tight)]
        if len(rows) != 2*len(steps)+1:
            raise ValueError("Incomplete scan")
        derivatives = [reduce_points([r for r in rows if abs(r["u_a"]) in (0., step)], step)
                       for step in steps]
        checks = []
        if system == "ybco":
            zero, = [r for r in rows if r["u_a"] == 0]
            t = float(np.mean(abs(np.asarray(zero["hopping_ev"]))))
            checks = [positive_spring_check(t, d["alternating_ev_a"], ratio) for d in derivatives]
        scans.append(dict(system=system, basis=basis, shells=shells, refined=tight, derivatives=derivatives,
                          hypothetical_positive_springs=checks))
    gradients = {}
    for system in ("lco", "ybco"):
        a, b, _, h = dimensions(system)
        gradients[system] = report(a, b, h)
    # FC16. Separate literature scale check, with no cluster quantities.
    literature = dict(electronic_source="https://arxiv.org/pdf/1708.07498#page=21",
                      locator="Table VI, one-band cGW and static U,Vn in La2CuO4",
                      hopping_magnitude_ev=.482, onsite_ev=4.995, neighbor_ev=1.109,
                      phonon_source="https://arxiv.org/pdf/1402.4680#page=4",
                      phonon_locator="Table I, separate AFM B1g zone-center FN-DMC energy",
                      phonon_mev=32, reported_error_mev=1,
                      necessary_for_trial_only_ev=necessary_scales(.482, 1.109))
    paths = [fixture(YBCO), *[ROOT/"scripts"/(n+".py") for n in
                             ("cage_scf", "cage_screening", "lco_bridge", "check_four_oxygen")],
             *[ROOT/"wvdm_sc"/(n+".py") for n in
               ("cage_gradient", "retarded_pair", "collective", "bridge_response", "star_pair")]]
    return dict(scope="Clamped clusters and independent finite-phonon controls. No material estimate.",
                sha256={str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in paths},
                scans=scans, gradients=gradients, literature=literature,
                dimensionless_boundary_checks=[finite_pair(1, 1, w, 0, 0) for w in (100, 200, 400)],
                material_pair_binding_ev=None, material_tc_k=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?")
    parser.add_argument("--compute", action="store_true")
    args = parser.parse_args()
    if args.compute:
        if not args.folder:
            parser.error("Provide a new folder to compute SCF results")
        launch(args.folder)
    points = (load_points(args.folder) if args.folder else
              json.loads((ROOT/"data/four_oxygen.json").read_text())["points"])
    print(json.dumps(dict(**analyze(points), points=points), indent=2, allow_nan=False))
