"""Replay SX, YR and DX as independent controls with the same audit metadata."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from scripts.fixtures import ROOT
from wvdm_sc.screened_exchange import virtual_exchange
from wvdm_sc.two_electrons import report

FILES = ("data/exchange.json", "scripts/check_two_electrons.py", "scripts/environment_scf.py",
         "scripts/environment_rpa.py", "scripts/environment_modes.py", "scripts/cage_screening.py",
         "scripts/check_ten_sites.py", "scripts/doped.py", "scripts/ybco_cage.py",
         "wvdm_sc/exchange.py", "wvdm_sc/two_electrons.py", "wvdm_sc/screened_exchange.py",
         "wvdm_sc/collective.py")


def charge(w, col):
    return float((w[0, 0]+w[6*col, 6*col])/2-w[0, 6*col])


def check_screening(raw):
    """YR03–04. Compare quadratic forms, never individual off-diagonal entries."""
    spin = raw["local_spin"]
    gap = raw["gap_min_ev"]
    if not (raw["transitions_per_spin"] == 117*197 and raw["auxiliary"] == 3168
            and len(spin) == 5 and spin[0] < 0 < min(spin[1:]) and 0 < gap <= raw["gap_max_ev"]
            and 0 <= raw["orthogonality_error"] < 1e-9 and 0 <= raw["gradient"] < 1e-5
            and raw["difference_integrals_ev"] < 1e-4 and raw["difference_hopping_ev"] < 1e-4):
        raise ValueError("Environment and active reference do not match")
    samples = raw["samples"]
    z = np.array([row["transfer_ev"] for row in samples])
    if (len(z) != 5 or z[0] != 0 or z[3] != gap or not np.isfinite(z).all()
            or np.any(np.diff(z) <= 0) or not all(0 <= r["residual"] < 1e-9 for r in samples)):
        raise ValueError("Invalid imaginary-energy scan")
    ws = [np.asarray(row["matrix_ev"]) for row in samples]+[np.asarray(raw["bare_ev"])]
    for w in ws:
        if (w.shape != (25, 25) or not np.isfinite(w).all()
                or not np.allclose(w, w.T, atol=1e-9, rtol=0)
                or not np.allclose(w, w.reshape((5,)*4).swapaxes(0, 1).reshape(25, 25),
                                   atol=1e-9, rtol=0)):
            raise ValueError("Inconsistent pair-density matrix")
    margins = [ws[0], *np.diff(ws, axis=0)]
    margins.extend((1+(e/gap)**2)*ws[0]-w for w, e in zip(ws[:-1], z, strict=True))
    least = min(float(np.linalg.eigvalsh(m).min()) for m in margins)
    if least < -1e-9:
        raise ValueError("Screening violates positive spectral order")
    return dict(min_order_margin_ev=least, bare_last=True,
                cost_ev=[[charge(w, i) for w in ws] for i in (1, 2)],
                direct_integral_ev=[[float(w[i, i]) for w in ws] for i in (1, 2)])


def check_modes(raw, modes, scan):
    """YR10–12. Verify exact static projection, numerical resolution and sign bounds."""
    if [p["size"] for p in modes] != [16, 32, 64, 128, 256]:
        raise ValueError("Incomplete projection sequence")
    z = np.array([r["transfer_ev"] for r in raw["samples"]])
    rows = []
    for level in modes:
        n = level["size"]
        w = np.asarray(level["omega_ev"])
        strengths = np.asarray(level["strengths_ev"])
        if not (0 <= level["orthogonality"] < 1e-9 and w.shape == (n,) and strengths.shape == (2, n)):
            raise ValueError("Invalid mode basis")
        axes = []
        for i, s in enumerate(strengths):
            scale = raw["hopping_ev"][i]
            *sampled, bare = scan["cost_ev"][i]
            args = (scale, bare, w, s, raw["gap_min_ev"])
            result = virtual_exchange(*args)
            change = abs(result["dynamic_second_order_ev"] -
                         virtual_exchange(*args, tolerance=1e-9)["dynamic_second_order_ev"])
            if not (result["bare_second_order_ev"] <= result["gap_lower_ev"]
                    <= result["dynamic_second_order_ev"] <= result["static_second_order_ev"]):
                raise ValueError("Invalid second-order bound")
            delta = bare-(1/(1+(z[:, None]/w)**2))@s-sampled
            if abs(delta[0]) > 1e-8 or (n == modes[-1]["size"] and max(abs(delta)) > 1e-8):
                raise ValueError("Projected modes fail direct screening check")
            axes.append(dict(**result, tolerance_change_ev=change, frequency_errors_ev=delta.tolist()))
        rows.append(dict(size=n, axes=axes))
    return rows


def check_doped(records):
    cases = records[:6]
    twists = records[6:]
    if [(r["sites"], r["diagonal"], r["roots"], r["seed"]) for r in cases] != [
            (n, d, k, s) for n, d in ((8, False), (10, False), (10, True))
            for k, s in ((12, 0), (20, 1))]:
        raise ValueError("Missing finite-density tests")
    for a, b in zip(cases[::2], cases[1::2], strict=True):
        n = a["sites"]
        for case in (a, b):
            levels = case["sectors"]
            if ([r["count"] for r in levels] != [n-2, n-3, n-4]
                    or not all(0 <= r["residual_ev"] < 1e-9 for r in levels)):
                raise ValueError("Unresolved doped sector")
            e, f, g = (r["energy_ev"] for r in levels)
            np.testing.assert_allclose(case["binding_ev"], 2*f-e-g, rtol=0, atol=1e-10)
        for x, y in zip(a["sectors"], b["sectors"], strict=True):
            if x["multiplicity"] != y["multiplicity"]:
                raise ValueError("Ground rank changed")
            np.testing.assert_allclose(x["energy_ev"], y["energy_ev"], rtol=0., atol=1e-9)
            np.testing.assert_allclose(x["spin_squared"], y["spin_squared"], rtol=0., atol=1e-9)
        for shape in ("extended_s", "dx2_y2"):
            for key in ("ground", "integrated", "wick", "connected", "disjoint_connected"):
                np.testing.assert_allclose(a["weights"][shape][key], b["weights"][shape][key],
                                           rtol=0, atol=1e-9)
    if [(x["count"], x["seed"]) for x in twists] != [(6, 0), (6, 1), (4, 0), (4, 1)]:
        raise ValueError("Incomplete twist data")
    differences = []
    for a, b in zip(twists[::2], twists[1::2], strict=True):
        for case in (a, b):
            if ([r["theta_over_pi"] for r in case["samples"]] != [0, -.5, .5, 1, 2]
                    or not all(0 <= r["residual_ev"] < 1e-9 for r in case["samples"])):
                raise ValueError("Invalid twist grid")
        e, f = [np.array([x["energy_ev"] for x in r["samples"]]) for r in (a, b)]
        origin = cases[0]["sectors"][6-a["count"]]["energy_ev"]
        np.testing.assert_allclose(e, f, atol=1e-9, rtol=0)
        np.testing.assert_allclose(e[[0, 1, 4]], [origin, e[2], origin], atol=1e-9, rtol=0)
        differences.append(dict(count=a["count"], pi_minus_zero_ev=float(e[3]-e[0])))
    return differences


def analyze(inputs):
    screen, modes = inputs["screen"], inputs["modes"]
    scan = check_screening(screen)
    return dict(sha256={f: sha256((ROOT/f).read_bytes()).hexdigest() for f in FILES},
                inputs=inputs, magnetic=report(3.82), screening=scan,
                projected=check_modes(screen, modes, scan),
                twist=check_doped(inputs["doped"]), material_tc_k=None,
                material_pair_binding_ev=None, bulk_stiffness=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?")
    folder = parser.parse_args().folder
    if folder:
        inputs = {key: json.loads((folder/(key+".json")).read_text()) for key in ("screen", "modes")}
        inputs["doped"] = [json.loads(line) for line in (folder/"doped.jsonl").read_text().splitlines()]
    else:
        inputs = json.loads((ROOT/"data/two_electrons.json").read_text())["inputs"]
    print(json.dumps(analyze(inputs), indent=2, allow_nan=False))
