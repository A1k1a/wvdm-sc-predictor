"""Post-hoc resolution check. Keep these runs out of the primary scores."""
import json
from pathlib import Path

from wvdm_sc.kernel import WvdMPairingKernel
from wvdm_sc.simulator import WvdMPhaseLockingSimulator
from wvdm_sc.validation_uq import assign_physical_family, get_all_measured_systems


def check(report):
    sim = WvdMPhaseLockingSimulator(device="cpu")
    rows = []
    for mat in get_all_measured_systems():
        if mat.formula not in ("FeSe", "CaC6"):
            continue
        mode = "legacy_lofo" if mat.formula == "FeSe" else "baseline"
        alpha = (report["legacy_training_alpha"][assign_physical_family(mat)]
                 if mode == "legacy_lofo" else report["baseline_alpha"])
        cb = WvdMPairingKernel(alpha).evaluate(mat)
        for seed in (42, 43, 44):
            for grid in ((2., 320., 64), (.25, 32., 128)):
                res = sim.simulate(mat, cb, grid_size=(12, 12, 8), temp_range_k=grid,
                                   n_equil=90, n_meas=90, seed=seed)
                rows.append(dict(material=mat.formula, mode=mode, alpha=alpha, seed=seed,
                                 min_k=float(res.temps_k[0]), max_k=float(res.temps_k[-1]),
                                 points=len(res.temps_k), historical_estimate_k=res.predicted_tc_k,
                                 interior=bool(res.temps_k[0] < res.predicted_tc_k < res.temps_k[-1])))
    return rows


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(json.loads(args.comparison.read_text())), indent=2))
