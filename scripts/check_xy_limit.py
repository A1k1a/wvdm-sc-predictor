"""Independent unit-coupling control. No material information enters this run."""
import json
import numpy as np
import torch
from scipy.constants import Boltzmann, elementary_charge
from wvdm_sc.physics import crossings
from wvdm_sc.simulator import WvdMPhaseLockingSimulator


def run():
    # The energy unit cancels from the dimensionless ratio kBT/J.
    unit_ev = 1.0
    reduced = np.linspace(1.9, 2.5, 25)
    temperatures = reduced * unit_ev * elementary_charge / Boltzmann
    sizes = (6, 8, 12, 16)
    seeds = (41, 42, 43, 44)
    equil, measurements = 500, 1200
    sim = WvdMPhaseLockingSimulator(device="cpu")
    curves = {}
    for n in sizes:
        curves[n] = []
        for seed in seeds:
            _, ups, _, _ = sim._run_torch(unit_ev, unit_ev, unit_ev, 1, (n, n, n),
                                          temperatures, equil, measurements, "pt_mc", seed + n * len(seeds))
            curves[n].append((n * ups / (unit_ev * reduced)).tolist())
    pairs = {}
    for a, b in zip(sizes, sizes[1:]):
        delta = np.array(curves[a]) - np.array(curves[b])
        pairs[f"{a},{b}"] = dict(mean_curve_crossings=crossings(reduced, delta.mean(axis=0)),
                                individual_crossings=[crossings(reduced, d) for d in delta])
    return dict(scope="Independent isotropic classical XY control only. No material Tc.",
                torch=torch.__version__, device="cpu", seeds=seeds, seed_rule="seed + 4 * L",
                equil=equil, measurements=measurements, reduced_temperature=reduced.tolist(),
                crossings=pairs, scaled_helicity=curves)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
