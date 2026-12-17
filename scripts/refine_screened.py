"""JW07. Refine paired crossings, independently varying Matsubara and energy grids."""
import argparse
import json
from pathlib import Path

from wvdm_sc.batch import theory_version
from wvdm_sc.onset_inputs import bands, phonons
from wvdm_sc.screened import crossing


def check(folder, bulk):
    version = theory_version()
    inputs, _ = phonons(folder, bulk)
    grids = {s: dict(bands(folder, s)) for s in (2, 4, 8)}
    results = []
    for name, key in (("Nb", "Nb_IsoME"), ("Nb", "JVASP-934"), ("Al", "JVASP-816")):
        e, w = inputs[key]
        report = dict(element=name, phonons=key, modes=[], cells=[], symmetry=[])
        results.append(report)
        start = None
        for n in (128, 256, 512, 1024, 2048):
            case = crossing(grids[2][name], e, w, n, start_k=start)
            report["modes"].append(case)
            start = (case["lower_k"]+case["upper_k"])/2
        # Fixed active block for convergence in the electronic energy variable.
        midpoint = report["modes"][1]
        start = (midpoint["lower_k"]+midpoint["upper_k"])/2
        for s in (2, 4, 8):
            band = grids[s][name]
            case = crossing(band, e, w, 256, start_k=start)
            report["cells"].append(dict(subdivisions=s, **case))
            start = (case["lower_k"]+case["upper_k"])/2
        # Joint check. Recompute both signs in each arm, including the loop.
        fine = grids[8][name]
        report["joint"] = {"subdivisions": 8}
        for arm, options in (("phonons_only", dict(screened=False)),
                             ("screened", {}), ("screened_loop", dict(loop=True))):
            seed = start
            if arm == "phonons_only":
                seed = crossing(grids[2][name], e, w, 256, **options)["lower_k"]
            report["joint"][arm] = crossing(fine, e, w, 1024, start_k=seed, **options)
        # The W asymmetry is measured at source nodes before symmetrizing.
        for side in ("lower", "upper"):
            alt = dict(bands(folder, 2, triangle=side))[name]
            report["symmetry"].append(dict(triangle=side, **crossing(
                alt, e, w, 256, start_k=midpoint["lower_k"])))
    return dict(theory_version=version, material_tc_k=None, cases=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("bulk", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.folder, args.bulk), allow_nan=False, indent=2))
