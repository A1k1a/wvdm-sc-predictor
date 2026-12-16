"""YR02–04. Environment-only screening, retaining every active density pair."""
import argparse
import json
from pathlib import Path

import numpy as np

from scripts.cage_screening import screened
from scripts.fixtures import ROOT
from scripts.lco_bridge import EV


def controls(folder):
    archive = json.loads((ROOT/"data/exchange.json").read_text())
    ref = archive["restart"]["point"]
    with np.load(folder/"reference.npz") as source:
        p = dict(source)
    gaps = p["gaps"]
    d = p["pair"]
    b = np.load(folder/"transitions.npy", mmap_mode="r")
    if (d.shape != (3168, 25) or b.shape != (3168, 117*197) or gaps.shape != (b.shape[1],)
            or not np.isfinite(gaps).all() or min(gaps) <= 0 or not np.isfinite(b).all()):
        raise ValueError("Missing complement transitions")
    bare = d.T@d*EV
    original = np.array(ref["active"]["eri_ev"]).reshape(25, 25)
    t = -p["fock"][0, 1:]*EV
    density = bare[::6, ::6]
    cost = (density[0, 0]+np.diag(density)[1:])/2-density[0, 1:]
    tscale = float(np.mean(abs(t)))
    zmin = float(min(gaps)*EV)
    oscillator = archive["scan"]["conditional_response"]["clamped_phonon_ev"]
    samples = [0., oscillator, tscale, zmin, float(cost.mean())]
    records = []
    for z in samples:
        # FC17 has two distinct spin blocks. Here they coincide.
        w, err = screened(d, [(b, gaps), (b, gaps)], z/EV)
        records.append(dict(transfer_ev=z, matrix_ev=(w*EV).tolist(), residual=err))
        print(z, err, w[0, 0]*EV, flush=True)
    return dict(gap_min_ev=zmin, gap_max_ev=float(max(gaps)*EV), transitions_per_spin=len(gaps),
                hopping_ev=t.tolist(), bare_ev=bare.tolist(), samples=records, auxiliary=len(d),
                difference_integrals_ev=float(abs(bare-original).max()),
                difference_hopping_ev=float(abs(t-ref["hopping_ev"]).max()),
                energy_hartree=float(p["energy"]), gradient=float(p["gradient"]),
                orthogonality_error=float(p["orthogonality"]), local_spin=p["spin"].tolist(),
                off_block_norms_ev=(p["mixing"]*EV).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    result = controls(folder)
    with (folder/"screen.json").open("x") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
