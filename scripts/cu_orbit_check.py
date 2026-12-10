"""Compare archived Cu sections and project the neck band onto Cu atomic orbitals."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from scipy import constants as c
from scipy.interpolate import PchipInterpolator

# Bross (2012), Table 2, experimental column. Used only after electronic solution.
REFERENCE_RATIO = .03555
REFERENCE_A = 3.6030


def reference():
    k_free = (3*np.pi**2*4/REFERENCE_A**3)**(1/3)
    area = REFERENCE_RATIO*np.pi*k_free**2
    return dict(source="https://doi.org/10.5402/2012/975897", table=2, a_angstrom=REFERENCE_A,
                fraction_free_area=REFERENCE_RATIO, area_inv_a2=float(area),
                frequency_t=float(c.hbar*area/(2*np.pi*c.e*c.angstrom**2)))


def project(folder, executable, result):
    control = "&projwfc\n prefix='cu', outdir='./tmp', lsym=.false., kresolveddos=.true., DeltaE=0.1\n/\n"
    (folder/"proj.in").write_text(control)
    with (folder/"proj.out").open("w") as log:
        subprocess.run([executable, "-in", "proj.in"], cwd=folder, stdout=log,
                       stderr=subprocess.STDOUT, check=True, env=dict(os.environ, OPENBLAS_NUM_THREADS="1"))
    log = (folder/"proj.out").read_text()
    orbital_l = [int(x) for x in re.findall(r"state #\s*\d+:.*?\(l=\s*(\d+)", log)]
    if orbital_l != [0]+[1]*3+[2]*5 or "JOB DONE" not in log:
        raise ValueError("Check the atomic basis and projection log")
    root = ET.parse(folder/"tmp/cu.save/atomic_proj.xml")
    nr = len(result["radial_grid_inv_a"])
    radii = result["sections"][0]["radii_inv_a"]
    n = nr*len(radii)
    coords = np.array([np.fromstring(x.text, sep=" ") for x in root.findall("EIGENSTATES/K-POINT")])
    saved = ET.parse(folder/"bands.xml")
    expected = np.array([np.fromstring(x.text, sep=" ")
                         for x in saved.findall("output/band_structure/ks_energies/k_point")])
    np.testing.assert_allclose(coords, expected, atol=1e-9)
    handoff = np.array([np.fromstring(x.text, sep=" ")[5] for x in saved.findall(
        "output/band_structure/ks_energies/eigenvalues")])*c.physical_constants["Hartree energy in eV"][0]
    np.testing.assert_allclose(handoff-result["scf_mu_ev"],
                               np.ravel(result["sixth_band_minus_mu_ev"]), atol=1e-8)
    weights = []
    for block in root.findall("EIGENSTATES/PROJS")[:n]:
        orbitals = sorted(block.findall("ATOMIC_WFC"), key=lambda p: int(p.attrib["index"]))
        # Real and imaginary parts for band 6, grouped by angular momentum.
        w = np.array([np.sum(np.fromstring(p.text, sep=" ").reshape(-1, 2)[5]**2)
                      for p in orbitals])
        weights.append([w[0], sum(w[1:4]), sum(w[4:])])
    grid = np.array(weights).reshape(len(radii), nr, 3)
    at_crossing = [PchipInterpolator(result["radial_grid_inv_a"], row)(r).tolist()
                   for row, r in zip(grid, radii)]
    return dict(orbital_order=["4s", "4p", "3d"], at_L=grid[0, 0].tolist(),
                at_fermi_crossings=at_crossing, sampled_weights=grid.tolist(),
                normalization="Squared Lowdin projections, no rescaling to unit sum")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("result", type=Path)
    p.add_argument("--proj", default="projwfc.x")
    args = p.parse_args()
    print(json.dumps(dict(experiment=reference(),
                          projections=project(args.folder, args.proj, json.loads(args.result.read_text()))),
                     indent=2, allow_nan=False))
