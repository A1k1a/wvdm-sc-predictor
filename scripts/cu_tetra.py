"""Refill a fixed low-temperature Cu PAW potential with tetrahedron integration."""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np

if __package__:
    from .cu_paw import HA, input_text, invoke, section
else:
    from cu_paw import HA, input_text, invoke, section


def analyze(root, result, mesh):
    bs = root.find("output/band_structure")
    # A Fermi level may be moved between runs only on a common energy zero.
    # Even grids include a symmetry equivalent L point.
    l_values = [float(x.findtext("eigenvalues").split()[5])*HA
                for x in bs.findall("ks_energies")
                if np.allclose(abs(np.fromstring(x.findtext("k_point"), sep=" ")), .5, atol=1e-8)]
    original = result["L_minus_mu_ev"]+result["scf_mu_ev"]
    if not l_values or max(abs(x-original) for x in l_values) > 1e-5:
        raise ValueError("Cannot verify the same L energy on both grids")
    mu = float(bs.findtext("fermi_energy"))*HA
    shift = mu-result["scf_mu_ev"]
    e = np.array(result["sixth_band_minus_mu_ev"])-shift
    return dict(mesh=mesh, irreducible_points=int(bs.findtext("nks")), mu_ev=mu,
                L_energy_check_ev=l_values, shift_ev=shift, L_minus_mu_ev=float(e[0,0,0]),
                sections=[section(x) for x in e])


def refill(folder, source, result, pw, mesh):
    if mesh < 2 or mesh%2:
        raise ValueError("Use an even grid to include L")
    folder.mkdir(parents=True, exist_ok=False)
    saved = Path("tmp/cu.save")
    (folder/saved).mkdir(parents=True)
    for file in ("Cu.UPF", "charge-density.dat", "data-file-schema.xml", "paw.txt"):
        shutil.copyfile(source/saved/file, folder/saved/file)
    shutil.copyfile(source/"Cu.UPF", folder/"Cu.UPF")
    text = input_text(result["a_angstrom"], mesh, result["cutoff_ry"],
                      result["smearing_mv_ry"], False, 4)
    text = text.replace("calculation='scf'", "calculation='nscf', disk_io='low'").replace(
        "occupations='smearing',", "occupations='tetrahedra',").replace(
        f"smearing='mv', degauss={result['smearing_mv_ry']}", "")
    root = invoke(folder, pw, "nscf", text)
    return analyze(root, result, mesh)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("source", type=Path)
    p.add_argument("result", type=Path)
    p.add_argument("--pw", default="pw.x")
    p.add_argument("--mesh", type=int, required=True)
    args = p.parse_args()
    args.result = json.loads(args.result.read_text())
    print(json.dumps(refill(**vars(args)), indent=2, allow_nan=False))
