"""Independent Cu normal-state control. Requires serial Quantum ESPRESSO pw.x."""
import argparse
import hashlib
import json
import os
from pathlib import Path
if __package__:
    from .fixtures import CU, fixture
else:
    from fixtures import CU, fixture
import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from scipy import constants as c
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
SHA = "d5c3e400eec67b06b8ed9e96952798903d6b1ca4feaad2acaf36bd1d830f4e48"
URL = "https://pseudopotentials.quantum-espresso.org/upf_files/Cu.pbe-dn-kjpaw_psl.1.0.0.UPF"
HA = c.physical_constants["Hartree energy in eV"][0]
RADII = np.linspace(0, .5, 21)
ANGLES = np.linspace(0, np.pi/3, 7)
OFFSETS = (0., .04)


def lattice():
    return float(next(x.split()[1] for x in fixture(CU).read_text().splitlines()
                      if x.startswith("_cell_length_a")))


def rays(a):
    # C3 and mirror symmetry reduce a full circle to 60 degrees.
    u = np.array([1., 1., -2.])/np.sqrt(6)
    v = np.array([1., -1., 0.])/np.sqrt(2)
    for z in OFFSETS:
        for theta in ANGLES:
            direction = np.cos(theta)*u + np.sin(theta)*v
            for r in RADII:
                yield .5 + a/(2*np.pi)*(z/np.sqrt(3) + r*direction)


def input_text(a, mesh, cutoff, width, bands, david=2):
    mode = "bands" if bands else "scf"
    points = f"automatic\n{mesh} {mesh} {mesh} 0 0 0"
    if bands:
        rows = [" ".join(f"{x:.14f}" for x in k)+" 1" for k in rays(a)]
        points = f"tpiba\n{len(rows)}\n"+"\n".join(rows)
    return f"""&control
 calculation='{mode}', prefix='cu', pseudo_dir='./', outdir='./tmp', verbosity='high'
/
&system
 ibrav=2, A={a}, nat=1, ntyp=1, nbnd=10,
 ecutwfc={cutoff}, ecutrho={6*cutoff}, occupations='smearing',
 smearing='mv', degauss={width}
/
&electrons
 diago_david_ndim={david}, conv_thr=1.d-10, diago_full_acc=.true., mixing_beta=0.4
/
ATOMIC_SPECIES
Cu 63.546 Cu.UPF
ATOMIC_POSITIONS crystal
Cu 0 0 0
K_POINTS {points}
"""


def invoke(folder, pw, mode, text):
    (folder/f"{mode}.in").write_text(text)
    log = folder/f"{mode}.out"
    with log.open("w") as f:
        subprocess.run([pw, "-in", f"{mode}.in"], cwd=folder, stdout=f,
                       stderr=subprocess.STDOUT, check=True,
                       env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    if "JOB DONE" not in log.read_text() or "not converged" in log.read_text():
        raise RuntimeError(f"Inspect {log}")
    path = folder/"tmp/cu.save/data-file-schema.xml"
    shutil.copyfile(path, folder/f"{mode}.xml")
    return ET.parse(path).getroot()


def section(energy, r=RADII, theta=ANGLES):
    """One occupied central disk per slice. E is relative to the SCF chemical potential."""
    roots, deriv = [], []
    for row in energy:
        if row[0] >= 0 or row[-1] <= 0 or np.count_nonzero(np.diff(row < 0)) != 1:
            raise ValueError("No unique bracketed central contour")
        curve = PchipInterpolator(r, row)
        k = brentq(curve, r[0], r[-1])
        slope = curve.derivative()(k)
        if slope <= 0:
            raise ValueError("Nonpositive outward velocity")
        roots.append(k)
        deriv.append(k/slope)
    integrate = getattr(np, "trapezoid", None) or np.trapz
    area = 3*integrate(np.square(roots), theta)
    da = 6*integrate(deriv, theta)
    return dict(radii_inv_a=roots, area_inv_a2=float(area),
                equivalent_radius_inv_a=float(np.sqrt(area/np.pi)),
                frequency_t=float(c.hbar*area/(2*np.pi*c.e*c.angstrom**2)),
                band_mass_me=float(c.hbar**2*da/(2*np.pi*c.m_e*c.e*c.angstrom**2)))


def run(folder, pseudo, pw, mesh, cutoff, width, lattice_a=None, david=2):
    if hashlib.sha256(pseudo.read_bytes()).hexdigest() != SHA:
        raise ValueError("Unexpected Cu PAW file")
    folder.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(pseudo, folder/"Cu.UPF")
    a = lattice() if lattice_a is None else lattice_a
    scf = invoke(folder, pw, "scf", input_text(a, mesh, cutoff, width, False, david))
    if scf.findtext("output/convergence_info/scf_conv/convergence_achieved") != "true":
        raise RuntimeError("SCF not converged")
    bs = scf.find("output/band_structure")
    if float(bs.findtext("nelec")) != 11:
        raise ValueError("Expected 11 valence electrons")
    mu = float(bs.findtext("fermi_energy"))*HA
    bands = invoke(folder, pw, "bands", input_text(a, mesh, cutoff, width, True, david))
    states = bands.findall("output/band_structure/ks_energies")
    coords = np.array([np.fromstring(x.findtext("k_point"), sep=" ") for x in states])
    np.testing.assert_allclose(coords, list(rays(a)), atol=1e-8)
    levels = np.array([np.fromstring(x.findtext("eigenvalues"), sep=" ") for x in states])*HA-mu
    if levels[:, 4].max() >= 0 or levels[:, 6].min() <= 0:
        raise ValueError("Another band enters the sampled window")
    e = levels[:, 5].reshape(len(OFFSETS), len(ANGLES), len(RADII))
    return dict(qe=scf.find("general_info/creator").attrib, pseudo_url=URL, sha256=SHA,
                a_angstrom=a, mesh=mesh, cutoff_ry=cutoff, density_cutoff_ry=6*cutoff,
                smearing_mv_ry=width, scf_mu_ev=mu, L_minus_mu_ev=float(e[0,0,0]),
                offsets_inv_a=OFFSETS, angles_rad=ANGLES.tolist(), radial_grid_inv_a=RADII.tolist(),
                sixth_band_minus_mu_ev=e.tolist(), sections=[section(x) for x in e],
                coarser_sections=[section(x[::2,::2], RADII[::2], ANGLES[::2]) for x in e],
                material_tc_k=None, david=david)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("pseudo", type=Path)
    p.add_argument("--pw", default="pw.x")
    p.add_argument("--mesh", type=int, required=True)
    p.add_argument("--cutoff", type=int, required=True)
    p.add_argument("--width", type=float, required=True)
    p.add_argument("--lattice-a", type=float, help="Conventional FCC cell edge in angstrom (default: example CIF)")
    p.add_argument("--david", type=int, default=2, help="Davidson workspace multiplier")
    args = p.parse_args()
    print(json.dumps(run(**vars(args)), indent=2, allow_nan=False))
