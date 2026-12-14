"""Separate screening, Fourier truncation and basis effects without a fit."""
import json
from pathlib import Path
from scripts.fixtures import CU, fixture
from pymatgen.core import Structure
from wvdm_sc.dielectric_screening import ScreenedFCC

ROOT = Path(__file__).resolve().parents[1]


def calculate(a, response, two, cutoff, mesh):
    model = ScreenedFCC(a, cutoff, response, two)
    fill = model.filling(mesh)
    mu = (fill["occupied_ev"]+fill["empty_ev"])/2
    edges = model.edges()
    return dict(response=response, two_stars=two, cutoff=cutoff, mesh=mesh,
                V111_ev=model.table[3], V200_ev=model.table[4],
                depth_ev=fill["depth_mid_ev"], L_minus_mu_ev=edges["L_lower_ev"]-mu,
                gamma_mass_me=edges["gamma_curvature"][-1]["mass_me"],
                L_split_ev=edges["L_split_ev"],
                face=[model.face_minimum(n) for n in (12, 24)], mu_ev=mu)


def run():
    path = CU
    a = Structure.from_file(fixture(path)).lattice.a
    rows = [calculate(a, response, two, cutoff, mesh)
            for response in ("tf", "lindhard") for two in (True, False)
            for cutoff, mesh in ([(3, 12), (4, 12), (5, 12), (4, 24), (4, 32)]
                                + ([] if two else [(6, 12), (7, 12), (8, 12), (6, 24), (5, 32)]))]
    return dict(scope="Monovalent point-ion controls only", structure=path,
                a_angstrom=a, cases=rows, material_tc_k=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
