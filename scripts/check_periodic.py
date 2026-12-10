"""Reproduce the FCC and atomic controls without transition data."""
import json
from pathlib import Path
from pymatgen.core import Structure
from wvdm_sc.periodic import FCC, hydrogen_shell_test
from wvdm_sc.microscopic import density_limit


def run():
    path = Path(__file__).resolve().parents[1]/"examples/cifs/01_Cu_FCC_normal_metal.cif"
    a = Structure.from_file(path).lattice.a
    rows = []
    for stars, shell in [(0, False), (1, False), (2, False), (2, True)]:
        for cutoff in (3, 4, 5):
            model = FCC(a, cutoff, stars, shell)
            meshes = (8, 16, 24, 32, 48) if cutoff == 4 else (8,)
            rows.append(dict(stars=stars, shell=shell, cutoff=cutoff, potential_ev=model.v,
                             face=[model.face_minimum(n) for n in (12, 24)] if cutoff == 4 else [],
                             **model.edges(), filling=[model.filling(n) for n in meshes]))
    return dict(scope="Illustrative monovalent screened FCC control only", a_angstrom=a,
                continuum=density_limit(4/a**3), cases=rows,
                extra_static_shell=hydrogen_shell_test(), material_tc_k=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
