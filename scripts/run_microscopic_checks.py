"""Reproduce the tests without reading any experimental transition labels."""
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from pymatgen.core import Structure

from wvdm_sc.microscopic import (single_electron, density_limit, box_addition, free_orbit,
                                vacuum_terms, two_body_control)

ROOT = Path(__file__).resolve().parents[1]


def run():
    cu_path = ROOT / "examples/cifs/01_Cu_FCC_normal_metal.cif"
    y_path = ROOT / "examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif"
    source = ROOT / "data/independent_inputs.json"
    cu = Structure.from_file(cu_path)
    ybco = Structure.from_file(y_path)
    # One itinerant electron per Cu is an independent valence assumption.
    density = len(cu) / cu.volume
    orbit = next(r for r in json.loads(source.read_text())["records"]
                 if r["kind"] == "oscillations" and r["system"].startswith("FeSe "))
    predictions = []
    for r in orbit["values"]:
        pred = free_orbit(r["frequency_t"])
        predictions.append(dict(orbit=r["orbit"], frequency_t=r["frequency_t"], **pred,
                                measured_mass_me=r["mass_me"], mass_error_me=r["mass_error_me"],
                                reported_parabolic_depth_mev=r["published_ef_mev"]))
    paths = [cu_path, y_path, source, Path(__file__).resolve(), ROOT/"wvdm_sc/microscopic.py",
             ROOT/"wvdm_sc/field_response.py"]
    return dict(scope="Conditional controls, no microscopic material transition inferred.",
                numpy=np.__version__, scipy=scipy.__version__,
                sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                single=single_electron(), copper_one_mobile_per_atom=density_limit(density),
                copper_periodic_box=[box_addition(density, len(cu)*n**3) for n in (2, 4, 8, 16, 32)],
                fese_bare_test=predictions,
                vacuum_at_ybco_spacings={axis: vacuum_terms(d) for axis, d in zip("ab", ybco.lattice.abc[:2])},
                auxiliary_cubic_two_body=[two_body_control(n, ybco.lattice.a, [.01, .005, .0025])
                                          for n in (6, 10, 14, 18, 24)],
                material_tc_k=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
