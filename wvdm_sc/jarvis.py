"""JV06–10. Reproducible adapters for Figshare 21370572 v4, no fitted inputs."""
from collections import Counter
from hashlib import sha256
import io
import json
from pathlib import Path
import zipfile

import numpy as np

from .batch import theory_version
from .evidence import REQUIRED
from .spectrum import KB, interval, positive, threshold

# Hashes also pin units, fields and the interpretation of the stability flag.
ARCHIVES = {
    "3D": ("4213651cee9b4c13a376dd74ac1f8d3bd9efcd451f1b8da615255c8df0e1487f",
           "jarvis_epc_data_figshare_1058.json", 1058),
    "2D": ("2f7edceaaf54bd026fc32c3d2985682cb924a2168b4b52cbddbb99416fcfea69",
           "jarvis_epc_data_2d.json", 161),
}


def read_source(path, kind, *, decimal_text=False):
    digest, filename, count = ARCHIVES[kind]
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected {kind} archive, review source and units")
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        data = json.loads(archive.read(filename), parse_float=str if decimal_text else float)
    if len(data) != count or len({r["jid"] for r in data}) != count:
        raise ValueError(f"Unexpected {kind} inventory")
    return data


def measure(record):
    """Reject bad spectra whole, including arbitrarily small negative weights."""
    if record.get("stability") != "stable":
        raise ValueError("not_stable")
    if record.get("press") != "0 GPa":
        raise ValueError("unknown_conditions")
    x, y = (np.asarray(record.get("a2F_original_"+key), dtype=float) for key in "xy")
    if (x.shape != (50,) or x.shape != y.shape or not np.all(np.isfinite(x))
            or not np.all(np.isfinite(y)) or not np.all(np.diff(x) > 0)):
        raise ValueError("invalid_grid")
    if np.any(y < 0):
        raise ValueError("negative_weight")
    if np.any((x <= 0) & (y != 0)):
        raise ValueError("nonpositive_energy_weight")
    if not np.any(y > 0):
        raise ValueError("empty_spectrum")
    active = y > 0
    return x[active], 2*y[active]*np.gradient(x)[active]/x[active]


def analyze(record, kind, width_k, max_n, temperatures=()):
    def solve(energy, mass):
        result = interval(energy, mass, width_k=width_k, max_n=max_n)
        result["queries"] = [threshold(energy, mass, result, t, 2*max_n)
                             for t in temperatures]
        return result

    from pymatgen.core import Composition
    formula = Composition(Counter(record["atoms"]["elements"])).reduced_formula
    row = dict(jid=record["jid"], dimension=kind, formula=formula,
               pressure=record["press"], material_tc_k=None)
    try:
        e, w = measure(record)
    except ValueError as exc:
        return dict(row, status=str(exc))
    # The two summary moments are a separate control, never used to rescale a grid.
    summary = (record.get("lamb"), record.get("wlog"))
    if not all(type(x) in (float, int) and np.isfinite(x) and x > 0 for x in summary):
        pole, ratios = None, None
    else:
        lam, log_k = summary
        ratios = dict(coupling=float(w.sum()/lam),
                      log_energy=float(np.exp(np.average(np.log(e), weights=w))/(KB*log_k)))
        pole = solve([log_k*KB], [lam])
    grid = solve(e, w)
    return dict(row, status="conditional", grid=grid, single_pole=pole,
                grid_over_source=ratios)


def scan(bulk, sheet, width_k=0.1, max_n=256, temperatures=()):
    temperatures = tuple(positive(t) for t in temperatures)
    if len(temperatures) != len(set(temperatures)):
        raise ValueError("Duplicate query temperature")
    version = theory_version()
    rows = []
    for kind, path in (("3D", bulk), ("2D", sheet)):
        for record in read_source(path, kind):
            rows.append(analyze(record, kind, width_k, max_n, temperatures))
    return dict(theory_version=version, source="10.6084/m9.figshare.21370572.v4",
                sha256={key: value[0] for key, value in ARCHIVES.items()},
                assumptions="Positive isotropic spectrum, no repulsion, common mass and pairing. "
                            "WP01 or positive normalized mixtures above the same gap.",
                numerics=dict(width_k=width_k, max_n=max_n, query_n=2*max_n, gamma_order=128),
                temperatures_k=temperatures,
                unmet_requirements=REQUIRED, material_tc_k=None,
                counts=dict(Counter(r["status"] for r in rows)), rows=rows)
