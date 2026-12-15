"""Streaming, content-addressed structure analysis with a separate theory step."""
from collections import Counter
from hashlib import sha256
from importlib.metadata import version
import json
import math
from pathlib import Path
import sqlite3
from spglib.error import SpglibError

from . import structures
from .evidence import REQUIRED
from .theory_snapshot import FILES


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def theory_version():
    package = Path(__file__).resolve().parent
    checkout = (package.parent / "pyproject.toml").is_file()
    for name, expected in FILES.items():
        if checkout:
            path = package.parent / name
        elif name.startswith("wvdm_sc/"):
            path = package / Path(name).name
        elif name == "data/independent_inputs.json":
            path = package / name
        else:
            continue
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Theory review required for {name}. Run scripts/sync_theory.py")
    return digest(dict(snapshot=FILES, requirements=REQUIRED,
                       adapter=sha256(Path(__file__).read_bytes()).hexdigest()))


def assess(geometry, conditions):
    """Reevaluate every run. No current evidence provider certifies a material."""
    return dict(unmet_requirements=list(REQUIRED), material_tc_k=None)


def run(folder, cache, radius, tolerance, conditions, emit):
    if not folder.is_dir() or not conditions.strip():
        raise ValueError("Provide a CIF directory and sample conditions")
    if not all(math.isfinite(x) and x > 0 for x in (radius, tolerance)):
        raise ValueError("Expected positive finite numerical settings")
    theory = theory_version()
    settings = dict(radius_a=radius, symprec_a=[tolerance, tolerance/10],
                    versions={lib: version(lib) for lib in ("numpy", "pymatgen", "spglib")},
                    algorithm=sha256(Path(structures.__file__).read_bytes()).hexdigest())
    counts = Counter()
    db = sqlite3.connect(cache)
    try:
        db.execute("CREATE TABLE IF NOT EXISTS geometry_v1 (key TEXT PRIMARY KEY, result TEXT)")
        for path in sorted(folder.rglob("*")):
            if not path.is_file() or path.suffix.lower() != ".cif":
                continue
            row = dict(source=path.relative_to(folder).as_posix(), conditions=conditions,
                       theory_version=theory, settings=settings, material_tc_k=None)
            try:
                raw = path.read_bytes()
                row["sha256"] = sha256(raw).hexdigest()
                key = digest([row["sha256"], settings])
                hit = db.execute("SELECT result FROM geometry_v1 WHERE key=?", (key,)).fetchone()
                if hit:
                    result = json.loads(hit[0])
                    counts["reused"] += 1
                else:
                    cell, notes = structures.parse_cif(raw)
                    row["warnings"] = notes
                    result = dict(geometry=structures.analyze(cell, radius, tolerance), warnings=notes)
                    with db:
                        db.execute("INSERT OR REPLACE INTO geometry_v1 VALUES (?, ?)",
                                   (key, json.dumps(result, allow_nan=False)))
                row.update(result)
                row["status"] = "geometry_only"
            except structures.AmbiguousSymmetry as exc:
                row.update(status="unresolved", error=str(exc), symmetry_checks=exc.checks)
            except (SpglibError, ValueError, KeyError, IndexError, ArithmeticError, RuntimeError, OSError, TypeError) as exc:
                row.update(status="unresolved", error=f"{type(exc).__name__}: {exc}")
            if row["status"] == "geometry_only":
                row.update(assess(row["geometry"], conditions))
            counts[row["status"]] += 1
            emit(row)
    finally:
        db.close()
    if not counts:
        raise ValueError("No CIF inputs found")
    return dict(counts)
