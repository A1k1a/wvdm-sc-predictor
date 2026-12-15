"""Fetch explicit Materials Project IDs into a new, provenance-stamped CIF directory."""
import argparse
from datetime import datetime, timezone
from pathlib import Path
import re

from pymatgen.io.cif import CifWriter


def fetch(summary, ids, directory, batch_size):
    if not ids or not all(re.fullmatch(r"mp-[0-9]+", item) for item in ids):
        raise ValueError("Expected one mp-<number> identifier per line")
    if len(set(ids)) != len(ids) or batch_size <= 0:
        raise ValueError("Require unique IDs and a positive batch size")
    directory.mkdir(parents=True, exist_ok=False)
    missing = []
    for start in range(0, len(ids), batch_size):
        group = ids[start:start + batch_size]
        pending = set(group)
        docs = summary.search(material_ids=group, deprecated=False,
                              fields=["material_id", "structure", "last_updated"])
        for doc in docs:
            key = str(doc.material_id)
            if key not in pending:
                raise ValueError("Unexpected or duplicate response ID")
            pending.remove(key)
            now = datetime.now(timezone.utc).isoformat()
            with (directory / f"{key}.cif").open("x", encoding="utf-8") as out:
                out.write(f"# Materials Project {key} updated={doc.last_updated} retrieved={now}\n")
                out.write(str(CifWriter(doc.structure, significant_figures=14)))
        missing.extend(sorted(pending))
    return missing


if __name__ == "__main__":
    import os
    from mp_api.client import MPRester

    parser = argparse.ArgumentParser()
    parser.add_argument("ids", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--batch-size", type=int, default=100)
    args = parser.parse_args()
    with MPRester(os.environ["MP_API_KEY"]) as api:
        missing = fetch(api.materials.summary, args.ids.read_text().splitlines(),
                        args.directory, args.batch_size)
    if missing:
        raise SystemExit("Missing active records: " + ", ".join(missing))
