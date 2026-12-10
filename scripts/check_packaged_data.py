"""Run with Python isolated from the checkout after installing the wheel."""
from pathlib import Path

from wvdm_sc.benchmarks import (
    _resolve_data_file, get_canonical_benchmarks, get_holdout_validation_set,
    get_pure_mode_b_blind_manifest,
)


def main():
    root = _resolve_data_file("benchmarks.json").parent.parent
    if root == Path(__file__).resolve().parents[1]:
        raise RuntimeError("Expected installed package data, found checkout")
    from wvdm_sc.evidence import inventory
    assert len(inventory()["systems"]) == 21
    assert len(get_canonical_benchmarks()) == 15
    assert len(get_holdout_validation_set()) == 8
    entries = get_pure_mode_b_blind_manifest()["entries"]
    assert len(entries) == 20
    assert all((root / item["cif_relpath"]).is_file() for item in entries)
    print("Installed benchmark data and all 20 CIF files found.")


if __name__ == "__main__":
    main()
