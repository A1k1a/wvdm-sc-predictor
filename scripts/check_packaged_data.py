"""Smoke test the installed package in isolated Python mode."""
from importlib.util import find_spec
from pathlib import Path
import wvdm_sc
from wvdm_sc.batch import theory_version
from wvdm_sc.evidence import inventory, registry_path

package = Path(wvdm_sc.__file__).resolve().parent
assert package != Path(__file__).resolve().parents[1] / "wvdm_sc"
assert registry_path().parent == package / "data"
assert {p.name for p in registry_path().parent.glob("*.json")} == {"independent_inputs.json"}
assert inventory()["material_predictions"] == 0
assert len(inventory()["systems"]) == 21
assert find_spec("wvdm_sc.kernel") is None
assert len(theory_version()) == 64
