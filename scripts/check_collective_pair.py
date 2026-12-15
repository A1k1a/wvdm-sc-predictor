"""KV01–26. Rebuild both conditional geometry controls without reading Tc."""
from hashlib import sha256
import json
from pathlib import Path

from scripts.fixtures import YBCO, fixture
from scripts.lco_bridge import A
from wvdm_sc.collective import report

ROOT = Path(__file__).resolve().parents[1]


def run():
    cif = fixture(YBCO)
    path = ROOT/"data/pairing_channels.json"
    inputs = json.loads(path.read_text())
    if inputs["geometry"] != YBCO:
        raise ValueError("Mismatched oxygen geometry")
    x, y = (inputs["bridges"][axis] for axis in ("a", "b"))
    if x["height_a"] != y["height_a"]:
        raise ValueError("This control requires equal heights")
    out = report(x["span_a"], y["span_a"], x["height_a"])
    lco = report(A, A, 0.)
    controls = {}
    for name, data in [("YBa2Cu3O7_example", out), ("La2CuO4_tetragonal", lco)]:
        controls[name] = {key: data.pop(key) for key in ("geometry_a", "matched", "bohr", "central_cage")}
    if out != lco:
        raise ValueError("The auxiliary lattice should be independent of material geometry")
    sources = [cif, path, ROOT/"scripts/lco_bridge.py", ROOT/"data/lco_response.json"]
    return dict(**out, geometries=controls,
                sha256={str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in sources})


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
