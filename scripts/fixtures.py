"""Only the two archived coordinate conventions are defined for these checks."""
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CU = "examples/cifs/01_Cu_FCC_normal_metal.cif"
YBCO = "examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif"
DIGESTS = {
    CU: "13aae81cff087fe9bfbade4b80ba4ef573fd23b1390c9970cd01c5bc0167da01",
    YBCO: "f128182582562eb404ddf5d56f6c67080fdf311e8b58add797c19b92303de0af",
}


def fixture(name):
    path = ROOT / name
    if sha256(path.read_bytes()).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Changed CIF fixture {name}. Cell axes and site labels require review.")
    return path
