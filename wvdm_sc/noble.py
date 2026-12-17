"""WG12–13. Inspect two elemental controls separately from the ten positive references."""
from hashlib import sha256
from pathlib import Path
import zlib

import numpy as np
from scipy import constants as c

from .density import compare
from .evidence import inventory

DIGEST = "c1272f81e8763c1febcedbcf7715ed3839c735f8eac82ca7e0169374cf0b0af6"
PAPER = "https://patrickehopkins.com/wp-content/uploads/2020/07/giri2020ac.pdf"
# Red cumulative lambda paths in Giri et al., Fig. 3(b,d).
PANELS = {
    "Cu (FCC normal metal)": ("515.491 467.603", 1436, 8., .2, 61.421),
    "Au (FCC noble metal)": ("504.581 325.845", 1556, 5., .25, 65.160),
}


def outlines(pdf):
    raw = Path(pdf).read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Unexpected cumulative phonon source")
    i = raw.index(b"\r87 0 obj\r")
    page = zlib.decompress(raw[raw.index(b"stream\r\n", i)+8:]).decode("latin1")
    for name, (origin, count, _, _, _) in PANELS.items():
        marker = "0 .95068 .99158 0 k\nq 1 0 0 1 "+origin+" cm "
        data = page.split(marker, 1)[1].split("\nf\n", 1)[0].split()
        if data[2::3] != ["m"]+["l"]*(count-1):
            raise ValueError("Unreviewed plot geometry")
        xy = np.array([data[::3], data[1::3]], dtype=float)
        if not np.array_equal(xy[:, 0], xy[:, -1]):
            raise ValueError("Unclosed cumulative outline")
        yield name, xy


def moments(name, curve, steps):
    if type(steps) is not int or steps < 2:
        raise ValueError("Invalid frequency resolution")
    _, _, end, size, height = PANELS[name]
    x, y = curve
    left, right = x.min(), x.max()
    if not left < right or not np.isfinite(curve).all():
        raise ValueError("Invalid cumulative path")

    def center(q):
        if q in (left, right):
            levels = y[x == q]
        else:
            hit = (x[:-1] <= q) != (x[1:] <= q)
            i = np.flatnonzero(hit)
            if len(i) < 2 or len(i) % 2:
                raise ValueError("Missing outline segment")
            levels = y[i]+(q-x[i])*(y[i+1]-y[i])/(x[i+1]-x[i])
        return (levels.min()+levels.max())/2

    mass = size*np.diff([center(q) for q in np.linspace(left, right, steps+1)])/height
    freq = end*(np.arange(steps)+.5)/steps
    if not mass.sum() > 0:
        raise ValueError("No cumulative weight")
    thz = np.exp(mass@np.log(freq)/mass.sum())
    return dict(steps=steps, lambda_ep=float(mass.sum()), log_phonon_thz=float(thz),
                log_phonon_mev=float(c.h*1e15*thz/c.e),
                negative_increment_weight=float(-mass[mass < 0].sum()))


def report(pdf):
    from .batch import theory_version
    version = theory_version()
    registry = inventory()["systems"]
    systems = []
    for name, curve in outlines(pdf):
        records = registry[name]["evidence"]
        cell, = [r["values"] for r in records if r["kind"] == "valence_cell"]
        source, = [r for r in records if r["kind"] == "total_coupling"]
        scans = [moments(name, curve, m) for m in (64, 128, 256, 512, 1024, 2048)]
        if any(r["negative_increment_weight"] > 0 for r in scans):
            raise ValueError("Nonmonotone cumulative coupling")
        runs = []
        for kind, lam in (("table", source["values"]["lambda_ep"]), ("curve", scans[-1]["lambda_ep"])):
            v = dict(lambda_ep=lam, log_phonon_mev=scans[-1]["log_phonon_mev"])
            runs.append(dict(source=kind, pole=v, controls=compare(v, cell)))
        systems.append(dict(system=name, moments=scans, cases=runs, material_tc_k=None))
    return dict(theory_version=version, systems=systems, sha256=DIGEST, source=PAPER,
                locator="Giri et al., Fig. 3(b,d) and Table 1",
                scope="WG12–13. No minimum detectable crossing or classification assumed.")
