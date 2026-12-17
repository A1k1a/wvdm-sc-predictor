"""WN01–04. Label-free controls from Pellegrini, Kukkonen and Sanna."""
from hashlib import sha256
from pathlib import Path
import zlib

import numpy as np

from . import screened, multiband
from .batch import theory_version
from .evidence import inventory

DIGEST = "b526aa09efc424eab8097636fc4ae50e5cd249a023c13e24ccaed97f220f6f1a"
PAPER = "https://arxiv.org/pdf/2304.14682"
NB = "Nb3Sn (A15 linear-chain SC)"
MG = "MgB2 (Honeycomb boride)"
HS = "H3S (200 GPa covalent hydride)"


def curves(pdf):
    """Only the two black polylines from Fig. 4 in this particular PDF."""
    raw = Path(pdf).read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Unexpected electronic or phonon source document")
    i = raw.index(b"\n348 0 obj\n")
    figure = zlib.decompress(raw[raw.index(b"stream\n", i)+7:]).decode("ascii")

    def path(marker, count):
        section = figure.split(marker, 1)[1].split("S Q", 1)[0].split()
        if len(section) != 3*count or section[2::3] != ["m"] + ["l"]*(count-1):
            raise ValueError("Expected one reviewed linear vector path")
        x, y = np.array([section[::3], section[1::3]], dtype=float)
        if not np.all(np.diff(x) > 0):
            raise ValueError("Unordered vector path")
        return x, y

    x, y = path("0 0 0 RG q 1 0 0 1 0 0 cm\n", 206)
    f, g = path("4.086 w\nq 1 0 0 1 0 0 cm\n", 880)
    return x, y, f, g


def read_grid(points, splits, *, frame=False):
    """WN01. The origin is marked by a separate vertical rule in the DOS."""
    if type(splits) is not int or splits < 1:
        raise ValueError("Expected positive subdivisions")
    x, y, f, g = points
    if frame:
        xi = 1000*(18*(x-64.801)/(707.398-64.801)-10)
        e = 27.5*(f-64.801)/(707.398-64.801)
        a = 1.75*(539.801-g)/153
    else:
        xi = 18000*(x-421.781)/(707.398-64.801)
        e = 25*(f-64.801)/(648.953-64.801)
        a = 1.5*(539.801-g)/(539.801-408.648)
    dos = 20*(160.359-y)/153
    if (not xi[0] < 0 < xi[-1] or e[0] <= 0 or np.any(a < 0) or np.any(dos < 0)
            or not np.all(np.diff(e) > 0) or not np.all(np.diff(xi) > 0)):
        raise ValueError("Source does not define a positive ordered spectrum")
    grid = np.r_[np.linspace(e[:-1], e[1:], splits, endpoint=False).T.ravel(), e[-1]]
    weights = 2*np.interp(grid, e, a)*np.gradient(grid)/grid
    weights[[0, -1]] /= 2
    return xi, dos, grid, weights


def moments(data):
    xi, dos, e, w = data
    return dict(span_mev=[float(xi[0]), float(xi[-1])],
                dos_at_zero_as_plotted=float(np.interp(0., xi, dos)),
                lambda_ep=float(w.sum()), log_phonon_mev=float(np.exp(w@np.log(e)/w.sum())))


def sample(data, source, cells, *, flat=False, pole=False):
    xi, dos, e, w = data
    rho = np.ones_like(dos) if flat else dos/np.interp(0., xi, dos)
    edges = [xi[0], xi[-1]]
    band = screened.band_grid(xi, rho, edges, np.full((2, 2), source["mu_static"]), cells)
    if pole:
        e, w = [source["log_phonon_mev"]], [source["lambda_ep"]]
    return band, e, w


def checks(points, source):
    """WN02. Change the frequency, energy quadrature and axes separately."""
    rows = []
    for name, options in (("dispersive", {}), ("flat", dict(flat=True)),
                          ("pole", dict(pole=True)), ("flat_pole", dict(flat=True, pole=True)),
                          ("loop", {}), ("no_static", {}), ("frame", {})):
        row = dict(case=name, runs=[])
        rows.append(row)
        last = None
        orders = [(128, 2, 1), (256, 2, 1), (512, 2, 1), (512, 4, 1),
                  (512, 8, 1), (512, 8, 2), (1024, 8, 2), (1024, 16, 2), (1024, 32, 2)]
        if name != "dispersive":
            orders = [(256, 4, 1), (512, 8, 2), (1024, 8, 2), (1024, 16, 2), (1024, 32, 2)]
        for modes, cells, splits in orders:
            data = read_grid(points, splits, frame=name == "frame")
            args = sample(data, source, cells, **options)
            result = screened.crossing(*args, modes, width_k=.005, start_k=last,
                                       loop=name == "loop", screened=name != "no_static")
            row["runs"].append(dict(cells=cells, splits=splits, **result))
            last = (result["lower_k"]+result["upper_k"])/2
    return rows


def report(pdf):
    from .sheet_inputs import _one, _widths, compare
    version = theory_version()
    points = curves(pdf)
    rows = inventory()["systems"]

    def values(system, kind):
        record, = [r for r in rows[system]["evidence"] if r["kind"] == kind]
        if kind == "published_rpa" and record["source"] != PAPER:
            raise ValueError("Unmatched source for RPA comparison")
        return record["values"]

    def other():
        v = values(MG, "published_rpa")
        dos = values(MG, "screened_two_sheet")
        width = values(MG, "sheet_widths")
        p = np.array([dos["n1_per_ev"], dos["n2_per_ev"]])
        b = 1000*np.array([width["halfwidth1_ev"], width["halfwidth2_ev"]])
        proj = np.sqrt(np.outer(p, p))/p.sum()
        yield MG, "isotropic", multiband.Sheets(p, b, np.full((2, 2), v["log_phonon_mev"]),
                                                v["lambda_ep"]*proj, v["mu_static"]*proj)
        v = values(HS, "published_rpa")
        scale = values(HS, "screened_width")
        if scale["pressure_gpa"] != 200:
            raise ValueError("Unreviewed pressure combination")
        for name, b in _widths(scale["bandwidth_ev"]):
            yield HS, name, _one(b, v, v["mu_static"])

    return dict(theory_version=version, source=PAPER, sha256=DIGEST, system=NB,
                material_tc_k=None, moments=[moments(read_grid(points, s)) for s in (1, 2, 4)],
                frame_moments=moments(read_grid(points, 2, frame=True)),
                cases=checks(points, values(NB, "published_rpa")),
                other_poles=[dict(system=system, material_tc_k=None,
                                  **compare(name, bands, (128, 256, 512, 1024)))
                             for system, name, bands in other()])
