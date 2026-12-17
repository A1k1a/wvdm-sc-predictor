"""JW01, JW06. Screened reference cases with immutable source provenance."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np
from scipy import constants

from .batch import theory_version
from .evidence import REQUIRED
from .jarvis import ARCHIVES, measure, read_source
from .screened import band_grid, crossing

ISOME = "2327b5c67d80fe0686fa7ec33ce8b7aefcec9689"
MANTEL = "928e08eef88b74dad757a45177b00b23495efdaa"
HASHES = {
    "Nb.a2f": "7de180b0f6bec0d49fe07c55af49511575bd8f435b7e4e866e6002179611029d",
    "Nb.dos": "fc4d541fbe6dcfca162fc306e2355cf1a3cf8966188d3a7db0882916a974cb24",
    "Weep.dat": "032698e9aab3600e79011739fa47e4c962ea2d2348d05abf45a41489b7bc54d8",
    "02_Al-dos.dat": "3ba51c973ef28dccb0b9f816ee99735658fff29fc47c35216d76efd7a53b3feb",
    "02_Al-W_ee.dat": "870021921218b9294e94646a96915826e78947f25aec546bc70769790d81cf3a",
}


def table(folder, name):
    raw = (Path(folder)/name).read_bytes()
    if sha256(raw).hexdigest() != HASHES[name]:
        raise ValueError(f"Unreviewed data for {name}")
    return np.loadtxt(BytesIO(raw)).T


def bands(folder, subdivisions, *, triangle=None):
    # Source header EF values are in eV, independently for the DOS and W.
    for element, dos, matrix, spins, ef_dos, ef_w in (
            ("Nb", "Nb.dos", "Weep.dat", 2, 17.850, 17.862867078),
            ("Al", "02_Al-dos.dat", "02_Al-W_ee.dat", 1, 0., 0.)):
        x, rho = table(folder, dos)[:2]
        left, right, w = table(folder, matrix)
        y = np.unique(left)
        if not (np.array_equal(left, np.repeat(y, len(y))) and
                np.array_equal(right, np.tile(y, len(y)))):
            raise ValueError("Unexpected ordering of interaction energies")
        values = w.reshape(len(y), -1)*1000
        if triangle is not None:
            select = {"lower": np.tril, "upper": np.triu}[triangle]
            values = select(values)+select(values).T-np.diag(values.diagonal())
        yield element, band_grid(1000*(x-ef_dos), rho/(spins*1000),
                                 1000*(y-ef_w), values,
                                 subdivisions)


def phonons(folder, bulk):
    raw = table(folder, "Nb.a2f")
    if raw.shape != (21, 2000) or raw[0, 0] != 0 or np.any(raw[1:] < 0):
        raise ValueError("Invalid source grid")
    # JW06. Positive support only. The nonzero broadened origin cannot be
    # integrated as a continuous spectrum down to zero.
    e = raw[0, 1:] * constants.h*1e15/constants.e
    weights = 2*raw[1:, 1:]*np.gradient(e)/e
    alt = weights[14].copy()
    weights[:, [0, -1]] /= 2
    controls = {"Nb_IsoME": (e, weights[14]), "Nb_endpoint_check": (e, alt)}
    for row in read_source(bulk, "3D"):
        if row["jid"] in ("JVASP-816", "JVASP-934"):
            controls[row["jid"]] = measure(row)
    return controls, [(e, w) for w in weights]


def run(folder, bulk, n=256, subdivisions=2, *, breadth=False):
    """A comparison at one numerical resolution. No experimental inputs."""
    revision = theory_version()
    controls, series = phonons(folder, bulk)
    results = []
    for name, band in bands(folder, subdivisions):
        for key in (("Nb_IsoME", "JVASP-934") if name == "Nb" else ("JVASP-816",)):
            e, w = controls[key]
            row = dict(element=name, phonons=key, same_source=(key == "Nb_IsoME"),
                       material_tc_k=None, mu_static=band.mu,
                       max_w_asymmetry_mev=band.antisymmetry_mev,
                       energy_domain_mev=[float(band.edges[0]), float(band.edges[-1])],
                       lambda_ep=float(w.sum()))
            for kind, options in (("phonons_only", dict(screened=False)),
                                  ("screened", {}), ("screened_loop", dict(loop=True))):
                row[kind] = crossing(band, e, w, n, **options)
            if breadth:
                row["quadrature_check"] = crossing(band, e, w, n, tolerance=1e-12,
                                                   simpson=False)
                if key == "Nb_IsoME":
                    row["endpoint_check"] = crossing(band, *controls["Nb_endpoint_check"], n)
                    row["all_smearings"] = [dict(column=i, lambda_ep=float(m.sum()),
                                                 **crossing(band, a, m, n))
                                            for i, (a, m) in enumerate(series, 1)]
            results.append(row)
    return dict(theory_version=revision, source_sha256={**HASHES, "3D": ARCHIVES["3D"][0]},
                isome_commit=ISOME, mantel_commit=MANTEL, active_modes=n,
                energy_subdivisions=subdivisions, material_tc_k=None,
                assumptions="Fixed Fermi reference, no band shift, static W, isotropic linear onset",
                unmet_requirements=REQUIRED, cases=results)
