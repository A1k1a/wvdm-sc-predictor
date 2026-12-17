"""WB04–06, WB08, WB11. Reviewed finite-band comparisons. No temperature targets."""
import numpy as np
from scipy.sparse.linalg import ArpackError

from .evidence import inventory, SHEET_FIELDS
from .multiband import Sheets, crossing
from .weak import scale


def potentials(v, k):
    """WB05. Stay in one source convention for the DOS and phonon potential."""
    p = np.array([v[f"n{i+1}_per_ev"] for i in range(k)])
    potential = np.array([[v[f"v{min(i,j)+1}{max(i,j)+1}_ev"] for j in range(k)]
                          for i in range(k)])
    return p, potential*np.sqrt(np.outer(p, p))


def _two(v, widths, alternative):
    p = np.array([v["n1_per_ev"], v["n2_per_ev"]])
    e = np.array([[v["e11_mev"], v["e12_mev"]], [v["e12_mev"], v["e22_mev"]]])
    b = 1000*np.array([widths["halfwidth1_ev"], widths["halfwidth2_ev"]])
    ratio = np.sqrt(p[0]/p[1])
    for name, factor in (("forward", ratio), ("symmetric", 1.), ("reverse", 1/ratio)):
        def matrix(key):
            cross = v[key+"_cross"]*factor
            return np.array([[v[key+"_11"], cross], [cross, v[key+"_22"]]])
        mu = matrix("mu")
        yield name, Sheets(p, b, e, matrix("lambda"), mu)
        if alternative is not None:
            dos, g = potentials(alternative, 2)
            yield "other_phonons_"+name, Sheets(dos, b, e, g, mu)


def _widths(value):
    # An electronic window reported as a bandwidth might denote full or half width.
    return (("full", 500*value), ("half", 1000*value))


def _one(b, v, mu):
    return Sheets(np.ones(1), np.array([b]), np.array([[v["log_phonon_mev"]]]),
                  np.array([[v["lambda_ep"]]]), np.array([[mu]]))


def cases(evidence):
    data = {}
    for record in evidence:
        key = record["kind"]
        if key not in SHEET_FIELDS and key != "phonons":
            continue
        if key in data:
            raise ValueError("Ambiguous input set")
        data[key] = record["values"]
    if "screened_two_sheet" in data and "sheet_widths" in data:
        yield from _two(data["screened_two_sheet"], data["sheet_widths"], data.get("two_sheet"))
    if "screened_block" in data:
        v = data["screened_block"]
        for source in ("block", "valence"):
            for width, b in _widths(v[source+"_ev"]):
                name = source+"_"+width
                yield name, _one(b, v, v["mu_static"])
                if "three_sheet" in data:
                    p, g = potentials(data["three_sheet"], 3)
                    mu = (v["mu_static"]/p.sum())*np.sqrt(np.outer(p, p))
                    yield "three_"+name, Sheets(p, np.full(3, b),
                                               np.full((3, 3), v["log_phonon_mev"]), g, mu)
    if "screened_width" in data and "phonons" in data:
        v = data["screened_width"]
        if v["pressure_gpa"] != 200:
            raise ValueError("Unreviewed pressure combination")
        for width, b in _widths(v["bandwidth_ev"]):
            yield width, _one(b, data["phonons"], v["mu_static"])


def compare(name, bands, orders):
    """Same phonon inputs for all arms. Record failure without any fallback."""
    row = dict(name=name, bands=len(bands.weight), halfwidth_mev=bands.halfwidth.tolist())
    try:
        row["screened"] = [crossing(bands, n) for n in orders]
        last = orders[-1]
        row["phonons"] = crossing(bands, last, screened=False)
        row["loop"] = crossing(bands, last, loop=True)
        if row["bands"] > 1:
            row["common_phi"] = crossing(bands, last, common=True)
    except (ArithmeticError, ArpackError, np.linalg.LinAlgError) as exc:
        row["unresolved"] = str(exc)
    return row


def report():
    from .batch import theory_version
    version = theory_version()
    rows = []
    for system, entry in inventory()["systems"].items():
        evidence = entry["evidence"]
        results = [compare(name, b, (128, 256, 512, 1024)) for name, b in cases(evidence)]
        status = "conditional" if results else "missing_screened_inputs"
        if any("unresolved" in row for row in results):
            status = "unresolved"
        totals = [r["values"]["lambda_ep"] for r in evidence if r["kind"] in ("total_coupling", "phonons")]
        limits = [scale(lam, m) for lam in totals for m in (8192, 32768)]
        rows.append(dict(system=system, status=status, cases=results, material_tc_k=None,
                         phonon_scale_limits=limits))
    return dict(theory_version=version, systems=rows, wvdm_exchange_ev=None,
                scope="WB01-06. Flat electronic bands with static Coulomb matrices. "
                      "Sensitivity cases, no fitted pseudopotential or bulk prediction.")
