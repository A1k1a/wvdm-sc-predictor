"""WG10–11. Post-solve operator diagnostics on matched finite grids."""
import csv
import json
from math import ceil, fsum, log, pi
import sys

from .compare_controls import ROOT, table
from wvdm_sc.frequency_blocks import evaluate, operator
from wvdm_sc.sheet_inputs import _one
from wvdm_sc.spectrum import KB


def size_effect(case, temperature, m, p):
    """WG14–16. Compare only the two arms with identical dispersion.

    The common normal solution leaves the change 2 delta(mu_eff) r r^T
    with r_i = sqrt(g_i). Its only possible nonzero eigenvalue is its
    trace. This checks the compressed matrix at the reference temperature.

    Separately, on any uniform grid A_i >= pi*t*(2i+1). For i<J use
    g_i <= 1/(2i+1). For i>=J use g_i <= 2B/[pi^2*t*(2i+1)^2].
    Bound decreasing sums by integrals starting at 0 after the first
    term and J-1 for the tail. The resulting bound on 2 sum g_i holds
    even for the infinite uniform grid. Static tail elimination contracts
    the mu difference. This bounds the size effect alone, without
    certifying the absolute onset or the block quadrature.
    """
    boost, ring = case["controls"][-2:]
    width = boost["halfwidth_mev"]
    if (width != ring["halfwidth_mev"] or
            not 0 <= boost["mu"]-ring["mu"] <= ring["ring_mu_change_bound"]):
        raise ValueError("Unmatched form-factor controls")
    t = KB*temperature
    j = ceil(width/(pi*t))
    bound = 2+log(2*j-1)+2*width/(pi*pi*t*(2*j-1))

    def diag(r):
        band = _one(width, case["pole"], r["mu"])
        return operator(band, temperature, m, p)[0].diagonal().copy()

    return fsum(diag(ring)-diag(boost)), bound*ring["ring_mu_change_bound"]


def check(system, case, temperature):
    pole = case["pole"]
    scale = pole["log_phonon_mev"]/(2*pi*KB*temperature)
    rows = []
    for p, span in ((32, 256), (64, 1024), (96, 1024)):
        m = max(2, ceil(span*scale))
        values = {}
        for r in case["controls"]:
            band = _one(r["halfwidth_mev"], pole, r["mu"])
            values[r["arm"]] = evaluate(band, temperature, m, p)
        rows.append(values)
    point = values["point"][0]
    trace, bound = size_effect(case, temperature, m, p)
    if not -1e-11 <= values["ring"][0]-values["boost"][0] <= trace+1e-11:
        raise ArithmeticError("Leading shift outside rank-one norm")
    return dict(system=system, source=case["source"], reference_k=temperature,
                modes=m, blocks=values["point"][3],
                **{arm: round(v[0], 10) for arm, v in values.items()},
                minimum_norm_for_instability=round(max(0., 1-point), 9),
                minimum_norm_for_equality=round(abs(1-point), 9),
                ring_block_norm=trace, ring_uniform_norm_bound=bound,
                point_change_from_coarse=round(abs(point-rows[0]["point"][0]), 10),
                point_last_change=round(abs(point-rows[1]["point"][0]), 10),
                max_eigen_residual=max(v[2] for row in rows for v in row.values()),
                max_normal_residual=max(v[1] for row in rows for v in row.values()))


def diagnostics():
    gas = json.loads((ROOT/"density_control.json").read_text())
    source = json.loads((ROOT/"source_spectrum.json").read_text())
    with (ROOT/"labels.csv").open() as f:
        comparisons = list(table(gas, source, csv.DictReader(f)))
    for r, row in zip(gas["systems"], comparisons, strict=True):
        if r["system"] != row["system"]:
            raise ValueError("Unaligned systems")
        for case in r["cases"]:
            for t in sorted({row["comparison_low_k"], row["comparison_high_k"]}):
                if t > 0:
                    yield check(r["system"], case, t)


if __name__ == "__main__":
    data = list(diagnostics())
    writer = csv.DictWriter(sys.stdout, list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
