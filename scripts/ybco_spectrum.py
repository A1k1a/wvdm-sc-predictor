"""YB01–03. Read the two paths from the exact arXiv v1 PDF. No Tc input."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import zlib

import numpy as np
from scipy.integrate import trapezoid

from wvdm_sc.loop_kernel import root
from wvdm_sc.spectral_kernel import isotropic_root, signed_bound

PDF_SHA256 = "c3a0b6c28ddad491d0e365c053552dc4c61fefcc0d7fd1ae3ee6437572cb4e9b"


def read_paths(pdf):
    # Parse only the verified PDF. The dashed s-wave curve has a continuous
    # vector path in the stream even where the rendered stroke has gaps.
    if sha256(pdf).hexdigest() != PDF_SHA256:
        raise ValueError("Expected the reviewed arXiv:0908.4212v1 PDF")
    marker = b"[ 22.8518 13.7111 ] 0 d\n4.57035 w\n0 0 0 RG\n"
    for m in re.finditer(rb"\bstream\r?\n", pdf):
        try:
            raw = zlib.decompress(pdf[m.end():])
        except zlib.error:
            continue
        if marker in raw:
            a, b = raw.split(marker, 1)[1].split(b"S\n[ ] 0 d\n1 0 0 RG\n", 1)
            paths = []
            for block in (a, b.split(b"\nS\n", 1)[0]):
                points = np.array(re.findall(rb"([\d.]+) ([\d.]+) [ml]", block), dtype=float)
                if points.shape != (80, 2):
                    raise ValueError("Unexpected path sampling")
                x, y = points.T
                paths.append((80*(x-3792.02)/(5239.30-3792.02), .01*(y-4569.87)/(5280.71-4569.87)))
            (energy, s), (other, d) = paths
            if not np.array_equal(energy, other) or not np.all(np.diff(energy) > 0):
                raise ValueError("Inconsistent energy axes")
            return energy, s, d
    raise ValueError("Missing figure 5")


def moments(energy, s, d):
    if (not np.isfinite([energy, s, d]).all() or min(s) < 0 or max(s) <= 0
            or min(energy) <= 0 or not np.all(np.diff(energy) > 0)):
        raise ValueError("Require positive energy, nonnegative nonzero s spectrum and finite data")
    rows = []
    for pieces in (1, 4, 16, 64):
        x = np.linspace(energy[:-1], energy[1:], pieces, endpoint=False).T.ravel()
        x = np.append(x, energy[-1])
        y = np.interp(x, energy, s)
        area = trapezoid(y, x)
        rows.append(dict(subdivisions=pieces, s_area=float(area),
                         d_area=float(trapezoid(np.interp(x, energy, d), x)),
                         log_mev=float(np.exp(trapezoid(y*np.log(x), x)/area))))
    centers = np.arange(len(s))+.5
    return dict(piecewise_linear=rows, one_mev_bins=dict(
        max_center_offset_mev=float(max(abs(centers-energy))), s_area=float(sum(s)),
        d_area=float(sum(d)), log_mev=float(np.exp(s@np.log(centers)/sum(s)))))


def analyze(pdf):
    energy, s, d = read_paths(pdf)
    summary = moments(energy, s, d)
    bins = summary["one_mev_bins"]
    if (round(bins["s_area"], 3), round(bins["d_area"], 3)) != (.246, .022):
        raise ValueError("Spectral areas fail comparison with Table I")
    centers = np.arange(len(s)) + .5
    blocks = []
    for n in (128, 512, 2048, 8192):
        blocks.append(dict(modes=n, d_bound_both=signed_bound(centers, d, n),
                           s_conventional=isotropic_root(centers, s, n, False),
                           s_loop=isotropic_root(centers, s, n, True)))
    return dict(source="https://arxiv.org/pdf/0908.4212v1", sha256=PDF_SHA256,
                figure=5, table_I=dict(s=.246, d=.022), **summary,
                midpoint_single_mode_8192=root(bins["s_area"], bins["log_mev"], 8192, False),
                midpoint_multimode=blocks, material_tc_k=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("pdf", type=Path)
    args = parser.parse_args()
    print(json.dumps(analyze(args.pdf.read_bytes()), indent=2, allow_nan=False))
