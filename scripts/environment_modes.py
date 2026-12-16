"""YR05–06, YR10–12. Project the inverse positive bath matrix without forming it."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from scripts.lco_bridge import EV


def compress(transitions, gaps, densities, sizes):
    """Each size is an even dimension of a nested two-vector Krylov space."""
    if (gaps.ndim != 1 or min(gaps) <= 0 or transitions.shape != (len(densities), len(gaps))
            or densities.shape != (len(transitions), 2)
            or not all(np.isfinite(x).all() for x in (transitions, gaps, densities))
            or not sizes or sorted(set(sizes)) != sizes
            or any(n < 2 or n % 2 or n > len(gaps) for n in sizes)):
        raise ValueError("Invalid environment dimensions, gaps or projections")
    gap = float(min(gaps))
    scaled = np.ascontiguousarray(transitions*(2/np.sqrt(gaps)))
    factor = cho_factor(np.eye(len(scaled))+scaled@scaled.T, lower=True)
    p = (scaled.T@densities)*gaps[:, None]

    def apply(x):
        y = x*(gap/gaps[:, None])
        return (y-scaled.T@cho_solve(factor, scaled@y))*(gap/gaps[:, None])

    basis = np.empty((len(gaps), sizes[-1]), order="F")
    image = np.empty_like(basis)
    results = []
    work = p
    for m in range(0, sizes[-1], 2):
        for _ in range(2):
            work = work-basis[:, :m]@(basis[:, :m].T@work)
        block, r = np.linalg.qr(work)
        if np.min(abs(r.diagonal())) < np.finfo(float).eps*np.linalg.norm(r):
            raise ValueError("Dependent Krylov block")
        basis[:, m:m+2] = block
        work = apply(block)
        image[:, m:m+2] = work
        n = m+2
        if n not in sizes:
            continue
        v = basis[:, :n]
        error = np.linalg.norm(v.T@v-np.eye(n))
        compressed = v.T@image[:, :n]
        q, u = np.linalg.eigh((compressed+compressed.T)/2)
        if not (error < 1e-9 and min(q) > 0 and max(q) <= 1+1e-10):
            raise ValueError("Unresolved bath spectrum")
        omega = gap/np.sqrt(q)
        weight = ((u.T@(v.T@p))/omega[:, None])**2
        results.append(dict(size=n, orthogonality=float(error), omega_ev=(omega*EV).tolist(),
                            strengths_ev=(weight.T*EV).tolist()))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    with np.load(folder/"reference.npz") as data:
        d = data["pair"]
        difference = (d[:, :1]-d[:, [6, 12]])/np.sqrt(2)
        result = compress(np.load(folder/"transitions.npy", mmap_mode="r"),
                          data["gaps"], difference, [16, 32, 64, 128, 256])
    with (folder/"modes.json").open("x") as f:
        json.dump(result, f, allow_nan=False)
