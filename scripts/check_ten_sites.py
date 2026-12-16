"""EX14. A second torus, with and without diagonal terms from the same table."""
from functools import lru_cache
import json
from math import sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from wvdm_sc.exchange import correlation, hop, occupations, sector, singlet


def edges(steps):
    return [(i, (i+s) % 10, a) for i in range(10) for a, s in enumerate(steps)]


@lru_cache(maxsize=3)
def terms(count):
    basis = sector(10, count)
    up, down = occupations(10, basis)
    density = up+down

    def shell(steps, h, v):
        pairs = edges(steps)
        kinetic = sum(hop(10, basis, i, j) for i, j, _ in pairs)
        charge = sum(density[i]*density[j] for i, j, _ in pairs)
        return h*(kinetic+kinetic.T)+diags(v*charge)

    return (shell((1, -3), -.482, 1.109)+diags(4.995*(up*down).sum(axis=0)),
            shell((-2, 4), .073, .765))


def run(diagonal, roots, seed):
    states, levels = [], []
    for count in (10, 9, 8):
        base, extra = terms(count)
        h = base+extra if diagonal else base
        initial = np.random.default_rng(seed).normal(size=h.shape[0])
        e, v = eigsh(h, k=roots, ncv=4*roots, which="SA", v0=initial)
        tol = 4096*np.finfo(float).eps*float(abs(h).sum(axis=1).max())
        rank = int(np.count_nonzero(e-e[0] <= tol))
        v = v[:, :rank]
        error = np.linalg.norm(h@v-v*e[:rank])
        if (rank == roots or e[rank]-e[0] <= 10*tol or error > tol
                or np.linalg.norm(v.T@v-np.eye(rank)) > 1e-10):
            raise ValueError("Unresolved ten-site eigenspace")
        states.append(v)
        levels.append(dict(electrons=count, dimension=h.shape[0], residual=float(error),
                           energy=float(e[0]), multiplicity=rank, gap=float(e[rank]-e[0])))
    half, _, final = states
    src, dst = sector(10, 10), sector(10, 8)
    pairs = edges((1, -3))
    bonds = [singlet(10, src, dst, i, j)@half for i, j, _ in pairs]
    weights = {}
    for name, sign in (("extended_s", 1), ("dx2_y2", -1)):
        out = sum(sign**a*p for p, (_, _, a) in zip(bonds, pairs, strict=True))/sqrt(len(pairs))
        weights[name] = dict(ground_weight=float(np.sum((final.T@out)**2)/half.shape[1]),
                             total_weight=float(np.sum(out**2)/half.shape[1]))
    return dict(diagonal=diagonal, roots=roots, seed=seed, sectors=levels, pair_removal=weights,
                half_filled=correlation(10, src, half, pairs),
                hole_binding=2*levels[1]["energy"]-levels[0]["energy"]-levels[2]["energy"])


if __name__ == "__main__":
    for diagonal in (False, True):
        for k, seed in ((12, 0), (20, 1)):
            print(json.dumps(run(diagonal, k, seed), allow_nan=False), flush=True)
