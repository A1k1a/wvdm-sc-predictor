"""DX01–03. Two holes already present before the singlet-removal experiment."""
import json
from math import pi

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from scripts.check_ten_sites import edges, terms
from wvdm_sc.exchange import (correlation, hop, lattice_terms, sector, singlet,
                              spin_squared, square, transition)


def lowest(h, roots, seed):
    start = np.random.default_rng(seed).normal(size=h.shape[0])
    e, v = eigsh(h, k=roots, ncv=4*roots, which="SA", v0=start)
    tol = 4096*np.finfo(float).eps*max(1., float(abs(h).sum(axis=1).max()))
    rank = np.count_nonzero(e-e[0] <= tol)
    ground = v[:, :rank]
    err = np.linalg.norm(h@ground-ground*e[:rank])
    if (rank == roots or e[rank]-e[0] <= 10*tol or err > tol
            or np.linalg.norm(ground.conj().T@ground-np.eye(rank)) > 1e-9):
        raise ValueError("Unresolved doped manifold")
    return ground, dict(energy_ev=float(e[0]), multiplicity=int(rank),
                        gap_ev=float(e[rank]-e[0]), residual_ev=float(err))


def pair_statistics(n, count, bonds, initial, final):
    """DX01. Real states, spin-diagonal one-particle density, fixed particle number."""
    src, dst = sector(n, count), sector(n, count-2)
    rank = initial.shape[1]
    gamma = np.empty((2, n, n))
    for spin in range(2):
        for i in range(n):
            for j in range(i+1):
                op = transition(src, src, (spin*n+j,), (spin*n+i,))
                gamma[spin, i, j] = gamma[spin, j, i] = np.sum(initial*(op@initial))/rank
    if not np.allclose(gamma.trace(axis1=1, axis2=2), [(count+1)//2, count//2], atol=1e-9, rtol=0):
        raise ValueError("One-particle trace failed")
    removed = np.array([singlet(n, src, dst, i, j)@initial for i, j, _ in bonds])
    flat = removed.reshape(len(bonds), -1)
    gram = (flat@flat.T)/rank
    wick = np.empty_like(gram)
    separate = np.empty_like(gram, dtype=bool)
    for a, (i, j, _) in enumerate(bonds):
        for b, (k, l, _) in enumerate(bonds):
            wick[a, b] = sum(up[i, k]*down[j, l]+up[i, l]*down[j, k]
                             for up, down in (gamma, gamma[::-1]))/2
            separate[a, b] = len({i, j, k, l}) == 4
    weights = {}
    for name, sign in (("extended_s", 1), ("dx2_y2", -1)):
        form = np.array([sign**axis for _, _, axis in bonds])/np.sqrt(len(bonds))
        state = np.tensordot(form, removed, axes=1)
        weights[name] = dict(ground=float(np.sum((final.T@state)**2)/rank),
                             integrated=float(form@gram@form), wick=float(form@wick@form),
                             connected=float(form@(gram-wick)@form),
                             disjoint_connected=float(form@((gram-wick)*separate)@form))
    return weights


def eight(count, theta=0.):
    x, y, u, v = lattice_terms(8, count)
    if theta == 0.:
        hopping = x+y
    else:
        basis = sector(8, count)
        one_way = sum(hop(8, basis, j, i) for i, j, _ in square(8))*np.exp(1j*theta/4)
        hopping = one_way+one_way.conj().T
    return -.482*hopping+diags(4.995*u+1.109*v)


def run(n, diagonal, roots, seed):
    if n not in (8, 10) or (n == 8 and diagonal):
        raise ValueError("Unknown periodic control")
    states, levels = [], []
    for count in (n-2, n-3, n-4):
        if n == 8:
            h = eight(count)
        else:
            nearest, extra = terms(count)
            h = nearest+extra if diagonal else nearest
        state, info = lowest(h, roots, seed)
        states.append(state)
        levels.append(dict(count=count, spin_squared=spin_squared(n, count, state), **info))
    bonds = square(8) if n == 8 else edges((1, -3))
    return dict(sites=n, diagonal=diagonal, seed=seed, roots=roots, sectors=levels,
                binding_ev=2*levels[1]["energy_ev"]-levels[0]["energy_ev"]-levels[2]["energy_ev"],
                initial=correlation(n, sector(n, n-2), states[0], bonds),
                weights=pair_statistics(n, n-2, bonds, states[0], states[-1]))


def twist(count, seed):
    # DX03. Only the energy is needed. A single root avoids using complex
    # degenerate vectors for symmetry or multiplicity assignments.
    values = []
    for angle in (0., -.5, .5, 1., 2.):
        h = eight(count, angle*pi)
        start = np.random.default_rng(seed).normal(size=h.shape[0])
        e, v = eigsh(h, which="SA", k=1, v0=start)
        err = np.linalg.norm(h@v-v*e)
        if err > 1e-9:
            raise ValueError("Unresolved twist energy")
        values.append(dict(theta_over_pi=angle, energy_ev=float(e[0]), residual_ev=float(err)))
    return dict(count=count, seed=seed, samples=values)


if __name__ == "__main__":
    for n, diagonal in ((8, False), (10, False), (10, True)):
        for roots, seed in ((12, 0), (20, 1)):
            print(json.dumps(run(n, diagonal, roots, seed), allow_nan=False), flush=True)
    for count in (6, 4):
        for seed in (0, 1):
            print(json.dumps(twist(count, seed), allow_nan=False), flush=True)
