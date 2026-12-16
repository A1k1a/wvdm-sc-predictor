"""EX03–21. Fixed-number, spin-independent controls for singlet pair removal."""
from functools import lru_cache
from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy import constants
from scipy.sparse import csr_matrix, diags

from .collective import BOHR, MATCHED
from .physics import _check, _positive


POINTS = [(u, v) for u in range(4) for v in range(4) if (u+v) % 2 == 0]


def square(sites):
    """EX08. Site indices and axis (0 for x, 1 for y) for each undirected edge."""
    if sites == 4:
        return [(i, (i+1) % 4, i % 2) for i in range(4)]
    if sites != 8:
        raise ValueError("Need the open square or tilted eight-site torus")
    return [(i, POINTS.index(((u+1) % 4, (v+step) % 4)), axis)
            for i, (u, v) in enumerate(POINTS) for axis, step in enumerate((1, -1))]


def sector(n, electrons, raise_by=0):
    """EX03. Minimum absolute Sz plus raise_by, ordered with increasing creation indices."""
    def masks(count):
        return [sum(1 << i for i in group) for group in combinations(range(n), count)]
    return sorted(up+(down << n) for up in masks((electrons+1)//2+raise_by)
                  for down in masks(electrons//2-raise_by))


def transition(src, dst, remove, add=()):
    """Apply the operations in time order, keeping the fermionic sign."""
    rows, cols, values = [], [], []
    index = {b: i for i, b in enumerate(dst)}
    required = sum(1 << k for k in remove)
    forbidden = sum(1 << k for k in add) & ~required
    for col, b in enumerate(src):
        if b & required != required or b & forbidden:
            continue
        parity = 0
        for k in (*remove, *add):
            parity += (b & ((1 << k)-1)).bit_count()
            b ^= 1 << k
        rows.append(index[b])
        cols.append(col)
        values.append((-1.)**parity)
    return csr_matrix((values, (rows, cols)), shape=(len(dst), len(src)))


def hop(n, basis, i, j):
    return sum(transition(basis, basis, (j+s,), (i+s,)) for s in (0, n))


def singlet(n, src, dst, i, j):
    """EX06. P_ji = P_ij with the two spin components normalized together."""
    return (transition(src, dst, (i, j+n))+transition(src, dst, (j, i+n)))/sqrt(2)


def occupations(n, basis):
    return ((np.array(basis)[:, None] >> np.arange(2*n)) & 1).T.reshape(2, n, -1)


@lru_cache(maxsize=16)
def lattice_terms(n, electrons):
    basis = sector(n, electrons)
    edges = square(n)
    up, down = occupations(n, basis)
    density = up+down
    onsite = (up*down).sum(axis=0)
    neighbor = sum(density[i]*density[j] for i, j, _ in edges)
    kinetic = []
    for axis in range(2):
        h = sum(hop(n, basis, i, j) for i, j, a in edges if axis == a)
        kinetic.append(h+h.T)
    return (*kinetic, onsite, neighbor)


def full_integrals(h, eri, electrons):
    """EX03. All terms of the small real spatial-orbital Hamiltonian."""
    n = len(h)
    if (not 2 <= n <= 5 or h.shape != (n, n) or eri.shape != (n,)*4
            or not np.isfinite(h).all() or not np.isfinite(eri).all()
            or not np.allclose(h, h.T, atol=1e-10, rtol=0)
            or not np.allclose(eri, eri.transpose(2, 3, 0, 1), atol=1e-10, rtol=0)
            or not np.allclose(eri, eri.swapaxes(0, 1), atol=1e-10, rtol=0)):
        raise ValueError("Need finite real symmetric integrals on two to five orbitals")
    basis = sector(n, electrons)
    e = np.array([[hop(n, basis, i, j).toarray() for j in range(n)] for i in range(n)])
    f = h-np.einsum("ijjl->il", eri)/2
    weighted = np.tensordot(eri, e, axes=2)
    ham = np.tensordot(f, e, axes=2)+np.sum(e@weighted, axis=(0, 1))/2
    return csr_matrix(ham)


def dimer(h, eri, i, j):
    """EX04. Keep only the selected orbitals and two electrons."""
    direct = eri[i, j, j, i]
    v = eri[i, i, j, j]
    diag = h[i, i]+h[j, j]+v+direct
    di, dj = [2*h[k, k]+eri[k, k, k, k] for k in (i, j)]
    a, b = [sqrt(2)*(h[i, j]+eri[i, j, k, k]) for k in (i, j)]
    e, vec = np.linalg.eigh([[diag, a, b], [a, di, direct], [b, direct, dj]])
    return dict(orbitals=[i, j], v_ev=float(v), direct_exchange_ev=float(direct),
                charging_ev=float((eri[i, i, i, i]+eri[j, j, j, j])/2-v),
                singlet_lowering_ev=float(diag-e[0]), single_weight=float(vec[0, 0]**2),
                triplet_minus_singlet_ev=float(diag-2*direct-e[0]))


def permute(b, sites):
    """EX11. Image and sorting sign for a spin-preserving spatial permutation."""
    n = len(sites)
    seq = [sites[i % n]+n*(i//n) for i in range(2*n) if b & (1 << i)]
    parity = sum(x > y for x, y in combinations(seq, 2))
    return sum(1 << i for i in seq), (-1)**parity


@lru_cache(maxsize=3)
def translation_blocks(electrons):
    """EX11. Signed orbits of two commuting order-two translations on eight sites."""
    basis = sector(8, electrons)
    index = {b: i for i, b in enumerate(basis)}
    # In square() order, u -> u+2 and v -> v+2 toggle bits 2 and 0 of a site.
    permutations = [[i ^ shift for i in range(8)] for shift in (0, 1, 4, 5)]
    seen = set()
    blocks = [[] for _ in range(4)]
    for b in basis:
        if b in seen:
            continue
        images = []
        for sites in permutations:
            target, sign = permute(b, sites)
            seen.add(target)
            images.append((index[target], sign))
        for k, block in enumerate(blocks):
            col = {}
            for g, (row, sign) in enumerate(images):
                col[row] = col.get(row, 0)+sign*(-1)**(k & g).bit_count()
            norm = sqrt(sum(x*x for x in col.values()))
            if norm:
                block.append({i: v/norm for i, v in col.items()})
    if sum(map(len, blocks)) != len(basis):
        raise ValueError("Incomplete translation decomposition")
    result = []
    for block in blocks:
        rows, cols, values = zip(*((i, j, v) for j, col in enumerate(block)
                                   for i, v in col.items()), strict=True)
        result.append(csr_matrix((values, (rows, cols)), shape=(len(basis), len(block))))
    return result


def solve(ham, electrons, final, torus):
    """EX12. Resolve all translation blocks and retain the complete final spectrum."""
    if not np.isfinite(ham.data).all() or abs(ham-ham.T).max() > 1e-10:
        raise ValueError("Expected finite symmetric Hamiltonian")
    tol = 4096*np.finfo(float).eps*max(1., float(abs(ham).sum(axis=1).max()))
    parts = []
    for q in (translation_blocks(electrons) if torus else (None,)):
        block = ham if q is None else q.T@ham@q
        if q is not None and abs(ham@q-q@block).max() > tol:
            raise ValueError("Translation symmetry broken")
        e, vec = np.linalg.eigh(block.toarray())
        if not final:
            keep = np.searchsorted(e, e[0]+tol, side="right")+1
            e, vec = e[:keep], vec[:, :keep]
        parts.append((e, vec if q is None else q@vec))
    e = np.concatenate([part[0] for part in parts])
    order = np.argsort(e)
    e = e[order]
    vec = np.column_stack([part[1] for part in parts])[:, order]
    rank = int(np.count_nonzero(e-e[0] <= tol))
    residual = np.linalg.norm(ham@vec-vec*e, axis=0).max()
    gs = vec[:, :rank]
    if (residual > tol or rank == len(e) or e[rank]-e[0] <= 10*tol
            or np.linalg.norm(gs.T@gs-np.eye(rank)) > 1e-10):
        raise ValueError("Unresolved ground manifold")
    level = dict(energy=float(e[0]), dimension=ham.shape[0], multiplicity=rank,
                 gap=float(e[rank]-e[0]), residual=float(residual))
    return gs, level, (e-e[0], vec, tol)


def spectrum(pair, levels, final_rank):
    """EX12. Sum weights over each numerical multiplet before locating the first peak."""
    gaps, vec, tol = levels
    weights = np.sum((vec.T@pair)**2, axis=1)/pair.shape[1]
    total = np.sum(pair**2)/pair.shape[1]
    if abs(weights.sum()-total) > 4096*np.finfo(float).eps*max(1., total):
        raise ValueError("Missing singlet removal weight")
    start = np.r_[0, 1+np.flatnonzero(np.diff(gaps) > tol)]
    grouped = np.add.reduceat(weights, start)
    limit = 4096*np.finfo(float).eps*max(1., total)
    first = np.flatnonzero(grouped > limit)
    stable = np.array_equal(first[:1], np.flatnonzero(grouped > 16*limit)[:1])
    peak = None
    if len(first) and stable:
        peak = dict(gap=float(gaps[start[first[0]]]), weight=float(grouped[first[0]]))
    return dict(ground_weight=float(weights[:final_rank].sum()), total_weight=float(total),
                first_resolved=peak, stable_first_peak=stable)


def correlation(n, basis, state, edges):
    """EX07. Average over the fixed-Sz manifold. Include both spin flips."""
    up, down = occupations(n, basis)
    probability = np.mean(state**2, axis=1)
    z = (up-down)/2
    corr = []
    for i, j, _ in edges:
        flip = transition(basis, basis, (j, i+n), (i, j+n))
        corr.append((z[i]*z[j])@probability + np.sum(state*(flip@state))/state.shape[1])
    return dict(double_occupancy_per_site=float((up*down).mean(axis=0)@probability),
                mean_neighbor_spin_dot=float(np.mean(corr)), edge_spin_dot=np.array(corr).tolist())


def momenta(count, state, resolve_square, info):
    """EX18–19. Projection ranks in units of pi/2 on the eight-site torus."""
    basis = sector(8, count)
    index = {b: i for i, b in enumerate(basis)}

    def action(sites):
        rows, signs = zip(*(permute(b, sites) for b in basis), strict=True)
        return csr_matrix((signs, ([index[r] for r in rows], range(len(basis)))),
                          shape=(len(basis), len(basis)))

    shifts = [action([j for i, j, a in square(8) if a == axis]) for axis in range(2)]
    zero = np.zeros_like(state)
    traces = np.zeros((4, 4))
    v = state
    for i in range(4):
        for j in range(4):
            zero += v/16
            traces[i, j] = np.sum(state*v)
            v = shifts[1]@v
        v = shifts[0]@v
    ranks = np.fft.fft2(traces)/16
    whole = np.rint(ranks.real).astype(int)
    if (abs(ranks-whole).max() > 1e-8 or whole.min() < 0 or whole.sum() != state.shape[1]
            or any((i+j) % 2 for i, j in zip(*np.nonzero(whole)))):
        raise ValueError("Unresolved translation sectors")
    info["momentum_pi_over_2_and_count"] = [
        [int(i), int(j), int(whole[i, j])] for i, j in zip(*np.nonzero(whole))]
    if resolve_square and count % 2 == 0:
        # EX20–21. Only for equal x and y hopping, in the zero momentum subspace.
        rotation = action([POINTS.index((v, -u % 4)) for u, v in POINTS])
        mirror = action([POINTS.index((v, u)) for u, v in POINTS])
        result = {}
        for label, r, m in (("A1", 1, 1), ("A2", 1, -1), ("B1", -1, 1), ("B2", -1, -1)):
            w = zero
            for _ in range(3):
                w = zero+r*(rotation@w)
            rank = float(np.sum(state*(w+m*(mirror@w)))/8)
            if abs(rank-round(rank)) > 1e-8 or rank < -1e-8:
                raise ValueError("Unresolved point group sector")
            result[label] = round(rank)
        info["one_dimensional_irreps_at_zero_momentum"] = result


def spin_squared(n, count, state):
    """EX16–17. Resolve total spin even when several multiplets coincide."""
    src, dst = sector(n, count), sector(n, count, 1)
    raised = sum(transition(src, dst, (i+n,), (i,))@state for i in range(n))
    m = (count % 2)/2
    s2 = m*(m+1)+np.linalg.eigvalsh(raised.T@raised)
    allowed = np.arange(m, count/2+1)
    if np.max(np.min(abs(s2[:, None]-allowed*(allowed+1)), axis=1)) > 1e-8:
        raise ValueError("Unresolved total spin")
    return s2.tolist()


def removal(n, edges, build, torus=False, resolve_square=False):
    """EX07. Energy curvature and two distinct normalized singlet form factors."""
    states, levels = [], []
    for count in (n, n-1, n-2):
        vec, info, levels_out = solve(build(count), count, count == n-2, torus)
        if torus:
            momenta(count, vec, resolve_square, info)
        states.append(vec)
        levels.append(dict(electrons=count, spin_squared=spin_squared(n, count, vec), **info))
    half, _, final = states
    src, dst = sector(n, n), sector(n, n-2)
    weights = {}
    bonds = [singlet(n, src, dst, i, j)@half for i, j, _ in edges]
    for name, sign in (("extended_s", 1), ("dx2_y2", -1)):
        pair = sum(sign**a*p for p, (_, _, a) in zip(bonds, edges, strict=True))/sqrt(len(edges))
        weights[name] = spectrum(pair, levels_out, final.shape[1])
    if resolve_square:
        levels[-1]["summed_single_bond_ground_weight"] = float(
            sum(np.sum((final.T@p)**2) for p in bonds)/half.shape[1])
    binding = 2*levels[1]["energy"]-levels[0]["energy"]-levels[2]["energy"]
    return dict(sectors=levels, hole_binding=binding, pair_removal=weights,
                half_filled=correlation(n, src, half, edges))


def lattice(n, tx, ty, onsite, neighbor):
    """EX08. One common input energy unit, one term per undirected edge."""
    _check(onsite=onsite, neighbor=neighbor)
    if not all(type(x) in (int, float) and np.isfinite(x) and x != 0 for x in (tx, ty)):
        raise ValueError("Expected finite nonzero hopping")
    edges = square(n)

    def build(count):
        x, y, u, v = lattice_terms(n, count)
        return -tx*x-ty*y+diags(onsite*u+neighbor*v, dtype=float)

    return dict(sites=n, tx=tx, ty=ty, onsite=onsite, neighbor=neighbor,
                **removal(n, edges, build, torus=n == 8, resolve_square=n == 8 and tx == ty))


def moment_bound(a):
    """EX09. All six separated pairs, regardless of ground-state spin."""
    _positive(a=a)
    factor = constants.mu_0/(4*pi*(a*constants.angstrom)**3*constants.e)
    scale = factor*(4+2/sqrt(2)**3)
    return dict(spacing_a=a, bohr_binding_shift_ceiling_ev=16*scale*BOHR**2,
                matched_minus_bohr_binding_ceiling_ev=16*scale*(MATCHED**2-BOHR**2))


def report():
    """EX08–09. Synthetic checks and FC16 inputs with no transition labels."""
    return dict(status="conditional_finite_clusters", material_tc_k=None, wvdm_exchange_ev=None,
                unit_hopping=[lattice(4, 1., 1., u, 0.) for u in (0., 1., 2., 4., 8.)],
                fc16_ev=[lattice(n, .482, .482, 4.995, v) for n in (4, 8) for v in (0., 1.109)],
                open_square_moment_bound=moment_bound(3.82))
