"""FC17–18, FC25. Full and weighted electronic direct RPA in a finite embedded cluster."""
import numpy as np
from scipy.linalg import solve

from scripts.lco_bridge import EV


def screened(d, blocks, transfer):
    """Orthogonal auxiliary basis. One transition per column. Atomic units."""
    if (not np.isfinite(transfer) or transfer < 0 or d.ndim != 2
            or not np.isfinite(d).all() or not np.linalg.norm(d)):
        raise ValueError("Need finite densities and nonnegative imaginary energy")
    dielectric = np.eye(len(d))
    for matrix, gaps in blocks:
        if (gaps.ndim != 1 or not len(gaps) or matrix.shape != (len(d), len(gaps))
                or min(gaps) <= 0 or not np.isfinite(gaps).all() or not np.isfinite(matrix).all()):
            raise ValueError("Unresolved transitions")
        weighted = matrix*(np.sqrt(2*gaps)/np.hypot(gaps, transfer))
        dielectric += weighted@weighted.T
    x = solve(dielectric, d, assume_a="pos")
    return d.T@x, float(np.linalg.norm(dielectric@x-d)/np.linalg.norm(d))


def evaluate(model, ao, hopping_ev):
    from pyscf import lib
    spins = []
    weights = []
    overlap = model.get_ovlp()
    for coeff, occ, eps in zip(model.mo_coeff, model.mo_occ, model.mo_energy, strict=True):
        occupied, empty = occ == 1, occ == 0
        if not (occupied | empty).all():
            raise ValueError("Require integer occupations")
        gaps = (eps[empty][None, :]-eps[occupied][:, None]).ravel()
        p = np.sum((coeff.T@overlap@ao)**2, axis=1)
        if not np.isfinite(p).all() or min(p) < 0 or max(p) > 1:
            raise ValueError("Invalid target orbital weights")
        weights.append((1-p[occupied, None]*p[None, empty]).ravel())
        spins.append((coeff[:, occupied], coeff[:, empty], gaps))
    naux = model.with_df.get_naoaux()
    blocks = [(np.empty((naux, len(gaps))), gaps) for _, _, gaps in spins]
    d = np.empty((naux, ao.shape[1]))
    start = 0
    for pack in model.with_df.loop(blksize=32):
        end = start+len(pack)
        integrals = lib.unpack_tril(pack)
        d[start:end] = np.einsum("pi,Lpi->Li", ao, integrals@ao)
        for (occupied, empty, _), (matrix, _) in zip(spins, blocks, strict=True):
            matrix[start:end] = ((occupied.T@integrals)@empty).reshape(len(pack), -1)
        start = end
    if start != naux:
        raise ValueError("Incomplete auxiliary integrals")
    runs = []
    for z in (0., float(np.mean(np.abs(hopping_ev)))):
        interaction, residual = screened(d, blocks, z/EV)
        runs.append(dict(transfer_ev=z, matrix_ev=(interaction*EV).tolist(), residual=residual))
    # FC25. Suppress internal particle-hole transitions in the same five orbitals.
    for (block, _), weight in zip(blocks, weights, strict=True):
        block *= np.sqrt(weight)
    for row in runs:
        interaction, residual = screened(d, blocks, row["transfer_ev"]/EV)
        row.update(weighted_ev=(interaction*EV).tolist(), weighted_residual=residual)
    return dict(bare_ev=(d.T@d*EV).tolist(), naux=naux, runs=runs,
                min_gaps_ev=[float(min(g)*EV) for _, g in blocks],
                scope="Full and five-orbital weighted RPA in the finite cluster.",
                remaining_weight_range=[[float(min(w)), float(max(w))] for w in weights])
