"""FC01–05, FC17, FC25. Signed vertical four-oxygen displacement in two embedded Cu5O4 clusters."""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from scripts.fixtures import YBCO, fixture
from scripts.lco_bridge import A, C, EV, AP, LA, ionic_guess

DIRECTIONS = ((1, 0), (0, 1), (-1, 0), (0, -1))
MODE = np.array([.5, -.5, .5, -.5])


def cell(system):
    """Neutral units. Share each boundary charge over its adjacent cells."""
    if system == "lco":
        yield (0., 0., 0.), 2.
        for i in (-1, 1):
            yield (i*A/2, 0., 0.), -1.
            yield (0., i*A/2, 0.), -1.
            yield (0., 0., i*AP*C), -2.
            yield (0., 0., i*LA*C), 3.
        return
    a, b, c, _ = dimensions(system)
    for row in fixture(YBCO).read_text().splitlines():
        p = row.split()
        if not p or p[0] not in ("Cu", "Y", "Ba", "O"):
            continue
        q = dict(Y=3, Ba=2, O=-2, Cu=3 if p[1] == "Cu3" else 2)[p[0]]
        x, y, z = map(float, p[3:6])
        images = list(itertools.product(
            (-.5, .5) if x == .5 else (x,), (-.5, .5) if y == .5 else (y,),
            (0., 1.) if z == 0 else (z,)))
        for i, j, k in images:
            yield (i*a, j*b, (k-.355)*c), q/len(images)


def dimensions(system):
    if system == "lco":
        return A, A, C, 0.
    if system != "ybco":
        raise ValueError("Unknown reference structure")
    lines = fixture(YBCO).read_text().splitlines()
    a, b, c = [float(s.split()[1]) for s in lines if s.startswith("_cell_length_")]
    return a, b, c, (.378-.355)*c


def geometry(system, shells, u):
    if type(shells) is not int or shells < 2 or not np.isfinite(u):
        raise ValueError("Need at least two shells and finite displacement")
    a, b, c, h = dimensions(system)
    points = defaultdict(float)
    unit = list(cell(system))
    for x, y, z in itertools.product(range(-shells, shells+1), repeat=3):
        offset = (z % 2)/2 if system == "lco" else 0.
        shifts = (0.,) if offset == 0 else (-offset, offset)
        for dx, dy in itertools.product(shifts, repeat=2):
            for (i, j, k), charge in unit:
                site = (round((x+dx)*a+i, 9), round((y+dy)*b+j, 9),
                        round(z*c/(2 if system == "lco" else 1)+k, 9))
                points[site] += charge/len(shifts)**2
    atoms = []
    for i, j in ((0, 0), *DIRECTIONS):
        site = (i*a, j*b, 0.)
        if points.pop(site) != 2:
            raise ValueError("Incomplete Cu environment")
        atoms.append(("Cu", site))
    for (i, j), weight in zip(DIRECTIONS, MODE, strict=True):
        site = (i*a/2, j*b/2, round(h, 9))
        if points.pop(site) != -2:
            raise ValueError("Incomplete O environment")
        atoms.append(("O", (site[0], site[1], h+weight*u)))
    if sum(points.values()) != -2:
        raise ValueError("Nonneutral embedding")
    return atoms, np.array(list(points)), np.array(list(points.values()))


def project(overlap, spin, fock_ev, anchors, model=None):
    """FC03. Unique polar factor of the five projected Cu anchors."""
    if (len(anchors) != 5 or len(set(anchors)) != 5 or min(anchors) < 0
            or max(anchors) >= len(overlap) or len(overlap) < 6):
        raise ValueError("Need five distinct Cu anchors and a complementary space")
    s, v = np.linalg.eigh(overlap)
    if min(s) <= 0:
        raise ValueError("Nonpositive AO overlap")
    sq = (v*np.sqrt(s))@v.T
    inv = (v/np.sqrt(s))@v.T
    vals, vec = np.linalg.eigh(sq@spin@sq)
    if not (vals[0] < min(0., vals[1]) and vals[-4] > max(0., vals[-5])):
        raise ValueError("Unresolved spin subspace")
    w = vec[:, [0, -4, -3, -2, -1]]
    proj = w@w[anchors, :].T
    d, v = np.linalg.eigh(proj.T@proj)
    if min(d) <= 0:
        raise ValueError("Singular phase anchors")
    local = proj@(v/np.sqrt(d))@v.T
    ao = inv@local
    h = ao.T@fock_ev@ao
    result = dict(hopping_ev=(-h[0, 1:]).tolist(), fock_ev=h.tolist(),
                spin_edges=vals[[0, 1, -5, -4, -1]].tolist(), anchor_min=float(min(d)),
                local_spin=np.diag(ao.T@overlap@spin@overlap@ao).tolist())
    if model is not None:
        from scripts.cage_screening import evaluate
        result["screening"] = evaluate(model, ao, result["hopping_ev"])
    return result


def refine(model):
    """FC26. Repeat the normalized CDIIS procedure of scripts.lco_bridge."""
    from pyscf import lib, scf

    class NormalizedDIIS(scf.diis.CDIIS):
        scale = None

        def update(self, overlap, density, fock, *args, **kwargs):
            error = scf.diis.get_err_vec(overlap, density, fock)
            if self.scale is None:
                self.scale = np.linalg.norm(error) or 1.
            return lib.diis.DIIS.update(self, fock, xerr=error/self.scale)

    if np.linalg.norm(model.get_grad(model.mo_coeff, model.mo_occ)) < 1e-10:
        return
    model.diis = NormalizedDIIS()
    model.conv_check = False
    model.check_convergence = lambda env: np.linalg.norm(
        model.get_grad(env["mo_coeff"], env["mo_occ"], env["fock"])) < 1e-10
    model.kernel(model.make_rdm1())
    if not model.converged:
        raise RuntimeError("Gradient refinement failed")


def run(system, shells, u, basis, screen=False, tight=False):
    import pyscf
    from pyscf import gto, scf, qmmm
    atoms, coords, charges = geometry(system, shells, u)
    orbital = {"Cu": "def2-svp", "O": "def2-tzvp"} if basis == "oxygen-tzvp" else basis
    mol = gto.M(atom=atoms, basis=orbital, charge=2, spin=3, verbose=4, max_memory=1400)
    model = qmmm.mm_charge(scf.UHF(mol).density_fit(auxbasis="def2-universal-jkfit"),
                           coords, charges, unit="Angstrom")
    core, nuclear = model.get_hcore(), model.energy_nuc()
    model.get_hcore = lambda *args: core
    model.energy_nuc = lambda *args: nuclear
    initial = ionic_guess(orbital, 1, 0)
    m = mol.aoslice_by_atom()[0, 3]
    guess = np.array([block_diag(initial[s, m:2*m, m:2*m], *[initial[s, :m, :m]]*4,
                                 *[initial[s, 2*m:, 2*m:]]*4) for s in range(2)])
    model.conv_tol = 1e-10
    model.diis = scf.diis.EDIIS()
    model.max_cycle = 8
    model.kernel(guess)
    model.diis = scf.diis.CDIIS()
    model.max_cycle = 100
    model.kernel(model.make_rdm1())
    if not model.converged:
        raise RuntimeError("No stationary solution")
    if tight:
        refine(model)
    dm = model.make_rdm1()
    fock = model.get_fock(dm=dm)
    labels = mol.ao_labels(fmt=False)
    idx = [labels.index((i, "Cu", "3d", "x2-y2")) for i in range(5)]
    data = project(model.get_ovlp(), dm[0]-dm[1], fock.mean(axis=0)*EV, idx, model if screen else None)
    if tight:
        data["gradient_tol"] = 1e-10
    return dict(system=system, shells=shells, basis=basis, u_a=u, pyscf=pyscf.__version__,
                nao=mol.nao, charges=len(charges), energy_hartree=float(model.e_tot),
                gradient_norm=float(np.linalg.norm(model.get_grad(model.mo_coeff, model.mo_occ, fock))),
                spin_square=float(model.spin_square()[0]), **data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("system", choices=["lco", "ybco"])
    parser.add_argument("u", type=float)
    parser.add_argument("output", type=Path)
    parser.add_argument("--shells", type=int, default=2)
    parser.add_argument("--basis", choices=["def2-svp", "oxygen-tzvp"], default="def2-svp")
    parser.add_argument("--screen", action="store_true")
    parser.add_argument("--tight", action="store_true")
    args = parser.parse_args()
    result = run(args.system, args.shells, args.u, args.basis, args.screen, args.tight)
    with args.output.open("x") as f:
        json.dump(result, f, allow_nan=False, indent=2)
