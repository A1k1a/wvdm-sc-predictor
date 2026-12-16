"""YC01–03. Embedded Cu5O4Y4Ba4 and a frozen five-orbital Hamiltonian."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from scripts.cage_scf import geometry, dimensions, project
from scripts.lco_bridge import EV, ionic_guess


def cage(u, shells=2):
    atoms, coords, charges = geometry("ybco", shells, u)
    outer = dict(zip(map(tuple, coords), charges, strict=True))
    a, b, c, _ = dimensions("ybco")
    for name, z, q in (("Y", .5, 3), ("Ba", .184, 2)):
        for x, y in product((-1, 1), repeat=2):
            site = (x*a/2, y*b/2, round((z-.355)*c, 9))
            if outer.pop(site) != q:
                raise ValueError("Missing "+name+" center")
            atoms.append((name, site))
    if sum(outer.values()) != -22:
        raise ValueError("Charge imbalance")
    return atoms, np.array(list(outer)), np.array(list(outer.values()))


def partition(s, dm, anchors, ncore):
    """Reconstruct FC03 without changing the earlier archive driver."""
    d, v = np.linalg.eigh(s)
    if min(d) <= 0:
        raise ValueError("Nonpositive overlap")
    root, inv = (v*np.sqrt(d))@v.T, (v/np.sqrt(d))@v.T
    _, vec = np.linalg.eigh(root@(dm[0]-dm[1])@root)
    spin = vec[:, [0, -4, -3, -2, -1]]
    projected = spin@spin[anchors].T
    gram, basis = np.linalg.eigh(projected.T@projected)
    if min(gram) <= 0:
        raise ValueError("Missing anchor")
    active = projected@(basis/np.sqrt(gram))@basis.T
    rest = (np.eye(len(s))-active@active.T)@root
    occ, vectors = np.linalg.eigh(rest@(dm[0]+dm[1])@rest.T)
    if not (0 < ncore < len(s)-5 and occ[-ncore] > max(0., occ[-ncore-1])):
        raise ValueError("Unresolved core")
    return inv@active, inv@vectors[:, -ncore:], occ[[-ncore, -ncore-1]]


def integrals(model, dm, anchors, fock, data):
    from pyscf import lib
    s = model.get_ovlp()
    active, frozen, boundary = partition(s, dm, anchors, 117)
    np.testing.assert_allclose(active.T@fock@active, data["fock_ev"], rtol=0., atol=1e-9)
    combined = np.column_stack((active, frozen))
    error = float(np.linalg.norm(combined.T@s@combined-np.eye(combined.shape[1])))
    j, k = model.with_df.get_jk(2*frozen@frozen.T)
    one = active.T@(model.get_hcore()+j-k/2)@active
    two = np.zeros((25, 25))
    count = 0
    for block in model.with_df.loop(blksize=32):
        projected = (active.T@lib.unpack_tril(block)@active).reshape(len(block), 25)
        two += projected.T@projected
        count += len(block)
    if count != model.with_df.get_naoaux():
        raise ValueError("Incomplete density fitting")
    return dict(frozen_count=117, core_edges=boundary.tolist(), orthogonality_residual=error,
                naux=count, one_ev=(one*EV).tolist(), eri_ev=(two.reshape((5,)*4)*EV).tolist())


def run(u, shells, restart_after=None):
    import pyscf
    from pyscf import gto, scf, qmmm
    atoms, coords, charges = cage(u, shells)
    orbital = dict(Cu="def2-svp", O="def2-svp")
    ecp = {"Y": "def2-svp", "Ba": "def2-svp"}
    for name in ecp:
        orbital[name] = [s for s in gto.basis.load("def2-svp", name) if s[0] <= 1]
    mol = gto.M(atom=atoms, basis=orbital, ecp=ecp, charge=22, spin=3, verbose=4, max_memory=1350)
    if mol.nelec != (121, 118):
        raise ValueError("Unexpected electron count")
    model = qmmm.mm_charge(scf.UHF(mol).density_fit(auxbasis="def2-universal-jkfit"),
                           coords, charges, unit="Angstrom")
    core, nuclear = model.get_hcore(), model.energy_nuc()
    model.get_hcore = lambda *args: core
    model.energy_nuc = lambda *args: nuclear
    initial = ionic_guess(orbital, 1, 0)
    closed = []
    for name, q in (("Y", 3), ("Ba", 2)):
        atom = gto.M(atom=name+" 0 0 0", basis=orbital, ecp={name: ecp[name]}, charge=q, verbose=0)
        ion = scf.RHF(atom)
        ion.init_guess = "1e"
        ion.kernel()
        if not ion.converged:
            raise RuntimeError("Atomic guess failed")
        closed.extend([ion.make_rdm1()/2]*4)
    m = mol.aoslice_by_atom()[0, 3]
    guess = np.array([block_diag(initial[s, m:2*m, m:2*m], *[initial[s, :m, :m]]*4,
                                 *[initial[s, 2*m:, 2*m:]]*4, *closed) for s in range(2)])
    model.conv_tol = 1e-10
    model.diis = scf.diis.EDIIS()
    model.max_cycle = 8
    model.kernel(guess)
    model.diis = scf.diis.CDIIS()
    if restart_after is not None and not 0 < restart_after < 100:
        raise ValueError("Need a restart within the CDIIS cycle limit")
    model.max_cycle = restart_after or 100
    model.kernel(model.make_rdm1())
    if restart_after and not model.converged:
        # YC05. Restart from the same density with a longer residual history.
        model.diis = scf.diis.CDIIS()
        model.diis.space = 24
        model.max_cycle = 64
        model.kernel(model.make_rdm1())
    if not model.converged:
        raise RuntimeError("No stationary solution")
    dm = model.make_rdm1()
    fock = model.get_fock(dm=dm)
    labels = mol.ao_labels(fmt=False)
    idx = [labels.index((i, "Cu", "3d", "x2-y2")) for i in range(5)]
    average = fock.mean(axis=0)*EV
    data = project(model.get_ovlp(), dm[0]-dm[1], average, idx)
    return dict(system="ybco_y4ba4", basis="sp", u_a=u, shells=shells, nao=mol.nao,
                pyscf=pyscf.__version__, charges=len(charges), nelec=list(map(int, mol.nelec)),
                energy_hartree=float(model.e_tot), spin_square=float(model.spin_square()[0]),
                gradient_norm=float(np.linalg.norm(model.get_grad(model.mo_coeff, model.mo_occ, fock))),
                active=integrals(model, dm, idx, average, data), **data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("u", type=float)
    parser.add_argument("output", type=Path)
    parser.add_argument("--shells", type=int, default=2)
    parser.add_argument("--restart-after", type=int)
    args = parser.parse_args()
    result = run(args.u, args.shells, args.restart_after)
    with args.output.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
