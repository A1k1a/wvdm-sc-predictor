"""YR01. Recover the Y/Ba zero-displacement orbitals and project the environment."""
import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, null_space

from scripts.lco_bridge import ionic_guess
from scripts.ybco_cage import cage, partition


def reference(checkpoint):
    from pyscf import gto, scf, qmmm
    atoms, coords, charges = cage(0.)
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
    model.conv_tol = 1e-10
    if checkpoint is not None:
        saved, state = scf.chkfile.load_scf(str(checkpoint))
        np.testing.assert_allclose(saved.atom_coords(), mol.atom_coords(), rtol=0., atol=1e-12)
        if saved.nelec != mol.nelec or saved.ao_labels() != mol.ao_labels():
            raise ValueError("Incompatible Y/Ba checkpoint")
        guess = model.make_rdm1(state["mo_coeff"], state["mo_occ"])
    else:
        guess = initial_density(model, orbital, ecp)
        model.diis = scf.diis.EDIIS()
        model.max_cycle = 8
        model.kernel(guess)
        model.diis = scf.diis.CDIIS()
        model.max_cycle = 49
        model.kernel(model.make_rdm1())
        guess = model.make_rdm1()
    model.diis = scf.diis.CDIIS()
    model.diis.space = 24
    model.max_cycle = 64
    model.kernel(guess)
    if not model.converged:
        raise RuntimeError("No converged environment reference")
    return model


def initial_density(model, orbital, ecp):
    from pyscf import gto, scf
    mol = model.mol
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
    return guess


def space(overlap, dm, anchors, fock):
    active, core, _ = partition(overlap, dm, anchors, 117)
    sqrt = np.linalg.cholesky(overlap).T
    empty = np.linalg.solve(sqrt, null_space((sqrt@np.column_stack((active, core))).T))
    occupied_energies, u = np.linalg.eigh(core.T@fock@core)
    empty_energies, v = np.linalg.eigh(empty.T@fock@empty)
    gaps = (empty_energies[None, :]-occupied_energies[:, None]).ravel()
    if gaps.size != 117*197 or not np.isfinite(gaps).all() or min(gaps) <= 0:
        raise ValueError("Unresolved environment gap")
    return active, core@u, empty@v, gaps


def project(model, folder):
    from pyscf import lib
    dm = model.make_rdm1()
    overlap = model.get_ovlp()
    fspin = model.get_fock(dm=dm)
    grad = np.linalg.norm(model.get_grad(model.mo_coeff, model.mo_occ, fspin))
    labels = model.mol.ao_labels(fmt=False)
    anchors = [labels.index((i, "Cu", "3d", "x2-y2")) for i in range(5)]
    f = fspin.mean(axis=0)
    active, core, empty, gaps = space(overlap, dm, anchors, f)
    all_orbitals = np.column_stack((active, core, empty))
    error = np.linalg.norm(all_orbitals.T@overlap@all_orbitals-np.eye(len(overlap)))
    spin = np.diag(active.T@overlap@(dm[0]-dm[1])@overlap@active)
    if not (grad < 1e-5 and error < 1e-9 and spin[0] < 0 < min(spin[1:])):
        raise ValueError("Invalid spin branch, gradient or orthogonality")
    naux = model.with_df.get_naoaux()
    pair = np.empty((naux, 25))
    b = np.empty((naux, len(gaps)))
    pos = 0
    for block in model.with_df.loop(blksize=32):
        integrals = lib.unpack_tril(block)
        rows = slice(pos, pos+len(block))
        pair[rows] = (active.T@integrals@active).reshape(len(block), -1)
        b[rows] = (core.T@integrals@empty).reshape(len(block), -1)
        pos += len(block)
    if pos != naux:
        raise ValueError("Incomplete density fitting")
    np.save(folder/"transitions.npy", b)
    np.savez(folder/"reference.npz", pair=pair, gaps=gaps, gradient=grad, spin=spin,
             orthogonality=error, energy=model.e_tot, fock=active.T@f@active,
             mixing=[np.linalg.norm(a.T@f@b) for a, b in (
                 (active, core), (active, empty), (core, empty))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--checkpoint", type=Path)
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    project(reference(args.checkpoint), args.folder)
