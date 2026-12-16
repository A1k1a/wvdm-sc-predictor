"""LC01–03. Replace the eight La point centers around the four LCO bridges."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from scripts.cage_scf import geometry, project
from scripts.lco_bridge import A, C, LA, EV, ionic_guess


def cage(u, shells=2):
    atoms, coords, charges = geometry("lco", shells, u)
    outer = dict(zip(map(tuple, coords), charges, strict=True))
    for x, y, z in product((-1, 1), repeat=3):
        site = (x*A/2, y*A/2, round(z*(.5-LA)*C, 9))
        if outer.pop(site) != 3:
            raise ValueError("Incomplete La shell")
        atoms.append(("La", site))
    if sum(outer.values()) != -26:
        raise ValueError("Charge imbalance")
    return atoms, np.array(list(outer)), np.array(list(outer.values()))


def run(u, shells, basis):
    import pyscf
    from pyscf import gto, scf, qmmm
    atoms, coords, charges = cage(u, shells)
    orbital = dict(Cu="def2-svp", O="def2-svp", La="def2-svp")
    if basis == "sp":
        orbital["La"] = [s for s in gto.basis.load("def2-svp", "La") if s[0] <= 1]
    elif basis != "full":
        raise ValueError("Invalid La basis")
    mol = gto.M(atom=atoms, basis=orbital, ecp={"La": "def2-svp"}, charge=26,
                spin=3, verbose=4, max_memory=1350)
    if mol.nelec != (121, 118):
        raise ValueError("Unexpected electron count")
    model = qmmm.mm_charge(scf.UHF(mol).density_fit(auxbasis="def2-universal-jkfit"),
                           coords, charges, unit="Angstrom")
    core, nuclear = model.get_hcore(), model.energy_nuc()
    model.get_hcore = lambda *args: core
    model.energy_nuc = lambda *args: nuclear
    # One antiparallel Cu pair, one O and one closed-shell La.
    initial = ionic_guess(orbital, 1, 0)
    la = gto.M(atom="La 0 0 0", basis=orbital, ecp={"La": "def2-svp"}, charge=3, verbose=0)
    ion = scf.RHF(la)
    ion.init_guess = "1e"
    ion.kernel()
    if not ion.converged:
        raise RuntimeError("Atomic La guess failed")
    closed = ion.make_rdm1()/2
    m = mol.aoslice_by_atom()[0, 3]
    guess = np.array([block_diag(initial[s, m:2*m, m:2*m], *[initial[s, :m, :m]]*4,
                                 *[initial[s, 2*m:, 2*m:]]*4,
                                 *[closed]*8) for s in range(2)])
    model.conv_tol = 1e-10
    model.diis = scf.diis.EDIIS()
    model.max_cycle = 8
    model.kernel(guess)
    model.diis = scf.diis.CDIIS()
    model.max_cycle = 100
    model.kernel(model.make_rdm1())
    if not model.converged:
        raise RuntimeError("No stationary solution")
    dm = model.make_rdm1()
    fock = model.get_fock(dm=dm)
    labels = mol.ao_labels(fmt=False)
    idx = [labels.index((i, "Cu", "3d", "x2-y2")) for i in range(5)]
    data = project(model.get_ovlp(), dm[0]-dm[1], fock.mean(axis=0)*EV, idx)
    return dict(system="lco_la8", basis=basis, u_a=u, shells=shells, nao=mol.nao,
                pyscf=pyscf.__version__, charges=len(charges), nelec=list(map(int, mol.nelec)),
                energy_hartree=float(model.e_tot), spin_square=float(model.spin_square()[0]),
                gradient_norm=float(np.linalg.norm(model.get_grad(model.mo_coeff, model.mo_occ, fock))),
                **data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("u", type=float)
    parser.add_argument("output", type=Path)
    parser.add_argument("--basis", choices=["sp", "full"], default="sp")
    parser.add_argument("--shells", type=int, default=2)
    args = parser.parse_args()
    result = run(args.u, args.shells, args.basis)
    with args.output.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
