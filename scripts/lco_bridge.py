"""Embedded tetragonal La2CuO4 bridge. Optional PySCF for integral generation."""
import argparse
from collections import defaultdict
import json
import math

import numpy as np
from scipy.constants import physical_constants
from scipy.linalg import block_diag

EV = physical_constants["Hartree energy in eV"][0]
A, C, LA, AP = 3.82, 13.22, .361, .186


def geometry(u, shells, region):
    """Neutral Cu-centered cells. Each of four planar O sites carries half weight."""
    if isinstance(shells, bool) or not isinstance(shells, int) or shells < 1 or not math.isfinite(u):
        raise ValueError("Need at least one shell and a finite displacement")
    charges = defaultdict(int)
    atoms = []
    # Integer half-lattice x,y and thousandths of c for exact site matching.
    for layer in range(-shells, shells+1):
        for x in range(-2*shells, 2*shells+3):
            for y in range(-2*shells, 2*shells+1):
                if (x-layer) % 2 or (y-layer) % 2:
                    continue
                z = layer*500
                charges[x,y,z] += 2
                for s in (-1, 1):
                    charges[x+s,y,z] -= 1
                    charges[x,y+s,z] -= 1
                    charges[x,y,z+s*round(1000*AP)] -= 2
                    charges[x,y,z+s*round(1000*LA)] += 3

    def xyz(site):
        x, y, z = site
        return [(x-1)*A/2, y*A/2, z*C/1000]

    sites = [(0,0,0), (2,0,0), (1,0,0), (-1,0,0), (3,0,0)]
    for x in (0, 2):
        for s in (-1, 1):
            sites.extend([(x,s,0), (x,0,s*round(1000*AP))])
    if region in ("bridge", "lanthanum"):
        sites = sites[:3]
    elif region == "plane":
        sites = [site for site in sites if site[2] == 0]
    elif region != "full":
        raise ValueError("Unknown quantum region")
    for site in sites:
        q = charges.pop(site)
        if q != (2 if len(atoms) < 2 else -2):
            raise ValueError("Incomplete embedding around cluster")
        coord = xyz(site)
        if site == (1,0,0):
            coord[2] = u
        atoms.append(("Cu" if q > 0 else "O", coord))
    if region == "lanthanum":
        for sy in (-1, 1):
            for sz in (-1, 1):
                site = (1, sy, sz*(500-round(1000*LA)))
                if charges.pop(site) != 3:
                    raise ValueError("Missing nearest La")
                atoms.append(("La", xyz(site)))
    return atoms, np.array(list(map(xyz, charges))), np.array(list(charges.values()))


def ionic_guess(basis, count, nla):
    from pyscf import gto, scf
    blocks = []
    for symbol, charge in (("Cu", 1), ("O", -2)):
        atom = gto.M(atom=symbol+" 0 0 0", basis=basis, charge=charge, verbose=0)
        f = scf.RHF(atom)
        f.kernel()
        if not f.converged:
            raise RuntimeError("Atomic guess failed")
        dm = np.array([f.make_rdm1()/2]*2)
        if symbol == "Cu":
            # Remove one beta electron from the occupied projection of Cu 3d.
            s = f.get_ovlp()
            i = atom.ao_labels(fmt=False).index((0, "Cu", "3d", "x2-y2"))
            hole = dm[1]@s[:, i]
            dm[1] -= np.outer(hole, hole)/(hole@s@hole)
        blocks.append(dm)
    extra = []
    if nla:
        la = gto.M(atom="La 0 0 0", basis=basis, ecp="def2-svp", charge=3, verbose=0)
        ion = scf.RHF(la).run()
        if not ion.converged:
            raise RuntimeError("La guess failed")
        extra = [ion.make_rdm1()/2]*nla
    return np.array([block_diag(blocks[0][s], blocks[0][1-s],
                                *([blocks[1][s]]*count+extra)) for s in range(2)])


def run(u, shells, basis, tol, region, field=0.0, gradient_tol=None):
    import pyscf
    from pyscf import gto, scf, qmmm
    atoms, coords, charges = geometry(u, shells, region)
    count = sum(symbol == "O" for symbol, _ in atoms)
    nla = len(atoms)-2-count
    orbital_basis = ({"Cu": "def2-svp", "O": "def2-tzvp", "La": "def2-svp"}
                     if basis == "oxygen-tzvp" else basis)
    mol = gto.M(atom=atoms, basis=orbital_basis, ecp={"La": "def2-svp"} if nla else {},
                charge=4-2*count+3*nla, spin=0, verbose=4, max_memory=1800)
    mf = qmmm.mm_charge(scf.UHF(mol).density_fit(auxbasis="def2-universal-jkfit"),
                        coords, charges, unit="Angstrom")
    if not math.isfinite(field) or not math.isfinite(tol) or tol <= 0:
        raise ValueError("Need finite field and positive SCF tolerance")
    bohr_a = physical_constants["Bohr radius"][0]*1e10
    z = mol.intor_symmetric("int1e_r", comp=3)[2]*bohr_a
    # Include the static external field on electrons, nuclei and embedding.
    # Cache geometry-only integrals for the two SCF stages.
    core = mf.get_hcore()+field*z/EV
    nuclear = mf.energy_nuc()-field*(mol.atom_charges()@mol.atom_coords(unit="Angstrom")[:, 2]
                                    +charges@coords[:, 2])/EV
    mf.get_hcore = lambda *args: core
    mf.energy_nuc = lambda *args: nuclear
    mf.conv_tol = tol
    guess = ionic_guess(orbital_basis, count, nla)
    mf.diis = scf.diis.EDIIS()
    mf.max_cycle = 10
    mf.kernel(guess)
    guess = mf.make_rdm1()
    mf.diis = scf.diis.CDIIS()
    mf.max_cycle = 100
    mf.kernel(guess)
    if not mf.converged:
        raise RuntimeError("Cluster SCF failed")
    if gradient_tol is not None:
        from pyscf import lib
        if not math.isfinite(gradient_tol) or gradient_tol <= 0:
            raise ValueError("Need a positive orbital gradient tolerance")

        class NormalizedDIIS(scf.diis.CDIIS):
            scale = None

            def update(self, overlap, density, fock, *args, **kwargs):
                error = scf.diis.get_err_vec(overlap, density, fock)
                if self.scale is None:
                    self.scale = np.linalg.norm(error) or 1.
                return lib.diis.DIIS.update(self, fock, xerr=error/self.scale)

        # A single common normalization preserves DIIS weights in exact arithmetic.
        # Stop on the physical occupied–virtual gradient as roundoff limits ΔE.
        mf.diis = NormalizedDIIS()
        mf.conv_check = False
        mf.check_convergence = lambda env: np.linalg.norm(
            mf.get_grad(env["mo_coeff"], env["mo_occ"], env["fock"])) < gradient_tol
        mf.kernel(mf.make_rdm1())
        if not mf.converged:
            raise RuntimeError("Orbital gradient refinement failed")
    s = mf.get_ovlp()
    d, v = np.linalg.eigh(s)
    root = (v*np.sqrt(d))@v.T
    inv = (v/np.sqrt(d))@v.T
    dm = mf.make_rdm1()
    fock = mf.get_fock(dm=dm)
    labels = mol.ao_labels(fmt=False)
    cu = [[i for i, (atom, _, _, m) in enumerate(labels)
           if atom == site and m == "x2-y2"] for site in (0, 1)]
    bridge = [i for i, (atom, _, l, m) in enumerate(labels)
              if atom == 2 and l.endswith("p") and m == "x"]
    return_data = project(root@(dm[0]-dm[1])@root, inv@fock@inv*EV, cu, bridge,
                          inv@z@inv)
    refinement = {} if gradient_tol is None else dict(gradient_tol=gradient_tol,
                gradient_norm=float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ, fock))))
    return dict(**refinement, field_v_a=field, region=region, pyscf=pyscf.__version__,
                basis=basis, shells=shells, charges=len(charges),
                tol=tol, u_a=u, nao=mol.nao, cycles=mf.cycles, energy_hartree=float(mf.e_tot),
                spin_square=float(mf.spin_square()[0]), **return_data)


def project(spin, fock, cu, bridge, z):
    """Natural spin orbitals in a symmetric Lowdin basis. H_LR = -t."""
    vals, vecs = np.linalg.eigh(spin)
    local = vecs[:, [-1, 0]]
    if vals[-1] <= vals[-2] or vals[0] >= vals[1] or vals[0] >= 0 or vals[-1] <= 0:
        raise ValueError("Unresolved magnetic orbitals")
    for j, idx in enumerate(cu):
        anchor = local[idx[0], j]
        if anchor == 0:
            raise ValueError("No Cu phase anchor")
        local[:, j] *= np.sign(anchor)
    h = local.T@fock@local
    return dict(z_lr_a=float(local[:, 0]@z@local[:, 1]), spin_extremes=vals[[-1, -2, 0, 1]].tolist(),
                cu_dx2_y2_weight=[float(np.sum(local[idx, j]**2)) for j, idx in enumerate(cu)],
                bridge_px_weight=np.sum(local[bridge]**2, axis=0).tolist(),
                projected_fock_ev=h.tolist(), hopping_ev=float(-np.mean(h[:, 0, 1])))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("u", type=float)
    p.add_argument("output")
    p.add_argument("--shells", type=int, required=True)
    p.add_argument("--basis", required=True)
    p.add_argument("--tol", type=float, required=True)
    p.add_argument("--region", choices=["bridge","plane","full","lanthanum"], required=True)
    p.add_argument("--field", type=float, default=0.0, help="Uniform +z field in V/Å")
    p.add_argument("--gradient-tol", type=float)
    args = p.parse_args()
    result = run(args.u, args.shells, args.basis, args.tol, args.region, args.field, args.gradient_tol)
    with open(args.output, "x") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
