"""Conditional FCC Bloch controls. Lengths in angstrom, energies in eV."""
from itertools import combinations_with_replacement, product
from math import factorial, pi
import numpy as np
from scipy import constants as c
from .microscopic import HBARC, REST_EV, kinetic_ev, single_electron

COULOMB = c.e/(4*pi*c.epsilon_0*c.angstrom)
BOHR = HBARC**2/(REST_EV*COULOMB)
R = single_electron()["radius_m"]/c.angstrom


def form_factor(q, shell):
    # Hypothetical isotropic thin charge shell. The loop path need not carry charge.
    return np.sinc(np.asarray(q)*R/pi) if shell else np.ones_like(q, dtype=float)


class FCC:
    """Four primitive momentum sectors folded into one conventional cubic cell."""

    def __init__(self, a, cutoff, stars, shell=False):
        if not np.isfinite(a) or a <= 0 or type(cutoff) is not int or cutoff < 3:
            raise ValueError("Need a positive lattice constant and integer cutoff >= 3")
        if stars not in (0, 1, 2):
            raise ValueError("Use zero, one or two Fourier stars")
        self.g = 2*pi/a
        self.cutoff = cutoff
        density = 4/a**3
        kf = (3*pi*pi*density)**(1/3)
        screening2 = 4*kf/(pi*BOHR)
        self.v = {}
        for d in (3, 4)[:stars]:
            q = self.g*np.sqrt(d)
            self.v[d] = float(-4*pi*COULOMB*density*form_factor(q, shell)/(q*q+screening2))
        indices = np.array(list(product(range(-cutoff-1, cutoff+2), repeat=3)))
        labels = (indices[:, 0]-indices[:, 2])%2 + 2*((indices[:, 1]-indices[:, 2])%2)
        self.blocks = [indices[labels == i] for i in range(4)]

    def levels(self, k, sector=0, *, freeze_gamma=False):
        # k in conventional reciprocal units, within [-1,1]^3.
        k = np.asarray(k, dtype=float)
        if k.shape != (3,) or not np.all(np.abs(k) <= 1):
            raise ValueError("Expected a three-component reduced momentum in [-1,1]")
        g = self.blocks[sector]
        center = 0 if freeze_gamma else k
        g = g[np.sum((g+center)**2, axis=1) <= self.cutoff**2 + 1e-12]
        h = np.diag(kinetic_ev(self.g*np.linalg.norm(g+k, axis=1)))
        if self.v:
            d = np.sum((g[:, None]-g[None, :])**2, axis=2)
            for key, value in self.v.items():
                h[d == key] = value
        return np.linalg.eigvalsh(h)

    def edges(self):
        bottom = self.levels([0]*3)[0]
        edge = self.levels([.5]*3)
        mass = []
        for step in (.02, .01, .005):
            delta = self.levels([step, 0, 0], freeze_gamma=True)[0]-bottom
            mass.append(dict(step=step, mass_me=float((HBARC*self.g*step)**2/(2*REST_EV*delta))))
        return dict(gamma_ev=float(bottom), gamma_curvature=mass,
                    L_split_ev=float(edge[1]-edge[0]), L_lower_ev=float(edge[0]))

    def face_minimum(self, divisions):
        """Sample the full (111) hexagon, x+y+z=3/2 with 0<=x,y,z<=1."""
        if type(divisions) is not int or divisions < 2 or divisions%2:
            raise ValueError("Use positive even divisions")
        points = [(i, j, 3*divisions//2-i-j)
                  for i in range(divisions+1) for j in range(divisions+1)
                  if 0 <= 3*divisions//2-i-j <= divisions]
        # Permutations leave the spectrum unchanged.
        unique = sorted(set(tuple(sorted(p)) for p in points))
        value, point = min((self.levels(np.array(p)/divisions)[0], p) for p in unique)
        return dict(divisions=divisions, samples=len(points), min_ev=float(value),
                    reduced_k=(np.array(point)/divisions).tolist())

    def filling(self, mesh):
        """Midpoint grid, cubic symmetry weights, two spins and four electrons/cell."""
        if type(mesh) is not int or mesh < 2 or mesh%2:
            raise ValueError("Use an even grid")
        levels, weights = [], []
        for ijk in combinations_with_replacement(range(mesh//2), 3):
            w = 8*factorial(3)
            for i in set(ijk):
                w //= factorial(ijk.count(i))
            k = (np.array(ijk)+.5)/mesh
            vals = np.concatenate([self.levels(k, s) for s in range(4)])
            levels.extend(vals)
            weights.extend([w]*len(vals))
        order = np.argsort(levels)
        cumulative = np.cumsum(np.array(weights)[order])
        pair_count = 2*mesh**3
        lo, hi = np.array(levels)[order[np.searchsorted(cumulative, [pair_count, pair_count+1])]]
        return dict(mesh=mesh, occupied_ev=float(lo), empty_ev=float(hi),
                    depth_mid_ev=float((lo+hi)/2-self.levels([0]*3)[0]))


def hydrogen_shell_test():
    """Leading extra static finite-size shift of 2S relative to 2P, no cancellations."""
    mu_ratio = c.m_p/(c.m_p+c.m_e)
    a = BOHR/mu_ratio
    shift_ev = 2*COULOMB*R**2/(3*8*a**3)
    return dict(shell_fm=R*1e5, extra_2S_2P_MHz=shift_ev*c.e/c.h/1e6)
