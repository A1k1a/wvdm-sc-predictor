"""Static screened monovalent FCC controls, with no measured orbit input."""
import math
import numpy as np
from .periodic import BOHR, COULOMB, FCC, kinetic_ev


def lindhard(x):
    """Normalized static 3D free-gas response, x = |q|/(2 kF)."""
    if not math.isfinite(x) or x < 0:
        raise ValueError("Expected finite nonnegative momentum ratio")
    if x == 0:
        return 1.
    if x == 1:
        return .5
    if x > 1e3:  # avoid cancellation at large x
        return (1/3 + (1/15 + 1/(35*x*x))/(x*x))/(x*x)
    return .5 + (1-x*x)/(4*x)*math.log1p(2*min(x, 1)/abs(1-x))


class ScreenedFCC(FCC):
    """Point ions, static linear screening. Inherit the same folded state count."""

    def __init__(self, a, cutoff, response, two_stars=False):
        super().__init__(a, cutoff, 0)
        if response not in ("tf", "lindhard"):
            raise ValueError("Unknown screening response")
        n = 4/a**3
        kf = (3*math.pi**2*n)**(1/3)
        self.table = np.zeros(12*(cutoff+1)**2+1)
        for d in range(1, len(self.table)):
            if two_stars and d not in (3, 4):
                continue
            q = self.g*math.sqrt(d)
            f = lindhard(q/(2*kf)) if response == "lindhard" else 1.
            self.table[d] = -4*math.pi*COULOMB*n/(q*q+4*kf*f/(math.pi*BOHR))
        # Keep only indices potentially active anywhere in the sampled domain.
        self.blocks = [b[np.sum(np.maximum(abs(b)-1, 0)**2, axis=1) <= cutoff**2]
                       for b in self.blocks]
        self.matrices = []
        for b in self.blocks:
            norm = np.sum(b*b, axis=1)
            self.matrices.append(self.table[norm[:, None]+norm[None, :]-2*b@b.T])

    def levels(self, k, sector=0, *, freeze_gamma=False):
        k = np.asarray(k, dtype=float)
        if k.shape != (3,) or not np.all(np.abs(k) <= 1):
            raise ValueError("Expected three reduced momentum components in [-1,1]")
        b = self.blocks[sector]
        keep = np.sum((b+(0 if freeze_gamma else k))**2, axis=1) <= self.cutoff**2+1e-12
        h = self.matrices[sector][np.ix_(keep, keep)]
        np.fill_diagonal(h, kinetic_ev(self.g*np.linalg.norm(b[keep]+k, axis=1)))
        return np.linalg.eigvalsh(h)
