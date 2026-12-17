"""WB01–03. Reciprocal sheet matrices, finite flat bands, static Coulomb tail."""
from dataclasses import dataclass

import numpy as np
from scipy.fft import rfft, irfft
from scipy.integrate import quad
from scipy.sparse.linalg import LinearOperator, eigsh

from .physics import _positive
from .screened import tail_density
from .spectrum import GAP, KB


@dataclass(frozen=True)
class Sheets:
    """All energies in meV. Matrices in the symmetric (DOS-weighted) basis."""
    weight: np.ndarray
    halfwidth: np.ndarray
    energy: np.ndarray
    coupling: np.ndarray
    mu: np.ndarray

    def __post_init__(self):
        k = self.weight.size
        if not k or any(x.shape != (k,) or np.any(x <= 0) or not np.isfinite(x).all()
                        for x in (self.weight, self.halfwidth)):
            raise ValueError("Missing or invalid band DOS or half-width")
        for matrix in (self.coupling, self.energy, self.mu):
            if (matrix.shape != (k, k) or not np.isfinite(matrix).all()
                    or not np.array_equal(matrix, matrix.T)):
                raise ValueError("Expected finite reciprocal sheet inputs")
        if np.any(self.energy <= 0) or np.any(self.coupling < 0) or self.coupling.max() <= 0:
            raise ValueError("Invalid pole or phonon weight")
        # A rank-one sheet-independent interaction may have null directions.
        if np.linalg.eigvalsh(self.mu)[0] < -64*np.finfo(float).eps*np.linalg.norm(self.mu):
            raise ValueError("Expected a positive semidefinite static repulsion")


def convolution(bands, t, n, loop):
    """WP03, WB03. Complete both signs before the finite convolution."""
    z = 2*np.pi*t*np.arange(2*n)
    d = bands.coupling[..., None]/(1+(z/bands.energy[..., None])**2)
    if loop:
        d /= (1+(z/GAP)**2)**2
    symbol = rfft(np.concatenate((d, np.zeros_like(d[..., :1]), d[..., :0:-1]), axis=-1))

    def apply(x, parity):
        reflected = np.concatenate((parity*x[:, ::-1], x), axis=1)
        return irfft(np.einsum("ijf,jf->if", symbol, rfft(reflected, 4*n)))[:, n:2*n]

    return apply


def normal(bands, t, n, apply, tolerance):
    """Solve the odd normal equation and return the positive pair weight."""
    bare = np.pi*t*(2*np.arange(n)+1)
    p = np.sqrt(bands.weight[:, None])
    a = np.broadcast_to(bare, p.shape[:1]+(n,))
    for _ in range(160):
        angle = 2*np.arctan(bands.halfwidth[:, None]/a)
        updated = bare + t*apply(p*angle, -1)/p
        if not np.isfinite(updated).all() or np.min(updated) <= 0:
            raise ArithmeticError("Nonpositive normal frequency")
        residual = np.max(abs(updated/a-1))
        if residual < tolerance:
            return t*angle/a, float(residual)
        a = updated
    raise ArithmeticError("Unresolved normal frequency")


def tail(bands, t, n):
    """WB02. Each band has its own electronic width. No phonon cutoff in W."""
    mass = []
    for width in bands.halfwidth:
        value, err = quad(lambda x: float(tail_density(x, t, n)), 0., width,
                          epsabs=1e-12, epsrel=1e-12)
        if not value > 0 or err > 1e-10*max(value, 1.):
            raise ArithmeticError("Unresolved high-frequency electronic tail")
        mass.append(value)
    return np.array(mass)


def reduced(bands, temperature, n, *, loop=False, screened=True, common=False, tolerance=1e-11):
    """Symmetric low-frequency operator after exact high-sector elimination."""
    _positive(temperature=temperature, tolerance=tolerance)
    if type(n) is not int or n < 2:
        raise ValueError("Invalid active order")
    t = KB*temperature
    k = len(bands.weight)
    apply = convolution(bands, t, n, loop)
    g, residual = normal(bands, t, n, apply, tolerance)
    root = np.sqrt(g)
    mu = np.zeros_like(bands.mu)
    if screened:
        mu = np.linalg.solve(np.eye(k)+2*bands.mu*tail(bands, t, n), bands.mu)
        mu = (mu+mu.T)/2
    # Constrain Phi, rather than the mass-renormalized gap, on active rows.
    direction = root*np.sqrt(bands.weight[:, None])
    direction /= np.linalg.norm(direction, axis=0)

    def multiply(v):
        x = direction*v.reshape(n) if common else v.reshape(k, n)
        y = root*x
        out = root*(apply(y, 1) - 2*(mu @ y.sum(axis=1))[:, None])
        return (direction*out).sum(axis=0) if common else out.ravel()

    size = n if common else k*n
    return LinearOperator((size, size), matvec=multiply, dtype=float), residual


def leading(bands, temperature, n, **options):
    op, residual = reduced(bands, temperature, n, **options)
    # Reproducible start with components outside the equal-sheet subspace.
    start = np.random.default_rng(0).normal(size=op.shape[0])
    values, vectors = eigsh(op, k=1, which="LA", tol=1e-12, v0=start)
    v = vectors[:, 0]
    error = float(np.linalg.norm(op@v-values[0]*v))
    if not np.isfinite(values[0]) or not error < 1e-9:
        raise ArithmeticError("Unresolved spectral residual")
    return float(values[0]), residual, error


def crossing(bands, n, *, width_k=.005, **options):
    """Conditional sign bracket. Neither uniqueness nor bulk order is implied."""
    _positive(width_k=width_k)
    checks = []

    def value(temp):
        row = leading(bands, temp, n, **options)
        checks.append(row)
        return row[0]

    high = float(bands.energy.max()/KB)
    for _ in range(32):
        if value(high) < 1:
            break
        high *= 2
    else:
        raise ArithmeticError("No upper sign")
    for _ in range(32):
        low = high/2
        if value(low) >= 1:
            break
        high = low
    else:
        raise ArithmeticError("No lower sign")
    while high-low > width_k:
        mid = (low+high)/2
        if mid in (low, high):
            raise ArithmeticError("Unresolved bracket precision")
        if value(mid) >= 1:
            low = mid
        else:
            high = mid
    return dict(lower_k=low, upper_k=high, modes=n, max_normal_residual=max(x[1] for x in checks),
                max_eigen_residual=max(x[2] for x in checks))
