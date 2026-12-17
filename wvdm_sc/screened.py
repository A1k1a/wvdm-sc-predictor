"""JW01–05. Finite-band pairing with independently supplied static interactions."""
from dataclasses import dataclass
import math

import numpy as np
from scipy.linalg import cho_factor, cho_solve, eigh
from scipy.sparse import csr_matrix
from scipy.special import digamma, polygamma

from .spectrum import GAP, KB, _spectrum, positive


@dataclass
class Band:
    edges: np.ndarray
    density: np.ndarray
    nf: float
    hats: csr_matrix
    interaction: np.ndarray
    antisymmetry_mev: float
    mu: float


def band_grid(dos_energy, density, w_energy, interaction, subdivisions):
    """JW01. Both energy axes relative to their own Fermi level, in meV."""
    x, rho, y, w = [np.asarray(a, dtype=float) for a in
                    (dos_energy, density, w_energy, interaction)]
    if (type(subdivisions) is not int or subdivisions < 1 or
            any(a.ndim != 1 or a.size < 2 or not a[0] < 0 < a[-1] or
                np.any(np.diff(a) <= 0) for a in (x, y)) or
            rho.shape != x.shape or np.any(rho < 0) or w.shape != (len(y), len(y)) or
            not all(np.isfinite(a).all() for a in (x, rho, y, w))):
        raise ValueError("Invalid finite-band data")
    nf = float(positive(np.interp(0., x, rho)))
    antisymmetry = float(np.max(abs(w-w.T)))
    w = (w+w.T)/2
    mu = nf*float(np.interp(0., y, [np.interp(0., y, row) for row in w]))
    nodes = np.unique(np.r_[0., x, y])
    nodes = nodes[(nodes >= max(x[0], y[0])) & (nodes <= min(x[-1], y[-1]))]
    edges = np.unique(np.r_[np.linspace(nodes[:-1], nodes[1:], subdivisions,
                                        endpoint=False).ravel(), nodes[-1]])
    centers = (edges[:-1]+edges[1:])/2
    density = np.interp(centers, x, rho)
    col = np.searchsorted(y, centers, side="right").clip(1, len(y)-1)
    weight = (centers-y[col-1])/(y[col]-y[col-1])
    rows = np.arange(len(centers))
    hats = csr_matrix((np.r_[1-weight, weight], (np.r_[rows, rows], np.r_[col-1, col])),
                      shape=(len(rows), len(y)))
    active = np.asarray(hats.T @ density) > 0
    return Band(edges, density, nf, hats[:, active], w[np.ix_(active, active)],
                antisymmetry, mu)


def tail_density(xi, t, n):
    """JW04. Positive and negative Matsubara frequencies above the active block."""
    x = np.asarray(xi, dtype=float)
    result = np.empty_like(x)
    active = x != 0
    result[active] = digamma(n+.5+1j*x[active]/(2*np.pi*t)).imag/(np.pi*x[active])
    result[~active] = polygamma(1, n+.5)/(2*np.pi**2*t)
    return result


def cell_weights(band, a, t):
    left, right = band.edges[:-1, None], band.edges[1:, None]
    angle = np.arctan2((right-left)*a, a*a+left*right)
    return 2*t*band.density[:, None]*angle/a


def normal(band, minus, t, tolerance, steps=100):
    """JW02. Integrate A/(A²+ξ²) exactly on each constant-DOS cell."""
    omega = np.pi*t*(2*np.arange(len(minus))+1)
    a = omega.copy()
    jumps = -np.diff(np.r_[0., band.density, 0.])
    for _ in range(steps):
        integrated = jumps @ np.arctan(band.edges[:, None]/a)
        updated = omega+(t/band.nf)*(minus @ integrated)
        residual = float(max(abs(updated/a-1)))
        if residual <= tolerance:
            return a, residual
        a = updated
    raise ArithmeticError("Unresolved normal-state fixed point")


def reduced_response(g, tail, hats, w):
    """JW03. Exact elimination for discrete g, including the static high tail."""
    s = g.sum(axis=1)+tail
    gram = (hats.T @ hats.multiply(s[:, None])).toarray()
    try:
        c = np.linalg.cholesky(gram)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("Unresolved energy interpolation basis") from exc
    wc = w @ c
    base = np.eye(len(c))+c.T @ wc
    try:
        factor = cho_factor((base+base.T)/2)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("Static sector not positive definite") from exc
    y = hats.T @ g
    wy = w @ y
    u = np.diag(g.sum(axis=0))-y.T @ (wy-wc @ cho_solve(factor, c.T @ wy))
    return (u+u.T)/2


def leading(p, response):
    try:
        r = np.linalg.cholesky(response)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("Reduced response not positive definite") from exc
    matrix = r.T @ p @ r
    last = len(r)-1
    return float(eigh((matrix+matrix.T)/2, subset_by_index=(last, last),
                      eigvals_only=True)[0])


def evaluate(band, energy, mass, temperature, n, *, loop=False,
             tolerance=1e-10, simpson=True, screened=True):
    """JW05. The largest reduced eigenvalue crosses one at a conditional onset."""
    if type(n) is not int or n < 2:
        raise ValueError("Invalid active frequency count")
    positive(tolerance)
    e, w = _spectrum(energy, mass)
    t = KB*positive(temperature)
    z = 2*np.pi*t*np.arange(2*n)
    d = (w*e**2) @ (1/(e[:, None]**2+z**2))
    if loop:
        d /= (1+(z/GAP)**2)**2
    j = np.arange(n)
    direct, reflected = d[abs(j[:, None]-j)], d[j[:, None]+j+1]
    p = (direct+reflected)/(2*band.nf)
    a, residual = normal(band, direct-reflected, t, tolerance)
    g = cell_weights(band, a, t)
    if screened:
        x = band.edges
        avg = tail_density((x[:-1]+x[1:])/2, t, n)
        if simpson:
            ends = tail_density(x, t, n)
            avg = (ends[:-1]+4*avg+ends[1:])/6
        response = reduced_response(g, avg*np.diff(x)*band.density, band.hats,
                                    band.interaction)
    else:
        response = np.diag(g.sum(axis=0))
    return dict(eigenvalue=leading(p, response), normal_residual=residual,
                z_first=float(a[0]/(np.pi*t)))


def crossing(band, energy, mass, n, *, width_k=.01, start_k=None, **options):
    """Bracket a crossing. No uniqueness or bulk ordering claim."""
    e, w = _spectrum(energy, mass)
    positive(width_k)
    temperatures = {}

    def value(temp):
        temperatures[temp] = evaluate(band, e, w, temp, n, **options)
        return temperatures[temp]["eigenvalue"]

    # JW07. Fresh signs are required even if a coarser bracket is available.
    if start_k is None:
        high = math.sqrt(w @ (e*e))/KB
        low = high/2
    else:
        positive(start_k)
        high = start_k+width_k
        low = max(start_k/2, start_k-width_k)
    for _ in range(32):
        if value(high) < 1:
            break
        low, high = high, high+2*(high-low)
    else:
        raise ArithmeticError("Missing upper bracket")
    for _ in range(32):
        if value(low) >= 1:
            break
        high, low = low, max(low/2, low-2*(high-low))
    else:
        raise ArithmeticError("Missing lower bracket")
    while high-low > width_k:
        mid = (low+high)/2
        if mid in (low, high):
            raise ArithmeticError("Requested sub-floating bracket")
        if value(mid) >= 1:
            low = mid
        else:
            high = mid
    return dict(lower_k=low, upper_k=high, modes=n,
                max_normal_residual=max(v["normal_residual"] for v in temperatures.values()))
