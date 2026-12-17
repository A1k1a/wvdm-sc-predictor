"""WG07–09. Positive Matsubara sums for a single phonon pole."""
from math import ceil, pi, sqrt

import numpy as np
from scipy.sparse.linalg import eigsh
from scipy.special import digamma

from .multiband import tail
from .physics import _positive
from .spectrum import KB


def blocks(m, panels):
    if any(type(i) is not int or i < 1 for i in (m, panels)) or m > 2**50:
        raise ValueError("Invalid Matsubara grid")
    left, points, weights = 0, [], []
    while left < m:
        width = min(m-left, 1+2*(left//(2*panels)))
        width -= 1-width%2
        points.append(left+width//2)
        weights.append(width)
        left += width
    return np.array(points, float), np.array(weights, float)


def odd_sum(i, m, length):
    """WG07, per unit coupling. Sum short intervals directly."""
    short = (i < 64)
    out = np.empty_like(i, dtype=float)
    j = i[~short]
    z = 1j*length
    out[~short] = 1+length*(2*(digamma(1+z)-digamma(j+1+z))
                            + digamma(m+j+1+z)-digamma(m-j+z)).imag
    k = np.arange(-63, 64, dtype=float)
    out[short] = (np.where(abs(k) <= i[short, None],
                           1/(1+(k/length)**2)-1/(1+((m+k)/length)**2), 0.)).sum(axis=1)
    return out


def operator(band, temperature, m, panels):
    """WG08. The diagonal correction is shared by both equations."""
    _positive(temperature=temperature)
    if len(band.weight) != 1:
        raise ValueError("Single sheet required")
    i, w = blocks(m, panels)
    t = temperature*KB
    length = band.energy.item()/(2*pi*t)
    lam = band.coupling.item()
    freq = (2*i+1)/length
    plus = 1/(1+((i[:, None]+i+1)/length)**2)
    odd = lam*plus*(freq[:, None]*freq)/(1+((i[:, None]-i)/length)**2)
    correction = lam*odd_sum(i, m, length)-odd@w
    bare = pi*t*(2*i+1)
    a = bare
    for _ in range(160):
        angle = 2*np.arctan(band.halfwidth.item()/a)
        updated = bare+t*(odd@(angle*w)+correction*angle)
        residual = float(np.max(abs(updated/a-1)))
        if not np.isfinite(updated).all() or updated.min() <= 0:
            raise ArithmeticError("Invalid compressed normal frequencies")
        if residual < 1e-11:
            break
        a = updated
    else:
        raise ArithmeticError("Normal frequencies did not converge")
    mu = band.mu.item()
    reduced = mu/(1+2*mu*tail(band, t, m).item())
    root = np.sqrt(t*angle*w/a)
    matrix = odd + 2*(lam*plus-reduced)
    matrix *= root[:, None]*root
    matrix[np.diag_indices(len(i))] += correction*t*angle/a
    return matrix, residual


def evaluate(band, temperature, m, panels):
    a, residual = operator(band, temperature, m, panels)
    start = np.random.default_rng(0).normal(size=len(a))
    values, vectors = eigsh(a, k=1, which="LA", tol=1e-12, v0=start)
    error = float(np.linalg.norm(a@vectors[:, 0]-values[0]*vectors[:, 0]))
    if not np.isfinite(values[0]) or not error < 1e-9:
        raise ArithmeticError("Compressed eigensystem unresolved")
    return float(values[0]), residual, error, len(a)


def locate(band, panels, span, start=None, relative_width=1e-5):
    """WG09. The search can vary M. The final sign bracket must hold at fixed M."""
    _positive(span=span, relative_width=relative_width)
    scale = band.energy.item()/KB

    def grid(temp):
        size = max(2, ceil(span*scale/(2*pi*temp)))
        if size > 2**50:
            raise ArithmeticError("Insufficient Matsubara index precision")
        return size

    if start is None:
        high = scale
        for _ in range(64):
            if evaluate(band, high, grid(high), panels)[0] < 1:
                break
            high *= 2
        else:
            raise ArithmeticError("No initial upper sign")
        for _ in range(64):
            low = high/2
            if evaluate(band, low, grid(low), panels)[0] >= 1:
                break
            high = low
        else:
            raise ArithmeticError("No initial lower sign")
    else:
        _positive(start=start)
        low, high = start/1.01, start*1.01

    for _ in range(32):
        m = grid(low)
        checks = []

        def value(temp):
            answer = evaluate(band, temp, m, panels)
            checks.append(answer)
            return answer[0]

        below, above = value(low), value(high)
        if below >= 1 > above:
            break
        if below < 1:
            low /= 2
        if above >= 1:
            high *= 2
    else:
        raise ArithmeticError("No sign bracket on a fixed grid")
    while high/low-1 > relative_width:
        mid = sqrt(low*high)
        if mid in (low, high):
            raise ArithmeticError("Insufficient temperature precision")
        middle = value(mid)
        if middle >= 1:
            low, below = mid, middle
        else:
            high, above = mid, middle
    return dict(lower_k=low, upper_k=high, at_low=below, at_high=above,
                modes=m, blocks=checks[-1][-1], panels=panels, span=span,
                max_normal_residual=max(q[1] for q in checks),
                max_eigen_residual=max(q[2] for q in checks))
