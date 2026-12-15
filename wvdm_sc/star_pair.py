"""KV12–19. Two-body singlet on an infinite square lattice, units of Lambda."""
import math

import numpy as np

from .physics import _check


def threshold(t, v):
    """KV13, KV15. Nonnegative hopping and repulsion divided by Lambda."""
    _check(t=t, v=v)
    return dict(separated=-2*max(1+4*t, 5), trial_d=-10.5+v)


def root(t, v, n, q=0.):
    """KV16–18. Search only below the global separated threshold."""
    edge = threshold(t, v)["separated"]
    if type(n) is not int or n < 4 or n % 2 or not math.isfinite(q):
        raise ValueError("Need an even periodic grid >= 4 and finite diagonal momentum")
    strength = 4*math.cos(q/2)**2-v
    if strength <= 0:
        return None
    k = 2*math.pi*np.arange(n)/n
    gamma2 = (np.cos(k)[:, None]-np.cos(k)[None, :])**2

    def band(shift):
        a = np.cos(k+shift)
        return -2*t*(a[:, None]+a[None, :])-1-(a[:, None]-a[None, :])**2

    continuum = band(q/2)+band(-q/2)

    def residual(energy):
        return float(strength*np.mean(gamma2/(continuum-energy))-1)

    left, right = edge-strength, min(edge, float(continuum.min()))
    right = math.nextafter(right, -math.inf)
    if left >= right or residual(right) <= 0:
        return None
    for _ in range(56):
        mid = (left+right)/2
        if mid in (left, right):
            break
        if residual(mid) > 0:
            right = mid
        else:
            left = mid
    energy = (left+right)/2
    return dict(energy=energy, below_global_edge=edge-energy,
                residual=residual(energy), bracket_width=right-left)


def demonstration():
    """Boundary controls. t=0 and the corner degeneracy t=Lambda, no V."""
    results = []
    for t in (0., 1.):
        grids = [dict(n=n, state=root(t, 0., n)) for n in (16, 32, 64, 128, 256)]
        center = grids[-1]["state"]
        curve = []
        for q in (1/8, 1/16, 1/32, 1/64, 1/128):
            plus, minus = (root(t, 0., 256, sign*q) for sign in (1, -1))
            curvature = None
            if plus and minus and center:
                curvature = (plus["energy"]+minus["energy"]-2*center["energy"])/q**2
            curve.append(dict(q=q, plus=plus, minus=minus, diagonal_curvature=curvature))
        results.append(dict(t=t, v=0., **threshold(t, 0.), grids=grids, dispersion=curve))
    return results


def critical_ratio(n):
    """KV21–22. Edge limit at Q=0 for zero neighbor repulsion only."""
    if type(n) is not int or n < 4 or n % 2:
        raise ValueError("Use an even grid >= 4")
    a = np.cos(2*math.pi*np.arange(n)/n)
    numerator = (a[:, None]-a[None, :])**2
    scale = (1-a[:, None])+(1-a[None, :])
    scale[0, 0] = 1.  # KV21. Numerator zero, continuous extension.
    left, right = 1., 4.
    for _ in range(56):
        mid = (left+right)/2
        if mid in (left, right):
            break
        if np.mean(4*numerator/(4*mid*scale-2*numerator)) > 1:
            left = mid
        else:
            right = mid
    return dict(n=n, t_over_lambda=mid, lambda_over_t=1/mid)
