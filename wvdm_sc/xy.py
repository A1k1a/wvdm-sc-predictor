"""Periodic uniform XY control. SC01–03, NU07–08. Energies in eV."""
import numpy as np
from scipy.constants import Boltzmann, elementary_charge


def helicity(sheet, interlayer, n, temperatures, equil, measurements, seed):
    """Even cubic grid, zero applied twist, independent canonical replicas."""
    rng = np.random.default_rng(seed)
    beta = elementary_charge / (Boltzmann * temperatures)
    shape = (len(beta), n, n, n)
    spins = np.exp(1j * rng.uniform(-np.pi, np.pi, shape))
    even = np.indices(shape[1:]).sum(axis=0) % 2 == 0
    bonds = (sheet, sheet, interlayer)
    spatial = (1, 2, 3)
    total = np.zeros_like(beta)
    for sweep in range(equil + measurements):
        # NU07. On an even periodic grid, like-colored sites share no bonds.
        for mask in (even, ~even):
            field = sum(k * (np.roll(spins, 1, axis) + np.roll(spins, -1, axis))
                        for axis, k in enumerate(bonds, 1))
            proposal = np.exp(1j * rng.uniform(-np.pi, np.pi, shape))
            gain = ((proposal - spins) * field.conj()).real
            accept = rng.random(shape) < np.exp(np.minimum(0, beta[:, None, None, None] * gain))
            np.copyto(spins, proposal, where=mask & accept)

        # NU08. Each bond enters once. Neighboring swaps are disjoint.
        energy = -sum(k * (spins.conj() * np.roll(spins, -1, axis)).real.sum(axis=spatial)
                      for axis, k in enumerate(bonds, 1))
        for i in range(sweep % 2, len(beta) - 1, 2):
            delta = (beta[i] - beta[i+1]) * (energy[i] - energy[i+1])
            if delta >= 0 or rng.random() < np.exp(delta):
                spins[[i, i+1]] = spins[[i+1, i]]

        if sweep >= equil:
            # SC03. Phase inversion forces the equilibrium mean current to zero.
            for axis in (1, 2):
                link = sheet * (spins.conj() * np.roll(spins, -1, axis)).sum(axis=spatial)
                total += link.real - beta * link.imag**2
    return total / (2 * n**3 * measurements)
