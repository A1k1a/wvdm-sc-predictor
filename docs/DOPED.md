# Two more holes in a finite doped system

DX01–03 extend the [previous finite lattices](EXCHANGE.md) beyond
removal from half filling. Two holes are **already present**. Compare
two more holes together on one copy against one on each of two identical
copies. The new experiment uses no input from the Y/Ba environment or
a hypothetical WvdM exchange term.

## Same Hamiltonian at each filling

Keep the independent [La₂CuO₄ parameters in Table VI](https://arxiv.org/pdf/1708.07498#page=21)
from FC16 and EX14. The nearest-neighbor hopping matrix element is
−0.482 eV, with U = 4.995 eV and V = 1.109 eV. The diagonal control
adds +0.073 eV hopping and 0.765 eV repulsion together. There is no
adjustment of screening or band structure with doping. Eight sites
start with N = 6 electrons, ten with N = 8. These fixed particle
fractions are finite-cell choices. They do not specify the doping of
a real sample.

Define Δ = 2E(N−1) − E(N) − E(N−2). Positive Δ favors concentrating
the added holes on one copy. For the singlet annihilation operators
P on the nearest bonds use the uniform and alternating form factors
normalized to unit Euclidean norm. A state of total spin S can only
reach a state with the same S through singlet removal. In the fixed
minimum-|Sz| sector, include every degenerate ground vector with equal
weight. The reported spin for each sector was the same throughout
its ground space within numerical precision.

| Sites, initial holes | Terms | Ground spins for N, N−1, N−2 | Δ (eV) |
| --- | --- | --- | ---: |
| 8, 25% | nearest | 1, 3/2, 0 | −1.80293 |
| 10, 20% | nearest | 0, 1/2, 2 | −0.33126 |
| 10, 20% | nearest and diagonal | 0, 1/2, 2 | −0.98431 |

All three ground-to-ground singlet weights vanish to numerical
resolution for both signs because the initial and final spins differ.
The energy differences also disfavor concentrating the two added holes.

## Is there any spatial correlation?

The integrated weight includes every final state. To separate the
independent-particle part, compute the one-electron density γᵢₖσ =
⟨c†ᵢσ cₖσ⟩ and the bond matrix Bₑf = ⟨P†ₑ P_f⟩. For e = ij, f = kl
and opposite spin denoted by −σ, the independent contraction is

    Wₑf = Σσ (γᵢₖσ γⱼₗ,−σ + γᵢₗσ γⱼₖ,−σ)/2.

The plus sign comes from exchanging two fermionic operators in the
second singlet term. A single Slater determinant gives B = W. We
subtract the contraction of the averaged density, so the connected
part can also include statistical correlations from the degenerate
mixture. The last two columns retain only terms with four distinct
endpoints. This removes the local and shared-site contributions using
the same normalization. It cannot establish a long-distance limit.

| Model | Connected s | Connected d | Disjoint s | Disjoint d |
| --- | ---: | ---: | ---: | ---: |
| 8 nearest | 0.07121 | 0.10486 | −0.02325 | −0.00258 |
| 10 nearest | 0.11522 | 0.01320 | −0.00710 | −0.00820 |
| 10 with diagonals | 0.11898 | 0.02113 | −0.00335 | +0.00438 |

The weak positive disjoint d result on ten sites changes sign on
removing diagonal terms. The connected d weight also fails to dominate
extended s consistently. The ten-site torus has quarter-turn symmetry
but lacks the axial mirror, so d labels the chosen x-minus-y bond sum.

## Boundary phase

On the eight-site torus put phase exp(iθ/4) on every positive x or y
hop and the conjugate on its reverse. The two periods (2,2) and
(2,−2) accumulate θ and zero. Adding 2π gives a unitary change of
basis by the product of exp[iπ(x+y)/2] over occupied sites. The test
suite verifies this identity at a nonzero initial twist.

| Electrons | E(0) | E(±π/2) | E(π) | E(2π) |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 6.43281 | 5.79655 | 5.49049 | 6.43281 |
| 4 | −1.18974 | −1.43174 | −1.62690 | −1.18974 |

Energies in eV rule out an exact π period here. A lower energy at π
alone cannot establish pair transport. No bulk stiffness follows from
these finite twists. The special connectivity and different particle
fractions prevent using the two sizes as a controlled extrapolation.

The sparse solver checks 12 and 20 roots with Krylov dimensions 48
and 80, repeating with seeds 0 and 1. The energy-only twists use one
lowest root with both seeds. Residuals, repeat energies, ground ranks,
spin and spectral weights are checked during [replay](ENVIRONMENT.md#numerical-checks-and-replay).
Independent starts cannot rigorously guarantee complete degeneracies.
The [archive](../data/two_electrons.json) includes every repeat.
