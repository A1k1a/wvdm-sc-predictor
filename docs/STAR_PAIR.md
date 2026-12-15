# A mobile d-wave singlet in a square-lattice control

The [four-bond calculation](COLLECTIVE_PAIR.md) motivates a two-body
question. Does an alternating modulation of four hoppings around each
site lower the pair below **two independently dressed carriers**?
In this auxiliary model the answer is yes over a finite range of ratios.
The proof and code use no material scales or transition data.
The [projection-order check](FINITE_PAIR.md) shows that forbidding double
occupation at every intermediate hop cancels this instantaneous attraction.
It also gives a separate sufficient condition with explicit finite-frequency
oscillators and finite onsite repulsion.

## Hamiltonian and continuum

Take the square lattice at unit spacing. At site p define

    |vₚ⟩ = (|p+x⟩ + |p−x⟩ − |p+y⟩ − |p−y⟩)/2,
    Tₚ = |p⟩⟨vₚ| + |vₚ⟩⟨p|.

Let Dₚ be its spin-summed hopping operator and B the usual unweighted bond
operator. KV12 defines the instantaneous model

    H = P [−t Σedges B − Λ Σₚ Dₚ² + V Σedges nᵢnⱼ] P.

Here t,V ≥ 0 and Λ > 0 have energy units. P excludes double occupation
**after squaring**. This ordering allows a virtual double occupation.
The model would follow to leading order for independent, sufficiently
fast harmonic coordinates at each center with linear modulation and
Λ = g²/(2K). Each physical bond sees both endpoint coordinates. A real
shared oxygen lattice needs its own mode normalization and correlations.
A projection forbidding double occupation even in intermediate states or
a slow oscillator changes the problem.

Since Tₚ² = |p⟩⟨p| + |vₚ⟩⟨vₚ|, the one-particle dispersion and global
two-particle separation edge are (KV13)

    γ(k) = cos kx − cos ky,
    ε(k) = −2t(cos kx + cos ky) − Λ[1 + γ(k)²],
    Ec = 2 min ε = −2 max(Λ+4t, 5Λ).

The band is concave in the two cosines and reaches its minimum at a corner
of their square. Opposite momenta realize the edge at total momentum zero.
In relative coordinates the local exclusion and interaction have finite
support. Separated wave packets approach the free threshold arbitrarily
closely, and finite-rank changes preserve the essential spectrum.

## The connected part

The remaining −2Λ Tₚ⊗Tₚ sends two neighbors of p to a forbidden double
occupation. With one electron at p and the other on an incident edge,
the singlet can exchange sites or turn onto a different edge. On the
four incident singlets the matrix is −2Λ times the outer product of
the four signed weights. Summing centers and using Fourier phases at
bond midpoints gives a two-orientation interaction

    V I − 2Λ c cᵀ,   c = (cos(Qx/2), −cos(Qy/2)).

Each orientation receives two half-weight contributions from the endpoints
(KV14). At Q = 0 the d combination of oriented edges has potential V−4Λ.
The nearest-neighbor d trial state has normalized momentum wavefunction γ.
Averages over the Brillouin zone give ⟨γ²⟩ = 1, ⟨γ⁴⟩ = 9/4 and
⟨(cos kx+cos ky)γ²⟩ = 0 by direct expansion. Its kinetic and one-particle
expectation is −13Λ/2. Adding the connected part gives −21Λ/2+V.
The variational principle therefore guarantees a relative bound state if

    V + 8 max(0,t−Λ) < Λ/2.                                  (KV15)

This sufficient condition allows positive neighbor repulsion. It tests
the d sector without asserting that d is the absolute ground state.
For t = 0 a staggered site gauge can flip the signs of all vertical hops.
A physical sign comparison requires the orbital gauge and bare hopping.

## Exact reduction and numerical boundary

At Q = (q,q) the exchange of x and y is a symmetry. The d sector vanishes
at zero separation, so hard-core projection adds no further term there.
Set E₀(k,Q) = ε(k+Q/2)+ε(−k+Q/2). The remaining rank-one problem gives

    1 = [4Λ cos²(q/2) − V] ⟨γ²/(E₀−E)⟩.                      (KV16–17)

Indeed the eigenvector is proportional to γ/(E₀−E). A positive prefactor
makes the right side strictly increasing below the continuum. The numerical
search is restricted to E < Ec, so an absent bracket at nonzero q leaves
open binding below a higher momentum-specific threshold.

At q = 0, T = t/Λ > 1, v = V/Λ < 4, put a = 2−cos kx−cos ky.
Taking the edge limit gives an exact criterion for strict binding,

    (4−v) ⟨γ²/(4Ta−2γ²)⟩ > 1.                                (KV21)

The integrand extends to zero at the origin since γ² ≤ a² and γ² ≤ 2a.
It is bounded by a/[4(T−1)] before the prefactor. The average decreases
strictly with T. At T approaching one from above the integrand develops
a logarithmically divergent integral near (π,0) and (0,π). At T = 4
the average times the prefactor is below one. This brackets a unique
critical ratio for v = 0. For T ≤ 1 the variational bound already suffices
at v = 0.

KV18 and KV22 use uniform periodic N×N momentum grids. Bisection uses
up to 56 steps or stops when the midpoint rounds to an endpoint. For
energies, the lower bracket is Ec−(4Λ−V) from the interaction norm.
The upper endpoint is one floating-point step below the lower of Ec and
the grid continuum. For the critical ratio use T between 1 and 4.

| N | Critical Λ/t at V = 0 | E/Λ at t = Λ, V = 0 |
|---:|---:|---:|
| 32 | 0.808436776 | −11.745276577 |
| 64 | 0.808438121 | −11.745276437 |
| 128 | 0.808438202 | −11.745276437 |
| 256 | 0.808438207 | −11.745276437 |
| 512 | 0.808438207 | — |

The edge calculation uses continuity and grid refinement. The near-origin
integrand has limited smoothness. The final digits are numerical checks
without a certified quadrature error. The ratio is derived within this
model only and is excluded from the material screening pipeline.

## Does the pair move?

A uniform forward Peierls phase φ along each axis sends q to q−2φ at
fixed canonical momentum. This follows from shifting the two individual
momenta and adding the two endpoint phases in the connected term. The
energy changes with center momentum. At t = Λ and V = 0 the binding
below −10Λ is about 1.74528Λ. The diagonal second difference on a
256×256 grid changes from 4.31447Λ to 4.32108Λ as the step halves
from 1/8 to 1/128. At t = 0 it approaches about 4.4038Λ. These cases
test the change of band minimum at t = Λ and the limit of no bare hopping.
Neither ratio is assigned to a material.

KV19 independently applies the unexpanded Hamiltonian to the constructed
state on a 6×6 torus in the full ordered up/down position basis, including
a nonzero twist and positive repulsion. The tests square first, then
remove double occupation. They check the eigenvector residual directly.
A positive curvature measures motion of a dilute pair. Establishing a
bulk phase requires a many-body stiffness calculation. No material Tc
or empirical fitting parameter enters this comparison.

See the [reproduction commands and data](COLLECTIVE_PAIR.md#reproduce).
