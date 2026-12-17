# Can virtual electric excitations select a singlet?

**There is a calculable spin interaction once a doublet and its electric
transition amplitudes are supplied.** Its sign is constrained even when
the amplitudes are unknown. In the instantaneous vacuum dipole model
every split triplet branch lies below the singlet. A polarizable bridge
can reverse the static ordering. Including propagation and the time
required to move an ion can invalidate that reversal.

These are conditional results for fixed centers. The [WvdM discussion of
counter-rotation](https://quicycle.com/wp-content/uploads/2023/02/ThePhotonicTopologyofQuantumSpin_021223.pdf#page=11)
does not specify the spectral matrices below. We add quantum doublets,
internal dipoles and explicit interactions. No antisymmetrized orbital
transfer or fitted exchange enters. Ordinary polarizable doublets would
also have this mechanism. The [magnetic calculation](TWO_ELECTRONS.md)
and [mobile fermion calculation](EXCHANGE.md) address different terms.

Even exact knowledge of the charge distribution, orbital moment and
scalar electric dipole response at every frequency leaves an ambiguity.
The [counterexample below](#what-can-one-electron-measurements-identify)
gives a factor of five for two explicit models. The missing input is
the spin-dependent antisymmetric transition spectrum.

## A result that needs no lower bound on the excitation energy

WE13 considers two single charges confined within closed balls of radius
R at separation r > 2R. Positions x and y commute componentwise. Allow
arbitrary one-body physics including local spin-orbit coupling. With
C = e²/(4πε₀), let W(x,y) = C/|r_vector + y − x|. Absorb W(x,0) and
W(0,y) into the respective one-body Hamiltonians and subtract W(0,0)
once. Assume each resulting local ground space still has at least two
states. The exact remaining interaction satisfies

    ‖W(x,y) − W(x,0) − W(0,y) + W(0,0)‖ ≤ 2 C R² / (r−2R)³.

Integrate the mixed derivative of W(sx,ty) over the unit square.
The Hessian of the inverse distance has eigenvalues (2,−1,−1)/distance³.
The minimum separation bounds the operator pointwise. The product
ground space has dimension at least four. All states are bounded below
by the unperturbed minimum minus the norm. On this four-dimensional
trial space the expectation is bounded above by that minimum plus the
norm. Hence the **spread of the four lowest variational energies is at
most 4 C R²/(r−2R)³**. This includes all static electric multipoles
and arbitrary admixture of excitations. It does not require a gap
expansion or even a good spin label.

WE14 uses the [KV01 magnetic matching](EXCHANGE.md) radius of
0.00193304 Å as a *hypothetical hard bound on electric support*. At
3.82 Å the spread is then at most 3.873 μeV. For comparison, EX05
with independent [FC16 inputs](https://arxiv.org/pdf/1708.07498#page=21)
for a conventional two-site control gives 0.2260 eV. Reaching that
scale by this static channel would require R ≥ 0.3464 Å, obtained by
inverting the increasing bound. The dimer value is a model control,
not a measured exchange or transition temperature.

A magnetic matching length need not enclose the charge. An rms radius
cannot certify hard support. This result leaves open extended electronic
orbitals, itinerancy, independent magnetic moments, material screening
and changes in the individual centers' low-energy degeneracies.

## From one center to a two-spin matrix

**WE01–02.** Let P be a Kramers doublet with inversion and rotational
covariance. Let Qₐ project onto a complete excited multiplet at energy
Dₐ > 0 above P. The electric dipole d excludes translation and P d P = 0.
With a common physical spin frame and Pauli matrices σ,

    P dᵢ Qₐ dⱼ P = uₐ δᵢⱼ I + i vₐ εᵢⱼₖ σₖ.

Only the scalar and vector parts can act in the doublet. Hermiticity
makes u and v real. The six-dimensional transition Gram is
(u−v)I + v[σᵢσⱼ]. The bracket squares to three times itself and
has rank two. Thus −u/2 ≤ v ≤ u. Commuting position components and
completeness give Σv = 0. One degenerate electric line then has no
spin-dependent part. A scalar absorption measurement does not fix v.

There is a new consistency test for a single moving negative charge
whose entire moment is orbital. Substituting d = −e x and
velocity = i[H,x]/ℏ into the Hermitian orbital moment and inserting
the excited states gives

    P μ P = σ Σₐ Dₐ vₐ / (eℏ).

This finite-center derivation uses a similar spectral idea to the
[circular dichroism sum rule](https://doi.org/10.1103/PhysRevB.77.054438).
If the residual oscillator budget satisfies 2ΣDₐuₐ ≤ e²ℏ²/mₑ,
the moment opposite the spin cannot exceed μB/2. The budget follows
from the dipole double commutator for a nonrelativistic quadratic kinetic
energy with a local scalar potential. We have no derivation of that
budget for the WvdM core. Reproducing its matching prescription
−(1+α/(2π))μB σ by this route would require at least 2.00232 times
that budget. The failure is conditional on both the orbital prescription
and the budget. It does not constrain a separate magnetization current.

### Static exchange and its sign

WE03–04 use identical centers and a real symmetric dipole coupling T,
with interaction d₁ᵀ T d₂. For the exact even-block calculation retain
only ground-to-excited transitions on each center. The odd sector with
one excited center is separate. Eliminating doubly excited amplitudes
at E ≤ 0 gives

    H(E) = −I ‖T‖²_F Σₐᵦ uₐ uᵦ/(Dₐ+Dᵦ−E)
           + 2 X(E) σ₁ᵀ cof(T) σ₂
    X(E) = ∫₀∞ exp(Es) [Σₐ vₐ exp(−Dₐs)]² ds.

A single antisymmetric tensor contracted against the symmetric product
vanishes. Two epsilon tensors contract the two T factors into twice
the cofactor matrix. The integral is the Laplace representation of
Σ vₐvᵦ/(Dₐ+Dᵦ−E). Its strict positivity follows from the slowest
nonzero exponential after grouping equal gaps. At E = 0 the formula
also gives the ordinary second-order contribution without assuming
zero excited-to-excited dipoles.

Let aᵢ be the principal values of T. The singlet S has correlations
(−1,−1,−1). The triplet Tᵢ with zero spin projection along axis i
has −1 there and +1 on the other axes. Hence

    h_Tᵢ(E) − h_S(E) = 4 X(E) aᵢ (aⱼ+aₖ).

Each branch h is a negative sum of squared amplitudes over positive
denominators. Thus E−h(E) increases strictly from negative values to
a nonnegative value at zero. The sign comparison carries over to
the exact roots E = h(E), including at strong coupling in this block.
With nonzero X the singlet is strictly lowest exactly for positive or
negative definite T. A lone opposite sign forces a lower triplet and
a zero principal value gives a tie. A rank-one interaction has zero
cofactor. For a traceless vacuum tensor the difference at fixed E
is −4 X(E) aᵢ². The spin-flip matrix element along principal axis k
is 2X(E) aₖ(aᵢ+aⱼ). Its existence alone does not certify singlet pairing.

WE15–16 keep the root calculation well scaled even when a gap approaches
zero. Each branch solves y = Σ aᵢ/(Dᵢ+y), where y = −E, aᵢ ≥ 0 are
squared amplitudes and Dᵢ the corresponding two-center costs. Write
rᵢ = aᵢ/[Dᵢ/2 + √((Dᵢ/2)²+aᵢ)] for the single-term roots. Adding
nonnegative terms implies y ≥ max rᵢ. Substituting this into each
decreasing term gives y ≤ Σ rᵢ. If the sum is positive, divide y by
it and solve with Brent's method, checking a relative equation residual
of at most 10⁻¹². The unscaled second-order energy can diverge in this
limit. The analytic ordering and bounds do not rely on floating point.

For WE17 take the principal values as a vector b, reversing component i
for triplet i. Write a = uₘuₙ, c = vₘvₙ and q = b·b. Each squared
amplitude is (a−c)q + c(Σbᵢ)². For negative c use the equivalent
(a+2c)q − c Σᵢ<ⱼ(bᵢ−bⱼ)². Both terms in the chosen sum are nonnegative
by WE01. This avoids a spurious negative norm for dark transitions.

WE12 offers a second gap-independent check. Since Σv = 0, the squared
transition matrix from the four ground products into the excited block
is (Σu)²‖T‖²_F I. The off-diagonal block has norm g = Σu ‖T‖_F.
The four nonpositive roots lie in [−g,0]. With an rms displacement ≤R,
Σu ≤ e²R²/3. The instantaneous vacuum value at the example above is
bounded by 0.789 μeV. This weaker support assumption covers only the
restricted dipole model.

## What can one-electron measurements identify?

WE18–20 give a counterexample within the doublet model. Use an energy
unit E₀ and a dipole unit d₀. Take any integer b ≥ 2 and three lines.

| Quantity | Line 1 | Line 2 | Line 3 |
| --- | ---: | ---: | ---: |
| D/E₀ | 1 | b | 2b−1 |
| u/d₀² in both models | 2 | 2 | 2 |
| (b−1)v/d₀² in A | 1 | −1 | 0 |
| (b−1)v/d₀² in B | 0 | 1 | −1 |

Both obey the Gram inequalities and Σv = 0. They share every scalar
electric dipole spectral weight, including its energy, and the orbital
moment numerator ΣDv = −E₀d₀². Yet for two equal and opposite weights
the energy factor in X(0) is

    1/(2x) − 2/(x+y) + 1/(2y) = (x−y)²/[2xy(x+y)].

This gives X_A(0)/X_B(0) = (2b−1)(3b−1)/(1+b). At b = 2 the two
coefficients in d₀⁴/E₀ are 1/12 and 1/60. The entire nonzero second-order
spin tensor changes by this factor at the same T. There is no uniform
finite ratio across this family. The shared scalar spectrum is fixed
*within* each pair and changes with b. The statement concerns second
order in the instantaneous dipole interaction, with no oscillator budget
assumption and no conclusion about the exact splitting at strong coupling.

### Realization with commuting positions

On the unit sphere with normalized uniform measure, add a spin doublet
and three internal labels. The ground space consists of constant functions
in label 0 with either spin. Set U = Σu and let dᵢ be multiplication
by √(3U) nᵢ, where n is the unit direction. Both models therefore have
the same uniformly charged shell and commuting coordinates. The functions
√3 nᵢ are orthonormal by reflection and permutation symmetry and Σnᵢ² = 1.
Applying a dipole to a ground state gives √U times one such function.

On this vector space times spin, use the complementary projectors
Πᵢⱼ = σᵢσⱼ/3 and I−Π. The Pauli identity above gives Π² = Π. Both
are invariant under joint rotations, inversion and time reversal. In
each sector take a real symmetric three-label Hamiltonian at the listed
energies. Choose squared overlaps of its eigenvectors with label 0 as

    pₐ = (uₐ+2vₐ)/U  on Π,      qₐ = (uₐ−vₐ)/U  on I−Π.

These are probability vectors. Complete their square roots as first rows
of real orthogonal matrices. Assign all remaining states orthogonal to
the ground and linear sectors a common positive energy. Inserting each
energy projector between dipoles yields U[pₐΠ+qₐ(I−Π)], exactly the
WE01 Gram. Excited-to-excited dipoles may now be present. The second-order
calculation still uses only transitions from the ground doublets.

The [independent test](../tests/test_exchange_ambiguity.py) builds
36-dimensional Hamiltonians and computes the moment by a commutator
and the spin flip by a two-center spectral sum. Six signed axes reproduce
the needed first and second angular moments exactly. The Hamiltonians
allow nonlocal internal dynamics. Their construction does not supply
a WvdM field solution. It identifies what a microscopic derivation must
resolve even after scalar matching, for example the polarization-resolved
transition difference for a specified spin.

## A bridge must respond at the relevant frequencies

WE05–11 make a separate zero-temperature, leading-order assumption.
Take the single round trip of the [Casimir–Polder electric interaction](https://doi.org/10.1103/PhysRev.73.360)
with operator-valued polarizabilities. Write z for imaginary frequency
times ℏ in joules, Mᵢⱼₐ = P dᵢ Qₐ dⱼ P and

    αᵢⱼ = Σₐ [Mᵢⱼₐ/(Dₐ−iz) + Mⱼᵢₐ/(Dₐ+iz)]
    U = −∫₀∞ tr(α₁ T α₂ Tᵀ) dz/(2π)
    b(z) = 2z Σₐ vₐ/(Dₐ²+z²).

The trace is spatial. Its spin term is the integral of
b² σ₁ᵀ cof(T) σ₂ / π. With constant T this reproduces WE03 at
E = 0 by partial fractions. The retarded operator extension is a
model assumption. It neglects higher multipoles, further round trips
and changes to the local responses.

Use [PL01 vacuum propagation](CORE_SHEET.md) and add a single isotropic
midpoint scatterer with dressed polarizability α_b. Eliminating its
induced dipole gives T = −G(r) − G(r/2) α_b G(r/2).
Remove exp(−x)/(4πε₀r³), with x = zr/(ℏc). The remaining eigenvalues
are t,t,l, where

    p = 1+x+x²,  q = 2(1+x),  P = p(x/2)²,  Q = q(x/2)²
    η = 64 α_b/(4πε₀r³),      t = p−ηP,       l = −q−ηQ.

The static tensor is negative definite when η(0)>1. A single displacement
polarization cannot be substituted for this isotropic scatterer. In
vacuum tl is always negative, so the axial zero-projection triplet lies
below the singlet whenever b is nonzero.

Here is a sufficient test with the bridge. Suppose Dₐ ≥ G > 0,
the nonzero vₐ change sign only once in order of increasing gap and
Σv = 0. Define f(z) = (b(z)/z)/lim₀(b(z)/z). Pair positive with
negative weights proportionally to their product. Each inverse-denominator
difference has the same sign. Normalizing at zero yields a convex
combination of products Dₐ²Dᵦ²/[(Dₐ²+z²)(Dᵦ²+z²)]. Therefore
(1+(z/G)²)⁻² ≤ f ≤ 1. If η ≤ η₀ and x²η ≤ δ, then for h = ℏc/(rG),

    ∫₀∞ x² exp(−2x) f² t l dx
      ≤ −2 exp(−2)/[3(1+h²)⁴] + δ ∫₀∞ exp(−2x) P(q+η₀Q) dx.

Keep only the negative vacuum part on [0,1], use pq ≥ 2 there and
discard the negative term −pηQ everywhere. A negative right side
excludes singlet preference in this channel.

For the size bound no sign ordering is needed. With Σu ≤ U₀,
|b| ≤ 2zU₀/G². Set B = ℏc [2U₀/(4πε₀G)]² h²/(πr⁷).
In units of B the transverse and longitudinal coefficients are bounded
in magnitude by the integrals against exp(−2x) of

    x²pq + δ(Pq+pQ+η₀PQ),      x²p² + δ(2pP+η₀P²).

The level spread is at most twice the sum of the three absolute
coefficients. Integrate each monomial exactly with k!/2^(k+1).

**Scale test.** Take G = mₑc², U₀ = e²R²/3, r = 3.82 Å and
α_b = (2eℏ)²/[M(w²+z²)]. Use the [oxygen mass and formal charge](COLLECTIVE_PAIR.md)
and an independent [31–33 meV vibration scale](https://arxiv.org/pdf/1402.4680#page=4).
This is an illustrative isotropic oscillator. Its static η₀ ranges
from 15.87 to 17.99, but δ = η₀(wr/ℏc)² is below 6.48 × 10⁻⁸.
The signed integral is below −0.0902. The spin spread is below
1.61 × 10⁻²⁶ eV even without the sign-order assumption. These numbers
concern only the additional high-gap coupling. They cannot bound
conventional superexchange, magnetic interactions or electronic
screening in a solid.

Run `wvdm-sc virtual-exchange --distance-a 3.82`. The [output](../evaluation/virtual_exchange.json)
keeps the three sets of assumptions separate. The [tests](../tests/test_virtual_exchange.py)
construct explicit excited spaces, verify all four eigenvectors and
eigenvalues against full matrices, and check quadratures and exact
Coulomb differences. The [AI-assisted lattice calculation](https://github.com/openai/math/blob/main/preprints/The-first-lattice-correction-to-Blochs-law-October-5-2026/build/sections/01-introduction.tex)
starts from an existing spin interaction. We use no exchange constant
from that model. Related [spin-orbit-mediated dispersion](https://arxiv.org/abs/0709.3521)
uses additional electron dynamics. A WvdM-specific prediction still
requires its own transition currents and their coupling to mobile charge.
