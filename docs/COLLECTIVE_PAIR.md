# Can a shared oxygen motion bind and transport a d-wave pair?

**A conditional positive result and a missing microscopic step.** A shared
oscillator that changes horizontal and vertical hoppings in opposite directions
can bind a mobile singlet on an auxiliary square lattice. For zero neighbor
repulsion its zero-momentum d state lies below two separated electrons for
Λ/t above approximately **0.80844**. Λ is the induced bond coefficient.
The WvdM magnetic and electric dipole tests below do not supply this Λ.
There is no new material energy or transition in the registry.
See the [four-oxygen follow-up](FOUR_OXYGEN.md) for the signed derivatives
and the [finite-frequency test](FINITE_PAIR.md) for the cancellation when
double occupancy is forbidden even between the two hops.

The three calculations use different degrees of freedom. A four-Cu square
tests charge and spin interactions, a central Cu with four oxygen neighbors
tests a possible internal response, and an infinite lattice tests a specified
hopping mechanism. Results from one geometry are never added to another.
KV01–26 identify the conditional derivations in the shared formula library.

## 1. Currents and magnetic orientations

[Williamson and van der Mark, Eqs. 6–12](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf#page=14)
match the equatorial fields at an assumed radius. Set the charge magnitude
to e. With a₀ = 1 + α_EM/(2π) and R = a₀ℏ/(2mₑc), their prescription gives
μ = ecR = a₀μB, where μB = eℏ/(2mₑ). A literal circular charge current
ec/(2πR) times area πR² gives half this value. KV01 keeps the prescription
and reports the ring check separately. Field matching does not determine
a conserved microscopic current distribution. The same leading correction
to the magnetic moment also occurs in conventional electrodynamics, as the
authors note in Eq. 13. We compare μB as a scale, without adding a second
dipole to the electron.

For two fixed nonoverlapping point moments with separation r and unit
direction n, KV02 uses the vacuum interaction tensor

    Hdd = μ₀ μ² σ₁ᵀ(I − 3nnᵀ) σ₂ / (4πr³).

It follows from the curl of A(r) = μ₀ m × r/(4πr³) and the second moment's
energy −m₂·B₁. At 3.82 Å parallel axial and parallel transverse orientations
give −1.93 and +0.965 μeV. Independently assume ordinary spin one-half and
m = −μσ. A singlet has ⟨σ₁ᵢσ₂ⱼ⟩ = −δᵢⱼ, so the traceless interaction
**vanishes in the singlet** for any orientation. Neither the contact
interaction nor electronic exchange is part of this separated-dipole test.

## 2. A moving ionic charge and dynamical screening

Use four oxygen sites at the midpoints of the sides of one Cu rectangle,
raised by height h. Hold the Cu sites fixed. Give each oxygen one vertical
displacement uₐ, formal charge Q = −2e and the [neutral ¹⁶O mass](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=O)
15.99491461957 u as an ionic mass approximation. Effective charges, eigenvectors
and the electronic dielectric response remain unknown. These are point-source
controls. The magnetic field couples to a **moving** ionic charge via Q A·v.
The model retains terms linear in displacement or velocity. It omits propagation
delay, finite charge profiles, equilibrium orbital response and terms such as
u × u̇ from [elliptical ionic motion](https://arxiv.org/abs/1812.05379).

Let rᵢₐ point from electron site i to ion a and ẑ be the layer normal. The
electric force and spin-dependent momentum coefficients in SI are

    fᵢₐ = −e Q rᵢₐ,z / (4πε₀ |rᵢₐ|³),
    bᵢₐ = −Q μ₀ μ (rᵢₐ × ẑ) / (4π |rᵢₐ|³).

The first multiplies number density and u, the second multiplies spin and u̇.
For independent sources F and B summed over sites the real-time Lagrangian is

    L = M u̇²/2 − uᵀKu/2 + Fᵀu + Bᵀu̇.

Take real positive definite K after removal of translations. The imaginary-time
source is −Fᵀu − iBᵀ∂τu. Integrating by parts gives opposite signs of the
frequency term at ±ν. Completing the square with D = (K + Mν²I)⁻¹ gives
−F†DF/2 + ν² B†DB/2 in the even part. The mixed term contains a single
spin operator and vanishes between singlets. This is a two-vertex projection.
For one oscillator the Hamiltonian contains **(p−B)²/(2M)**. Its B² term
is essential. At zero temperature the momentum matrix element squared is
Mℏω/2. The Fourier transform of exp(−ω|τ|) is 2ω/(ω²+ν²), so momentum
exchange cancels the static B² term exactly. See also [minimal coupling
of oscillators](https://arxiv.org/abs/1203.6804). KV03–05 and KV23 give
the cross terms after removing the two independent self energies,

    Rₗ = wₗ²/(wₗ²+z²),   z = ℏν,   wₗ = ℏ√(Kₗ/M),
    Vdensity = −Σₗ f₁ₗ f₂ₗ Rₗ/Kₗ,
    Vspin,singlet = −Σₗ (b₁ₗ·b₂ₗ)(1−Rₗ)/M.

Here l labels orthonormal displacement modes and the forces and momenta
are projected onto those modes. The signed spin term can be attractive
at nonzero transfer. Its static limit is zero. These expressions give
ionic contributions to the interaction. Computing a material kernel also
requires a screened electronic interaction with the same ionic processes
excluded to avoid double counting.

### Bounds without invented springs

For the spin term G = O diag(1−Rₗ) Oᵀ is a positive contraction. With
bᵢ an oxygen-by-spin matrix, bound −tr(b₁ᵀG b₂)/M by diagonalizing
−(b₁b₂ᵀ+b₂b₁ᵀ)/(2M). The diagonal of G in that basis is between zero
and one. Sum negative and positive eigenvalues separately for an enclosure
(KV06). The endpoints allow arbitrary projectors. Physical modes can be
more restrictive. The looser absolute bound is ‖b₁‖F ‖b₂‖F/M.

| Geometry and bond | Spin interval in 10⁻¹⁵ eV, rounded outward | Minimum peak shift to cancel bare repulsion |
|---|---:|---:|
| [Tetragonal La₂CuO₄](LCO_BRIDGE.md), either axis | [−9.66, 22.12] | No linear vertical force |
| [Example YBa₂Cu₃O₇](../examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif), a | [−8.60, 20.36] | 1.64 Å |
| Same example, b | [−9.08, 19.88] | 1.61 Å |

KV07 uses a = b = 3.82 Å and h = 0 for the first control, a = 3.82 Å,
b = 3.89 Å and h = 0.26864 Å for the second. For an alternating vertical
motion (+,−,+,−)/2 around the latter rectangle, the a and b spin coefficients
before multiplication by 1−R are +1.81 and −1.81 in 10⁻¹⁶ eV.
The mode basis is illustrative. The enclosure holds for every stable K
in this four-coordinate space. Under the low-frequency approximation,
the moment prescription changes all such spin coefficients relative to μB
by the common factor a₀². Both sources preserve site occupations. Their
diagonal edge energies have the same expectation in equal-weight s and d
trial states, even if different edges have different energies.

For the displacement check (KV20), let u₂ = K⁻¹f₂. Cancelling the bare
cost W = e²/(4πε₀r) requires f₁ᵀu₂ ≥ W, hence max |u₂ₐ| ≥ W/Σₐ|f₁ₐ|.
The required displacement is comparable to a Cu–O distance. A linearized
calculation there is unreliable. Electronic screening of W and both
vertices could change this test. The last column is a necessary scale
in the unscreened calculation, with no estimate of actual displacements.

## 3. Can a fast internal mode strengthen a shared bond interaction?

Now center the four oxygen sites on **one** Cu, at (±a/2,0,h) and
(0,±b/2,h). The horizontal field increments cancel for either pair of
opposite neighbors moving together. Differentiating the vertical Coulomb
field gives one neighbor's slope

    l(d) = −Q [(d/2)² − 2h²] / [4πε₀ ((d/2)²+h²)^(5/2)].

For displacements u times the alternating unit vector the incremental field
is L u with L = l(a)−l(b). For the uniform vector L = l(a)+l(b). This
difference cancels **exactly** for the alternating motion of a square
with equal heights. The result only concerns dipolar coupling to the
center. Gradients across the orbital can remain nonzero.

Allow an extra polarizable core in a fixed background with zero equilibrium
dipole. Retain only the incremental linear electric vertex −p L u. In the
same coordinate include −g u D_bond, where g is an independent hopping
derivative. Eliminate the core dipole and then the oscillator. For a positive
harmonic response after subtracting translation, KV24–26 give

    δK(iν) = αint(iν)L²,
    Λ(iν) = g² / [2(K + Mν² − δK(iν))].

This explicitly couples the core to the phonon-mediated pairing vertex.
K must exclude the core response being added. If g vanishes the correction
cannot generate this hopping vertex. Use the [conditional oscillator budget](DIRECT_PAIR.md)
and gaps at least ℏΩ₀ = mₑc² only as a bound. Then
δK ≤ Dmax(ν) = e² L²/[mₑ(Ω₀²+ν²)]. For K > Dmax(0) the relative increase
at nonzero g is bounded by Dmax/(K+Mν²−Dmax). Failure of that sufficient
stability test leaves the bound unavailable.

| Geometry | Uniform δK ceiling (eV/Å²) | Alternating δK ceiling (eV/Å²) |
|---|---:|---:|
| Tetragonal La₂CuO₄ | 2.00 × 10⁻⁹ | 0 |
| Example YBa₂Cu₃O₇ | 1.59 × 10⁻⁹ | 1.05 × 10⁻¹² |

Ceilings are rounded upward. The actual modes, residual spectral weight
and charge profile are unknown. These numbers do not bound arbitrary
soft cores. The [single-oxygen La₂CuO₄ scans](LCO_BRIDGE.md) concern a
different coordinate and even disagree on the sign of its stiffness.
They cannot supply this K. Reflection symmetry forbids a linear scalar
hopping change in the ideal flat control. Buckling permits a linear change. The [four-oxygen scan](FOUR_OXYGEN.md)
now estimates its magnitude for a specified cluster. The [YBCO averaged spectrum](YBCO_SPECTRUM.md)
cannot supply the missing spatial vertices either.

## 4. A local test of charged motion

Consider singly occupied neighboring sites on a square. Label the four
edges cyclically. The spin singlet on edge ij has spatial state
(|ij⟩+|ji⟩)/√2. Let T be a one-electron hopping matrix with real edge
weights and directed [Peierls phases](PAIRING_CHANNELS.md#5-a-positive-control-with-mobile-pairs).
For two particles D_bond = T⊗I + I⊗T. In the independent instantaneous
model −Λ D_bond², removing both one-particle terms leaves −2Λ T⊗T.
Project onto the four edge states **after** multiplying. With weights
(x,y,x,y) and zero phases the uniform and alternating edge vectors have
energies −2Λ(x+y)² and −2Λ(x−y)². Opposite edges connect by moving
both electrons across the other two links. For example the 0 to 2
amplitude is −2Λ y² exp[i(φ₁−φ₃)]. When both forward hops see the
same phase this carries twice the single-electron phase.

| Motion | s energy / Λ | d energy / Λ | Opposite-edge transfer / Λ |
|---|---:|---:|---:|
| Independent equivalent edges, linear | −2 | −2 | 0 |
| Uniform shared, linear | −2 | 0 | −1/2 |
| Alternating shared, linear | 0 | −2 | −1/2 |
| Alternating shared, quadratic | −1/2 | 0 | −1/8 |

KV08–11 use the [harmonic bond conventions](BRIDGE_RESPONSE.md).
For a linear derivative g and unit displacement vector e, use weights eᵢ
and Λ = g²R(w,z)/(2K) in the two-vertex kernel. For hopping curvature H,
use eᵢ² and Λ = (Hs/2)² R(2w,z)/w with variance s = w/(2K).
The latter loses the relative sign of the oxygen motion. The first-order
shift is a single-electron term. The table compares dimensionless matrix
elements. Λ differs between rows. A complete degenerate basis of linear
modes reproduces the independent result by orthogonality. Selecting just
one collective mode therefore requires physical evidence about its weight.
In orthorhombic geometry s and d here denote trial patterns. They need
not be distinct symmetry sectors.

## 5. Separating binding from the single-electron gain

The [infinite-lattice derivation](STAR_PAIR.md) extends the alternating
hopping test to a separate model with one auxiliary coordinate per Cu.
It includes both one-body terms, bond repulsion and motion between cells.
It makes no identification of a local coordinate with an entire crystal's
zone-center oscillator. Compare [bond-mediated bipolarons](https://arxiv.org/abs/2203.07380)
and [buckling and d-wave pairing](https://arxiv.org/abs/cond-mat/9710266)
for related mechanisms. Neither supplies a fitted coupling here.

A decisive material test requires a matrix of **signed hopping derivatives**
for horizontal and vertical bonds, a mass-normalized dispersive force
matrix and a matched screened repulsion. The first diagnostic is the
cross correlation of the two signed derivatives through the inverse
dynamical matrix. Check the two-vertex, frequency-dependent interaction
before taking any fast-mode limit. A second independent calculation of
the core current and its field gradients would be needed to identify
a WvdM-specific part.

## Reproduce

```sh
wvdm-sc collective-pair --a-angstrom 3.82 --b-angstrom 3.89 --height-angstrom 0.26864
OPENBLAS_NUM_THREADS=1 python -m scripts.check_collective_pair > collective.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_collective.py
```

The [archive](../data/collective_pair.json) records both geometries, input
hashes and dimensionless convergence tests. The CLI permits other explicit
rectangular examples. The lattice test remains square in every run.
