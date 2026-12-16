# Can field overlap select a d-wave pair?

The field model constrains a charge cost and a separated magnetic
interaction. I find no value of the spin exchange on a Cu bond from those
constraints alone. With **additional fermionic dynamics** there is a
precise route to a sign change on rotation. It survives several tests
even when two holes cost more together than apart.

## Which exchange does the electron model supply?

[Williamson, pp. 2–3](https://quicycle.com/wp-content/uploads/2020/05/mendel_JGW-copy.pdf#page=2)
invokes the spin-statistics theorem and then proposes a mechanism for
exclusion using superposed fields. A rotation of one object by 2π and
an interchange of two objects act on different configuration spaces.
A double cover alone supplies no matrix element between states with the
spins exchanged. We can test the energy argument without assuming that
the toroidal field is a stable solution.

**EX01, EM04.** For prescribed finite-energy real fields in vacuum the
extra Maxwell energy on superposition is

    ∫ (ε₀ E₁·E₂ + B₁·B₂/μ₀) d³r.

This also holds after averaging both sides over the same time interval.
The absolute value is bounded by twice the geometric mean of the two
individual energies by Cauchy–Schwarz. Let U = Uₑ + Uᵦ be the energy
of one field, split into electric and magnetic parts. In the fully
coincident, phase-aligned example the two electric profiles are identical.
The parallel case has total energy 4U. Reversing only the second magnetic
profile gives 4Uₑ. Relative to separate objects the changes are
2(Uₑ + Uᵦ) and 2(Uₑ − Uᵦ). Equal partition gives **zero gain** in the
second case. A periodic field needs a relative phase and a profile at
finite separation. Source work and possible confinement energy are
absent from this field-only calculation.

**EX02.** Even if the two changes could be used as quantum expectations
a + b and a − b, two operators on distinct spin spaces give those numbers.

| Operator | ↑↑ expectation | ↑↓ expectation | ↑↓ to ↓↑ matrix element | Singlet |
| --- | ---: | ---: | ---: | ---: |
| aI + b σ₁z σ₂z | a+b | a−b | 0 | a−b |
| aI + b σ₁·σ₂ | a+b | a−b | 2b | a−3b |

The first fixes an axis. Imposing full spin rotation invariance and
excluding other degrees of freedom selects the second. This is an
extra condition. Opposite product spins contain equal singlet and
triplet probabilities. Equating their energy with the singlet loses
the off-diagonal information.

**EX15, EM03.** There is a further consistency test. Suppose both
collinear results are the *entire* energy above vacuum, in the same
fixed spatial configuration with all four spin states accessible.
In a rotationally invariant spin model the triplet then has energy
4U and the singlet has energy 8Uₑ − 4U = 4(Uₑ − Uᵦ). At equal partition
this would assign zero total field energy to a charged singlet.
Positive Maxwell energy could vanish only if both fields vanished
almost everywhere, incompatible with nonzero net charge by Gauss's law.
This rules out that particular identification. It leaves room for
additional energy terms, deformation, a different spin space or
anisotropy. In a single fermion orbital the parallel state is already
forbidden, so its alleged cost cannot fix the allowed double occupancy.

### The electrostatic part that can be carried over

**EX10.** For two localized static charge profiles of equal charge
write Gᵢⱼ = ∫ρᵢ φⱼ. Integrating Gauss's law by parts with zero boundary
term gives Gᵢⱼ = ε₀∫Eᵢ·Eⱼ. With the same individual self energies
subtracted in each configuration, the mean cost of moving from one
charge per site to either double occupancy is

    D = (Gᵢᵢ + Gⱼⱼ)/2 − Gᵢⱼ = (ε₀/2)∫|Eᵢ − Eⱼ|² ≥ 0.

This constrains a density penalty without a fitted radius. It holds
for any such frozen Maxwell charge distribution. In a positive Coulomb
metric the same squared difference holds for orbital densities. The
[expanded Y/Ba calculation](YBCO_CAGE.md) supplies explicit numerical
examples using conventional orbitals. A fixed total charge or moment
cannot specify those densities, their transition densities, their
hopping or the dynamical response of surrounding ions and electrons.

### A quantitative limit on the magnetic explanation

**EX09, KV01–02.** Use the external moment matching prescription of
[Williamson and van der Mark, Eqs. 6–12](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf#page=14)
as a hypothesis, μ = F μB, F = 1 + α/(2π). For two separated point
moments the tensor I − 3nnᵀ has eigenvalues 1, 1, −2. Its trace vanishes,
so the singlet has zero first-order expectation. For a bound on *any*
spin sector, extend σ by zero on empty or doubly occupied sites.
Each pair has operator norm at most 4Cᵢⱼ with
Cᵢⱼ = μ₀ μB²/(4πrᵢⱼ³). The variational bound on a ground energy
shift from replacing μB by F μB is 4(F²−1)ΣCᵢⱼ. The binding difference
below has absolute coefficients summing to four.

On the open 3.82 Å square (KV07), including both diagonals, adding all
Bohr dipoles can change that difference by at most 7.253 × 10⁻⁵ eV.
The further change from matching is at most **1.686 × 10⁻⁷ eV**.
Neither can reverse the signs in the four-site FC16 rows below. These
bounds do not cover overlap, contact, exchange mediated by hopping,
an unknown internal mode or a bulk lattice. The matching prescription
alone would also fail to identify the microscopic origin of the moment.

## How the sign change arises with additional assumptions

**EX03–05.** Assume orthonormal spatial orbitals, canonical fermion
anticommutation and a spin-independent Hamiltonian. Order all up-spin
creation operators before all down-spin ones. For orbitals i,j, define
V = (ii|jj), K = (ij|ji) ≥ 0 for a positive Coulomb metric. At fixed
single occupancy the spatially symmetric singlet costs V + K, the
triplet V − K in addition to the same one-body energy. Thus direct
exchange contributes **−2K** to J = E_triplet − E_singlet.

Hopping admixes double occupancy into the singlet. A triplet cannot
make that excursion in a single orbital per site. For equivalent sites
with hopping −t, on-site U and intersite V alone, the energy matrix of
the singly occupied singlet and symmetric doubly occupied combination
relative to the triplet is

    [  0     −2t  ]
    [ −2t    U−V  ].

Hence J = [√((U−V)² + 16t²) − (U−V)]/2. For U > V and small
|t|/(U−V), the leading term is 4t²/(U−V), with error of order
t⁴/(U−V)³. On a uniform regular lattice with an isolated singly
occupied manifold, a second hop restoring that manifold must reverse
the first bond. The second-order term lowers each bond singlet by
this leading J. The full numerical calculations below keep double
occupancy and never add this perturbative interaction a second time.

**EX06.** Label the four corners 0,1,2,3 cyclically, with 01 horizontal.
Use singlet creation P†ᵢⱼ = (c†ᵢ↑ c†ⱼ↓ − c†ᵢ↓ c†ⱼ↑)/√2.
In the singly occupied square write

    A = P†₀₁ P†₂₃ |vac⟩,    B = P†₀₃ P†₁₂ |vac⟩.
    H = −J Σ P†ᵢⱼ Pᵢⱼ = J [(S₀+S₂)·(S₁+S₃) − 1].

The fermionic reordering sign gives ⟨A|B⟩ = −1/2. Projecting each
bond gives HA = −J(2A−B) and HB = −J(2B−A). Thus (A−B)/√3 has
energy −3J and A+B has energy −J. The two diagonal spins each combine
to 0 or 1. Their dot product is minimal at −2 only when both have
spin 1 and the total spin is zero. This proves ground-state uniqueness
for J > 0 in the projected problem. A quarter turn swaps A and B.
The lower state changes sign and is even under the axial mirrors.

For two remaining electrons in the connected square with negative
hopping, the opposite-spin spatial ground state can be taken strictly
positive. Taking absolute values never raises its energy, and a zero
coefficient would force all its neighbors to vanish by the eigenvalue
equation. Two independent ground states could be combined to give
such a zero. Uniqueness gives a fully symmetric spatial state. The
matrix element to this state cancels for the uniform bond sum and
adds for the horizontal-minus-vertical sum. This explains a **d-wave
pair removal channel**. It does not assert an energy gain from binding
holes, or extend the spin-only Hamiltonian to doped states.

## A direct check with mobile electrons

EX07–08 use the full density Hamiltonian with one hopping −t per
undirected bond and its reverse, U per double occupancy and V nᵢnⱼ
per bond. For N sites compare two identical isolated clusters with two
holes on one or one on each.

    Δ = 2E(N−1) − E(N) − E(N−2).

Positive Δ favors putting the holes together. Separately, remove a
singlet with P = Σηᵢⱼ Pᵢⱼ/√(number of bonds), where η is +1 on x
bonds and +1 (extended s) or −1 (d) on y bonds. Report the squared
matrix element summed over the entire final ground manifold and averaged
over the initial ground manifold at minimum |Sz|. This sector contains
a representative of every total spin multiplet. Projecting onto all final
states gives the total spectral weight. These weights need not sum to one.
The result compares these two nearest-neighbor form factors only.

The [plaquette calculation of Rey et al., Eq. 3](https://arxiv.org/pdf/0806.0166#page=2)
provides a sign and normalization check. With V = 0 the computed Δ/t is
0, +0.01800, +0.03714, +0.01698 and −0.12112 at U/t = 0, 1, 2, 4
and 8 respectively. This brackets their sign change near 4.58.
The noninteracting ground space is degenerate. Even its averaged
d weight of 0.25 at Δ = 0 cautions against identifying a transition
matrix element with attraction.

The independent inputs in FC16 and EX14 come from
[Hirayama et al., Table VI](https://arxiv.org/pdf/1708.07498#page=21)
for a one-band La₂CuO₄ Hamiltonian. Use t = 0.482, U = 4.995 and
V = 1.109 eV. The U-only control omits V. On ten sites a separate
test adds both the +0.073 eV diagonal one-body matrix element and
0.765 eV diagonal density interaction. More distant terms, frequency
dependence, interlayer coupling and other bands are omitted. No
superconducting observable enters these calculations.

| Sites and terms | Mean nearest ⟨Sᵢ·Sⱼ⟩ | Δ (eV) | Ground d weight | First d peak (eV) | First extended s peak (eV) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4, U | −0.4726 | −0.0938 | 0.6193 | 0 | 1.5135 |
| 4, U,V | −0.4606 | −0.6392 | 0.5211 | 0 | 2.1298 |
| 8, U | −0.3446 | −0.0472 | <10⁻²⁰ | 0.2455 | 2.7793 |
| 8, U,V | −0.3369 | −0.4801 | <10⁻²⁰ | 0.4494 | 3.5482 |
| 10, U,V | −0.3061 | −0.3362 | 0.1367 | 0 | unresolved |
| 10, U,V and diagonals | −0.3037 | −0.7415 | 0.1348 | 0 | unresolved |

Extended s ground weight is below 10⁻²⁰ throughout. Peak energies are
relative to the **two-hole ground state**. They are neither absolute
removal energies nor superconducting gaps. The eight-site ground state
with two holes is dark to both forms, even though d has a lower first
visible excitation. The difference among the clusters is a large
finite-size effect. No inference about the bulk sign of Δ follows.

### Why does the eight-site ground weight vanish?

EX16–21 distinguish spin, translation, point group and matrix element
tests. In the minimum spin-projection basis m ≥ 0, diagonalize
m(m+1)I + (S⁺G)†(S⁺G) for each orthonormal ground basis G. This is
S² in units of ℏ². The two terms of a singlet cancel on applying a total
spin raising or lowering commutator. The singlet operator preserves S.

On the eight-site torus the two site translations X and Y commute,
have order four and satisfy X²Y² = I. Fourier projection of the sixteen
traces tr(G†XᵃYᵇG)/16 gives the multiplicity at each momentum in
units of π/2. At zero momentum of a tetragonal cluster, project further
onto the one-dimensional representations with quarter-turn eigenvalue
r and axial mirror eigenvalue m' using
(I + m'M) Σₐ₌₀³(rR)ᵃ/8, with R the rotation and M the mirror.
The eigenvalues are signs. Rotating every local x²−y² orbital gives
a common factor (−1)ᴺ which is one in both even sectors. Every
permutation includes its determinant sign.

* With V, the initial state has S = 0 and momentum zero. All six final
  ground multiplets have S = 1 and nonzero momentum. Either selection
  rule forbids the uniform singlet removal.
* With U only, both ends have S = 0. Of four final ground states three
  have momentum zero. Two belong to A₁ and one to B₂. The initial
  state has A₁ symmetry, so the absence of B₁ at zero momentum rules
  out the dₓ²₋ᵧ² transition. Extended s is symmetry allowed. The sum of
  the individual nearest-bond ground weights is below 10⁻²⁰. Even
  relaxing the relative signs of the bonds cannot recover appreciable
  weight in that subspace. Point symmetry alone does not explain this
  extra suppression.

### Numerical controls and reproduction

The open four-site square has four bonds. The periodic eight-site square
uses translations (2,2) and (2,−2) in lattice units. Its coordinates
(u,v) = (x+y,x−y) modulo four have equal parity. Every site connects to
all four sites of the opposite sublattice. This special connectivity
and its degeneracies motivate checking another torus. EX11 partitions
the eight-site determinant basis into signed translation orbits. The
translations by two in u and v are commuting involutions. Applying
(I ± A)(I ± B)/4 to one representative per orbit and normalizing the
nonzero results gives four complete blocks, including short orbits.
The test suite checks completeness and compares energies to independent
unblocked sparse diagonalizations.

EX12 uses real symmetric dense diagonalization of each block. The
analysis checks the invariant subspaces, ground orthogonality, residuals
and separation to the next level. The numerical energy resolution is
4096 machine epsilons times max(1, maximum absolute row sum) in the
input units. The final spectrum is complete for four, five and eight
sites. Sum squared amplitudes within each numerical multiplet and
check the sum against the norm of the removed state. Resolve the first
weight above 4096 machine epsilons times max(1, total weight) and
require the same peak at 16 times this tolerance. An unresolved peak
is left null. Small residuals measure arithmetic consistency, with no
bound on the material approximation.

EX14 uses ten sites modulo (3,1) and (−1,3). In coordinates x−3y
modulo ten the positive x and y steps are 1 and −3. The two diagonals
are −2 and 4. Each bond is counted once. This torus preserves a quarter
turn but lacks the full axial mirror symmetry. The name d here specifies
the measured bond form. Sparse Lanczos runs use 12 and 20 roots,
Krylov dimensions 48 and 80, and independent random starts (seeds
0 and 1). The ground multiplicities in the three sectors are 1, 4 and
5 for both truncations and both runs. Energies and ground weights agree
within 10⁻⁹ in input units. Repeated convergence cannot prove every
degenerate vector was found. Only ground and integrated weights were
computed for this size. No first excited peak is assigned.

From the checkout, run

```sh
export OPENBLAS_NUM_THREADS=1
wvdm-sc exchange
python -m scripts.check_ten_sites > ten.jsonl
python -m scripts.check_exchange > replay.json
```

The CLI covers the open square and eight-site controls. The replay
reads the signed scan and ten-site runs in the [archive](../data/exchange.json),
checks the repeats and rebuilds the other controls. See the
[Y/Ba protocol](YBCO_CAGE.md) to regenerate all inputs. The
[OpenAI mathematical results index](https://github.com/openai/math/blob/main/overview.tex)
was checked for relevant techniques. I found no result there giving
the needed two-electron exchange operator. The finite-space proofs and
tests above are self-contained.

The next theoretical input would be a normalized, antisymmetrized
two-electron state and its Hamiltonian at finite separation, with a
conserved current and an energy accounting for the sources. Fix the
diagonal and spin-flip matrix elements in the same orbital basis, then
subtract the matched conventional contribution before testing a new
term. A free multiplier on J would obscure that comparison.

## Can a sign-changing exchange vibration create the preference?

EX22–24 give an all-frequency check within the singly occupied square's
two singlets. Denote the four bond singlet projectors by Qᵢⱼ. Define
T as their sum and X = Q₀₁ + Q₂₃ − Q₁₂ − Q₃₀. In the ordered basis
d = (A−B)/√3, s = A+B,

    T = 2I + σz,    X = √3 σx,    X² = 3I.

Indeed the horizontal sum maps A to 2A and B to −A. The vertical
sum interchanges the roles. In the distinct two-electron space spanned
by single bonds in vacuum, those bond states are orthogonal. X there
is diagonal with signs ±1 and its square is again a scalar.

Couple the four-spin singlets to one oscillator with coordinate u,
momentum p, positive mass M and positive stiffness K. Assume a linear
exchange modulation of opposite sign on the two axes.

    H = p²/(2M) + Ku²/2 − JT − juX.

At J = 0 the X eigenstates see oscillators translated by ±√3 j/K.
Their energies fall by exactly 3j²/(2K) and remain degenerate. At
finite J the same quantity bounds the lowering of the ground energy
relative to j = 0. The shifted oscillator is bounded below by its
zero-point energy minus that amount, while −JT retains its own lower
bound. The uncoupled product has zero mean displacement and gives
the reverse variational comparison. No instantaneous approximation
or phonon number cutoff is needed.

For J > 0 there is a stronger statement. **The electronic d weight in
the coupled ground state exceeds one half for any finite j.** In the
X eigenbasis (d ± s)/√2 the off-diagonal Hamiltonian is the negative
constant −J. The real diagonal potentials grow quadratically at infinity.
A minimizing state exists since bounded energy controls the derivative
norm and the second moment, giving local compactness and uniformly small
tails. Taking absolute values of the two real components does not raise
the kinetic or potential energy and cannot raise the off-diagonal term.
The resulting nonnegative minimizer solves the coupled second-order
equations. At a zero of either component, its derivative must vanish
and its second derivative must be nonnegative. The equation forces that
second derivative to be a negative constant times the other component.
Both components and both derivatives would vanish, contradicting
uniqueness of the initial-value problem for the normalized solution.

Thus both components are strictly positive. A second independent real
ground state would allow a linear combination with a zero, which the
same argument excludes. With normalized components ψ₊, ψ₋ the d weight
is 1/2 + ∫ψ₊ψ₋ du. It equals one only when the components coincide,
impossible for j ≠ 0 by subtraction of the two equations. This shows
which term selects the sign within this restricted problem. It gives
no ground-state ordering relative to other total spins or doped sectors.
The [Y/Ba displacement test](YBCO_CAGE.md) checks the sizes and signs
of the two slopes and the limits of transferring them to this square.
