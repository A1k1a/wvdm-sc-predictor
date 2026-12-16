# Two carriers with slow quantum phonons

**A positive energy test survives slow phonons and repulsion in two
auxiliary models.** It uses a translation-invariant electron pair
entangled with coherent phonon states and a separate lower bound for one
dressed electron. It includes all phonon numbers. It provides no
material binding energy, mobility or transition temperature.

There are two important limits to the result. The trial distortions
required by the [YBCO scale check](#length-check) exceed the displacement
range of the cluster calculations. In the shared-bond model a fully
symmetric trial state always does at least as well as the d state.

## Which oscillator moves?

Use the square lattice, two spin species and positive energy units
of [FC09](FINITE_PAIR.md). Take hopping t ≥ 0, onsite and nearest-neighbor
costs U,V ≥ 0, phonon energy w > 0 and coupling Λ > 0. Count every
undirected edge once. With Bᵢⱼ the spin-summed two-way hop, use

    H = −t Σedges Bᵢⱼ + U Pdouble + V Pneighbor
        + Σp [w aₚ†aₚ − √(Λw)(aₚ+aₚ†) Dₚ].

* **Star** uses one oscillator per center i and Dᵢ = Σⱼ ηᵢⱼ Bᵢⱼ/2.
  Horizontal edges have η = +1 and vertical edges −1.
* **Bond** uses one oscillator per edge ij with Dᵢⱼ = Bᵢⱼ (SL16).
  A physical bridge has one displacement shared by both endpoints.
  All bond modes are retained and taken independent with identical w.
  See [bond Peierls theory](https://arxiv.org/abs/2308.01961) for related
  physics and a different treatment of the slow limit.

Independent stars cannot describe the kinetic energy of all shared
oxygen motions. Superpose the normalized star displacements X at every
Cu. The displacement on a positive-direction edge is
ηδ (Xᵢ+Xᵢ₊δ)/2. Summing both Fourier components in quadrature gives

    Γ(q) = 1 + (cos qx + cos qy)/2.                         (PL08)

The uniform mode has weight two. The checkerboard has weight zero.
These displacements do not span both independent bond polarizations.
A real dynamical matrix must supply the independent modes and their
frequencies. Both models here are controls.

## Lower bound for separated carriers

Work first on any even L×L torus with L ≥ 6. Use q = a+a†, so that
a†a = −∂²/∂q² + q²/4 − 1/2. For a normalized one-electron state let fᵢ(q)
be the amplitude at site i as a function of **all** oscillator coordinates.
At each q define

    pᵢ = |fᵢ|²,    Sᵢ = Σⱼ adjacent to i pⱼ,
    dᵢ = Re[fᵢ* Σⱼ ηᵢⱼ fⱼ],    sᵢ = Re[fᵢ* Σⱼ fⱼ].

The wavefunction may be entangled. Integrating Σpᵢ over q gives one.
First consider stars (SL01–04). In each fⱼ retain the oscillator number
operators within Manhattan distance two of j. Every discarded number
operator is positive semidefinite. Dropping the remaining positive kinetic
terms in the oscillator coordinates costs a total zero-point subtraction
of 13w/2 per electron, independent of volume. Let ρᵢ be the sum of pⱼ in
that ball around i. Completing each square gives

    w ρᵢ qᵢ²/4 − √(Λw) qᵢ dᵢ ≥ −Λ dᵢ²/ρᵢ.

A term with zero denominator has zero numerator and contributes zero.
The horizontal and vertical sums each have two terms. The parallelogram
identity and Cauchy–Schwarz give sᵢ²+dᵢ² ≤ 4pᵢSᵢ. For each directed edge
i→j, the two neighbor sets are disjoint and inside the ball about i.
Thus ρᵢ ≥ Sᵢ+Sⱼ. For pᵢpⱼ > 0 use

    1/(Sᵢ+Sⱼ) ≤ (1/Sᵢ + 1/Sⱼ)/4.

Summing over directed edges gives Σ pᵢ Sᵢ/ρᵢ ≤ Σ pᵢ/2. Consequently

    Σ (sᵢ²+dᵢ²)/ρᵢ ≤ 2 Σ pᵢ.

Let y be the integral of Σsᵢ. The adjacency operator has norm four, so
|y| ≤ 4. Since Σρᵢ = 13 Σpᵢ, the integrated sᵢ²/ρᵢ sum is at least y²/13.
The hopping energy is −ty. Minimization on this interval gives

    x = min(4, 13t/(2Λ)),
    E₁ ≥ −2Λ − 13w/2 − tx + Λx²/13.

The independent [completion of the oscillator squares](FINITE_PAIR.md)
also gives E₁ ≥ −max(Λ+4t,5Λ). Use the larger lower bound.

For bonds (SL17), retain each edge oscillator when the carrier is a
neighbor of either endpoint. The weight is ρᵢⱼ = Sᵢ+Sⱼ. Each site occurs
16 times. The source is 2 Re(fᵢ* fⱼ), with squared value at most 4pᵢpⱼ.
The same reciprocal inequality summed over **undirected** edges bounds
the integrated square divided by the weight by one. Keeping the hopping
bound −4t gives E₁ ≥ −4t−Λ−8w. Direct oscillator squares also give
E₁ ≥ −4t−4Λ since each single-particle Bᵢⱼ² projects onto the two endpoints.

All inequalities hold first on smooth rapidly decaying wavefunctions.
Linear oscillator coordinates are form bounded with arbitrarily small
relative bound against the quadratic potential on any finite torus.
The bounds extend by closure. Twice the stronger one-electron lower bound
is denoted E*. This is a bound on the energy of two independent polarons.

## Upper bound for the combined d sector

For center c and σ = ±1 take the real unit orbital

    b = (|c⟩ + σ v_c)/√2,      v_c = Σⱼ η_cj |j⟩/2.

Use b⊗b for the ordered up/down positions, a spatially symmetric singlet.
For each oscillator let Tₚ be the one-electron part of Dₚ. Its expectation
in the pair is hₚ = 2⟨b|Tₚ|b⟩. Use a normalized real coherent state with
amplitudes zₚ = √(Λ/w) hₚ. Completing the square minimizes the energy of
that product for fixed b. The star amplitudes h are 2σ at c and σ/2 on
each neighbor. For bonds the four incident amplitudes are σ η_cj.

Sum these electron–phonon products with weight σ over both signs and
**all** centers. Translation permutes the terms. Axis exchange flips σ
and, in the star representation, reverses the local normal coordinates.
Single-axis reflection preserves σ. The superposition has zero momentum
and total d symmetry (SL05–07, SL18). The electronic reduced state need
not be a pure d state.

For one coherent amplitude the number-n component is
exp(−z²/2) zⁿ/√(n!). The exponential series gives the overlap of two
clouds as exp(−‖z−z′‖²/2). Matrix elements of aₚ†aₚ and aₚ+aₚ† are
the overlap times zₚz′ₚ and zₚ+z′ₚ respectively. There is no phonon
occupation cutoff. For two components define rᵢ = bᵢb′ᵢ, R = Σrᵢ,
Jₚ = ⟨b|Tₚ|b′⟩ and let A be the nearest-neighbor adjacency matrix. After
factoring out the overlap and σσ′ the two kernels are

    N = R²,
    H = −2tR⟨b|A|b′⟩ + UΣrᵢ² + VΣdirected edges rᵢrⱼ
        + Λ[(h·h′)R² − 2R(h+h′)·J].

The hopping term changes sign when both σ reverse. This follows from
the staggered sublattice transformation of the two-electron state.
The other terms stay fixed. At center distances above two there is no
common electronic support and both kernels vanish. Fixing one center
leaves 13 relative shifts and four choices of signs. Divide the sum by
two for the signs. The following entries each multiply exp(−cΛ/w), with
c = ‖h−h′‖²/2. The last three columns multiply U, V and Λ in H.

| Model | c | N | U | V | Λ |
|---|---:|---:|---:|---:|---:|
| Star | 0 | 1 | 5/16 | 1/2 | −5 |
| Star | 3 | 1 | 1/2 | 1/2 | −37/4 |
| Star | 9/2 | 1/4 | 1/8 | 0 | −23/8 |
| Star | 19/4 | 1/16 | 1/16 | 0 | −47/64 |
| Star | 21/4 | −1/16 | −1/16 | 0 | 33/64 |
| Star | 11/2 | −1/4 | −1/8 | 0 | 17/8 |
| Star | 7 | 0 | −1/2 | 1/2 | 0 |
| Star | 10 | 0 | −5/16 | 1/2 | 0 |
| Bond | 0 | 1 | 5/16 | 1/2 | −4 |
| Bond | 3 | 1 | 1/2 | 1/2 | −7 |
| Bond | 5 | 0 | −1/2 | 1/2 | 0 |
| Bond | 8 | 0 | −5/16 | 1/2 | 0 |

The norm is at least one. In the star table each negative norm coefficient
pairs with an equal positive one at a smaller exponent. The table holds
on every stated torus. [Independent tests](../tests/test_slow_pair.py)
reconstruct the integer two-body matrices on 6×6 and 8×8 grids and compare
all rational coefficients including the vanishing bare hop (SL09, SL13, SL20).

## What the energy inequality establishes

If the quotient H/N is strictly below E*, the trial beats two independent
carriers by a volume-independent amount. This conclusion persists in the
separation energy comparison in the large-volume limit. It gives no proof
of an isolated spectral line, a mobile pair, thermodynamic stability or Tc.
In particular a d-sector excitation could involve a lower pair and a phonon.

In the slow limit at fixed Λ, the star quotient tends to
−5Λ+5U/16+V/2. The bond result has −4Λ in place of −5Λ. A strict margin
in this limit persists at sufficiently small positive w. At finite w we
enclose each exponential for x ≥ 0 by

    max(0, 1−x/m)^m ≤ exp(−x) ≤ (1+x/m)^(−m),    m = 32.

Both inequalities follow from exp(y) ≥ 1+y. The implementation uses
rational interval arithmetic on the shortest round-trip decimal strings
of the supplied numbers. It compares the upper endpoint of H/N with E*
before rounding displayed bounds outwards (SL08, SL10, SL12). The integer
m controls numerical enclosure only. An overlapping interval is unresolved.

For a synthetic regression take t = U = 1, V = 1/8 and w = 1/32.

| Model | Λ | E* | Trial quotient, rounded | Energy test |
|---|---:|---:|---:|---|
| Star | 1 | −9.94471 | −4.625 | Unresolved |
| Bond | 1 | −10.5 | −3.625 | Unresolved |
| Star | 4 | −18.03125 | −19.625 | Below separated carriers |
| Bond | 4 | −16.5 | −15.625 | Unresolved |
| Star | 8 | −33.21875 | −39.625 | Below separated carriers |
| Bond | 8 | −24.5 | −31.625 | Below separated carriers |

The previous three-state proof is inconclusive throughout this table.
Equal numerical Λ in the two models does not imply equal physical spectra.

**Symmetry caution (SL19).** In the bond model all off-diagonal entries
in the ordered-spin position and phonon-number basis are nonpositive.
Taking absolute values of a d trial state's coefficients cannot raise its
energy. The result is a translation-invariant fully symmetric singlet
because spatial operations only permute the bond labels. This argument
holds at finite total phonon cutoff and extends by taking the energy-form
limit. It rules out inferring preferential d binding from this example.

## Length check

Neither trial can explain the [four-oxygen example](FOUR_OXYGEN.md)
within its tested range by simply extending the local linear coupling.
A single zero-momentum electron with the phonon vacuum has energy −4t.
Hence beating two separated carriers requires energy below −8t.

For stars, adding eight times the norm column to the Λ column gives a
constant 3. All negative coefficients together have magnitude 151/64.
The remaining coefficients are nonnegative. Thus H/N > −8Λ for U,V ≥ 0,
requiring Λ > t. For bonds the ratio of the negative coupling contribution
to Λ in magnitude is (4+7y)/(1+y) < 11/2, with y = exp(−3Λ/w). This
requires Λ > 16t/11 (SL14, SL21).

Conditionally set Λ = g²/(2K) for a positive spring and keep the example
t and g fixed. In one star component the center coordinate displacement
has magnitude 4Λ/|g| and each oxygen moves half as far. In the bond
mapping assume identical per-bond slopes g. The oxygen displacement
again has magnitude 2Λ/|g|. These are component means, distinct from the
mean of a symmetry-restored superposition. For the refined YBCO example
the necessary amplitudes exceed 1.54 Å and 2.24 Å respectively (SL15,
SL22). The largest individual excursion checked was 0.04 Å. The same
problem persists across the step, basis and embedding checks. This tests
these specific localized trial states. It leaves small-displacement
pairing in more extended states open.

## Reproduction

```sh
wvdm-sc slow-pair --lattice star --t 1 --coupling 4 --phonon 0.03125 --onsite 1 --neighbor 0.125
wvdm-sc slow-pair --lattice bond --t 1 --coupling 8 --phonon 0.03125 --onsite 1 --neighbor 0.125
OPENBLAS_NUM_THREADS=1 python -m scripts.check_slow_pair > slow.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_slow_pair.py
```

See the [solver](../wvdm_sc/slow_pair.py) and [archive](../data/slow_pair.json).
The derivations use explicit operator bounds and finite sums. A review of
the [OpenAI mathematics catalog](https://github.com/openai/math) found
no proof there for these Hamiltonians. No result for a dilute continuum
gas or another spectral problem is assumed here.
