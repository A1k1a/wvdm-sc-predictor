# Can a microscopic field extend across a lattice?

A fixed charged ring assumes the answer to two different questions. Where
does the carrier store energy, and what acts as a source for a slowly
varying electric field? The answers can differ even for the same solution.

The [original paper, section 3](https://www.thesimpleuniverse.com/Articles/article-1997IsTheElectronAPhotonWithToroidalTopology.pdf#page=9)
estimates apparent charge from an external field. It does not prescribe
a uniformly charged wire. [Williamson, section 7, pp. 14–15](https://quicycle.com/wp-content/uploads/2020/05/LmIOP3-copy.pdf#page=14)
discusses expansion as a conjecture involving the pivot density and the
environment. We test the smooth free equations in that paper, with the
[signs and SI normalization given here](TWO_ELECTRONS.md). These tests do
not specify an internal boundary or a law for self-confinement.

## Two distinct length scales

WX01. Let X denote all four fields P, Q, E, B. In the free first-order
equations X_b(r,t) = X(r/b,t/b)/b² is another solution with similarly
scaled boundaries. At corresponding surfaces the electric flux is
invariant. Energy scales as 1/b because its density is quadratic and
volume grows by b³. The moment arm contributes one more power to field
angular momentum, which stays fixed. These statements require convergent
integrals. Scaling amplitude by b^(−3/2) instead preserves energy but
multiplies flux by √b and angular momentum by b. No finite charged solution
is assumed to exist. At a test length of 3.82 Å relative to ℏ/(2mₑc),
b is about 1,979. A uniform dilation at fixed flux retains about 0.05%
of the energy. A slowly varying envelope with an unchanged fast carrier
avoids this particular problem.

## A selection rule for the linear charge

WX02. With ∂₀ = ∂/(c∂t), take the divergence of the electric evolution
equation and use Gauss's law. For a conserved ordinary lattice source,
∂₀R + div J = 0, its terms cancel identically. The remaining equations are

    (∂₀² − Δ)P = 0
    ρ_P = −√ε₀ ∂₀P,       j_P = c√ε₀ grad P
    [(ΔE/ℏc)² − |q|²] P_ab(q) = 0.

The last equation assumes stationary transition fields obey the same
linear equation everywhere, with frequency ΔE/ℏ. Consider any periodic
band with directional speed bounded by v < c along straight segments.
For q = k′ − k + G, integrate along k to k′ + G. Periodicity gives
|ΔE| ≤ ℏv|q|, including reciprocal lattice transfers. For nonzero q the
matrix element of P vanishes. At q = 0 both derivatives vanish for regular
matrix elements. **This extra linear source supplies no intraband charge
or current.** The same calculation applies to Q without dual sources.

This says nothing against the ordinary charge already in R. It does rule
out deriving it again by this route. Inner boundaries, nontrivial matching
conditions, interband resonances and nonlinear mixing require separate
analysis. Free waves alone need not describe confined fields.

## A quadratic observable that really does spread

WX03–05. For unrestricted smooth free solutions, consider local,
homogeneous, real quadratic currents with constant coefficients, no
derivatives and proper rotation symmetry. The general density and flux
divided by c are

    (a E² + b B² + d P² + f Q²)/2 + g PQ + h E·B
    k E×B + l PE + m QB + n PB + o QE.

Match coefficients of the arbitrary spatial derivatives at the initial
time in the continuity equation. E·curl E forces h = 0. The two remaining
curls give a = b = k. The P gradient and divergence terms give a = l = d.
The Q terms give b = m = f. The mixed gradients force n = o = 0 and the
mixed divergences give g = 0. Only a common multiple of energy and its
flux survives this test. This uniqueness is confined to the stated class.
It supplies neither electric units nor a sign or a coupling to the lattice.

With Pauli matrices σ, write the same real fields as

    Z = (P + iQ) I + (E + iB)·σ
    (∂₀ + σ·grad) Z = 0
    U = tr(ZZ†)/4,    S/c = tr(σ ZZ†)/4 = E×B + PE + QB.

The Pauli product gives these identities and positivity gives |S| ≤ cU.
A positive frequency wave has amplitude 2 u_k w† with normalized columns,
σ·k u_k = K u_k, K = |k|. Take two such waves with a common w, equal
weight and equal K. For q = k − p define F = u_p†u_k and J = u_p†σu_k.
The eigenvalue equation gives q·J = 0. Projectors (I + σ·k/K)/2 and
Σ σᵢ A σᵢ = 2 tr(A) I − A give

    |F|² = 1 − q²/(4K²),     |J|² = 2 − |F|²
    U = 1 + Re[F exp(iq·r)]
    S/c = (p+k)/(2K) + Re[J exp(iq·r)].

These use unit mean energy density. Adding an equal-weight reversed copy
in an orthogonal column cancels the flux while preserving the profile.
The reversal of the left column is T u = i σ_y u*.

WX10–11. Set K = mₑc/ℏ solely as a carrier test and |q| = κ = 2π/a.
For a = 3.82 Å the energy contrast is about 0.999995. Taking w = T u_k
in each wave instead sets P = Q = 0 exactly. The overlap is then F²
and the contrast is still about 0.999990. For an independent longitudinal
check use real (P,E) = (1,k/K) cos(k·r − cKt), Q = B = 0. The two-wave
mean energy is 1 + (1 + p·k/K²) cos(q·r)/2. In all three cases the
cycle-averaged extra Gauss charge vanishes pointwise. The first two are
reconstructed directly at 8 and 32 samples per phase, enough to integrate
products of the first harmonics. Residuals use derivatives in units of K
and fields in the chosen energy units. These extended interference patterns
do not establish normalizable eigenstates of a crystal.

## Conditional two-electron calculation

WX06–08. As a separate hypothesis assign −e times the normalized energy
and corresponding flux to electric charge and current in this frame.
Polarization gives vertices −eF and −ecJ. Their matrix elements on the
right column labels multiply the identity. Changing that basis at each
momentum gives links W(p)†W(k) whose product around any closed path is
the identity for the full two columns. Physical rotations act as Z → UZU†
and a 2π rotation returns Z. The two columns alone do not establish an
electron spin doublet or fermionic statistics.

For static nonzero transfer in vacuum Coulomb gauge, eliminate the scalar
and transverse vector potentials. The source action has terms −ρφ + j·A.
The field terms are ε₀[(grad φ)² − c²(curl A)²]/2. The stationary potentials
are ρ/(ε₀q²) and j/(ε₀c²q²) for transverse j. The negative cross term in
the on-shell action gives the interaction in normalization volume V,

    e² (F₁F₂ − J₁·J₂)/(ε₀ V q²).

For exchanging two plane waves the second vertex is the conjugate. Thus
|F|² − |J|² = −q²/(2K²). The electric contribution alone is nonnegative.
The complete static exchange integral times V is −e²/(2ε₀K²), about
−0.001349 eV Å³ at the test carrier. With **additional** antisymmetrization
of fermions with two labels, the label triplet minus singlet is −2 times
that integral. This volume-dependent matrix element gives no local
material exchange energy. No bare vertex here changes the right label.

For opposite pairs (k,−k) and (p,−p), choose the reversed left columns
by T. Density conjugates and current changes sign under conjugation, so
the direct numerator is |F|² + |J|² = 2. Interchanging the outgoing legs
introduces a minus sign through T² = −I. Removing e²/(ε₀V) leaves

    D = 2/|k−p|²,     X = −2/|k+p|²,     symmetric/antisymmetric D ± X.

WX09. Test N evenly spaced directions on a cone of transverse radius κ
and height √(K²−κ²), including opposite pairs on the reversed cone.
Subtract a common forward diagonal, which remains unknown. Relative to
the constant harmonic, the direct shift in units of e²/(ε₀Vκ²) equals
−l(N−l) for l = 0,…,N−1. Indeed the angular sum is minus the sum of
sin²(lθ/2)/sin²(θ/2) away from zero. Orthogonality of the N roots of
unity applied to the l-term geometric series gives Nl including the
omitted l². The crossed difference between any two harmonics is at most
Nκ²/(K²−κ²), by summing twice the absolute crossed elements. Below one,
the minimum of each channel is at N/2 for even N. Explicit contractions
give 2, 4, 6, 8 for N = 4, 8, 12, 16 at the test period. A four-direction
d-like sign reversal does not persist as a preferred harmonic. These
discrete comparisons have no forward regularization or binding criterion.

Reproduce [the checks](../evaluation/extended_fields.json) with

    python -m wvdm_sc.cli extended-fields --period-a 3.82 > evaluation/extended_fields.json

The [material sensitivity test](EXPANDED_SCREENING.md) deliberately
supplies a separate normalized profile. Neither calculation infers the
missing electric source from energy contrast.
