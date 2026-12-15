# Can a pair of internal oscillators bind two charges?

**Two simple mechanisms fail different tests.** Stable isotropic dipole
induction leaves equal charges repelling in vacuum. Two local internal flips
can lower the energy, but their difference frequency lives in an excited
sector and the flips preserve the charge at each site. Neither mechanism
supplies a microscopic coupling for a mobile superconducting pair.

These are conditional extensions of the [low-frequency analysis](LOW_FREQUENCY.md).
The electron model still lacks a stable charged solution with specified core
response. We grant two fixed charges, then test which conclusions follow.
There are no material labels or fitted constants. DP01–09 identify the
assumptions and derivations in the shared formula library.

## Static induction including the cost of polarizing both charges

Take two charges q = −e separated by r in vacuum and let n point from
1 to 2. Use equal, positive, isotropic internal static polarizability
α after subtracting free translation. Define C = q²/(4πε₀), a = α/(4πε₀)
in cubic metres, u = a/r³ and dimensionless dipoles bᵢ = pᵢ/(qr).
Differentiating the Coulomb potential at the two centers gives opposite
charge fields. Differentiating again gives the dipole tensor. Include the
local work pᵢ²/(2α) of each induced dipole. DP01 gives

    U/(C/r) = 1 + (|b₁|² + |b₂|²)/(2u) + (b₁ − b₂)·n
              + b₁·(I − 3nnᵀ)b₂.

The parallel dipole tensor eigenvalue is −2 and the transverse ones are 1.
Symmetric and antisymmetric combinations give Hessian eigenvalues
1/u ± 2 and 1/u ± 1, the latter twice each. **Strict stability requires
0 < u < 1/2**. The rigid limit has zero dipoles. At u = 1/2 a symmetric
mode softens even though the fields of the two equal charges point in
opposite directions at the two sites and drive only the antisymmetric
longitudinal mode.

Setting the derivatives to zero gives b₁ = −b₂ = −u n/(1+2u). Substitution
and radial differentiation at fixed a yield DP02–03,

    Umin/(C/r) = (1+u)/(1+2u) > 3/4,
    Fout/(C/r²) = (1+2u²)/(1+2u)² > 0.

For comparison see [the polarizable ion calculation, Eq. 2.12](https://arxiv.org/pdf/cond-mat/0606052#page=3).
The force includes the r dependence of u. The minimized potential and
nonnegative relative kinetic energy have a nonnegative quadratic form on
the stable domain, assuming no attractive boundary term. The separated
threshold is zero. This excludes negative-energy binding **in this static
model**. Overlap, higher multipoles, dynamical dispersion, the ionic
environment and collective screening are outside the argument.

### How large could the static reduction be?

OP05–06 use a separate mechanical control from the unversioned workspace
file `wvdm-optics/CORE.md`. For a positive mass matrix with one translation
per axis and stable internal modes, resolve the driven displacement in
mass-normalized eigenvectors. At zero frequency each internal mode contributes
its squared charge projection divided by its squared frequency. For diagonal
masses the sum of projections squared is the squared norm of the
mass-weighted charge vector after removing translation. Charge proportional
to inertia gives zero residual. This check does not assign a charge profile.

DP04 borrows the [explicit hypothesis of a high-frequency budget](PAIRING_CHANNELS.md#2-direct-dynamic-interactions-at-atomic-separation).
Assume a residual weight at most e²/mₑ on modes of frequency at least
Ω₀ = mₑc²/ℏ. Bounding every denominator below by Ω₀² gives
a ≤ a₀ = C/(mₑΩ₀²). For u₀ = a₀/r³ < 1/2 the reduction is at most
(C/r)u₀/(1+2u₀) by monotonicity. At the illustrative spacing 3.82 Å this
is **2.84 × 10⁻¹¹ eV** against **3.77 eV** bare repulsion. The sign result
above is independent of this budget. The size estimate depends on both
unverified assumptions. This is the response to a static monopole field.
The earlier virtual dispersion calculation concerns a different process.

## Where does a difference frequency appear?

For a separate diagnostic DP05 assumes two localized two-level systems,
each retaining its electric charge in both states. With internal excitation
numbers nᵢ, flip matrices Xᵢ, positive gaps Eᵢ and real coupling g, take

    H = E₁ n₁ + E₂ n₂ + g X₁ X₂.

The interaction connects 00 to 11 and 10 to 01. With S = E₁+E₂ and
D = |E₁−E₂|, the even and odd splittings are √(S²+4g²) and √(D²+4g²).
Both blocks have trace S. Since S > D, the ground state is even and
X₁X₂ preserves parity. Its ground-state lowering relative to g = 0 is

    L = 2g²/(S + √(S²+4g²)) ≤ g²/S.                         (DP06)

Tuning D to zero gives no small denominator in L. DP07 tests the bare
equilibrium spectrum of X₁X₂ at g = 0. Order the gaps E₁ ≤ E₂,
write zᵢ = exp(−Eᵢ/kBT) and Z = (1+z₁)(1+z₂). The upward minus downward
weights follow from the two connected pairs of states and their unit
matrix elements. They are (z₁−z₂)/Z for D and (1−z₁z₂)/Z for S.
At zero temperature the difference line vanishes. Degenerate levels
have equal populations at positive temperature, so the net difference
line also vanishes there. Elastic correlations and driven populations
are separate questions. With both gaps at least mₑc² the log₁₀ upper
bound on the bare difference weight at 295 K is about −8.73 million.
The code keeps the logarithmic bound to avoid numerical underflow.

For a local positive energy cost W, the inequality L > W requires
|g| > √[W(S+W)] by squaring both positive sides (DP08). Taking the
static repulsion floor above and S ≥ 2mₑc² would require over 1.96 keV
in this illustrative comparison. This threshold gives **no estimate of g**.
It requires a separate interaction with a common energy reference. No
instantaneous vacuum coupling at Ω₀ is assumed. Do not add a second
copy of the same polarization energy. Even a local energy gain leaves
charge transport unresolved because both local charge operators commute
with H. No charged phase-locking energy has been derived.

## Reproduction and scope

```sh
wvdm-sc direct-pair --distance-a 3.82 --temperature-k 295
python -m pytest -q tests/test_direct_pair.py
```

The [example output](../data/direct_pair.json) uses the illustrative spacing
and the spectroscopy temperature of [the earlier checks](PAIRING_CHANNELS.md).
They are independent scales. DP09 checks a full six-coordinate Hessian
and a four-state Hamiltonian. NU01 checks the force with two central
difference steps. Floating-point checks supplement the algebra. Material
binding, the microscopic coupling and bulk Tc remain unavailable.

A discriminating next input would be a conserved low-energy current matrix
element between **different charge configurations** in a screened solid.
The same electronic space and polarization channels must be used to compute
the cost of separating the charges. Test transport under a charge twist
and stiffness separately before assigning a transition.
