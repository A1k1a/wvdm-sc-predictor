# How well can a shared response reproduce the references?

A shared positive, nonincreasing frequency response acting alone cannot
give R² above **0.814057** on the 69 positive reference intervals below
when each material is represented by its printed single phonon pole.
This remains true for *any* choice of a target inside each interval.
The [calculation](phase_audit.py) uses no fitted response function. The
[archive](phase_checks.json) records an upper bound on a possible score,
not an achieved score. The 69 cases and the project's 21 systems have
different selection rules and temperature ranges.

This test concerns one proposed role for an internal electronic response.
It cannot exclude other WvdM mechanisms, establish their existence or
assign the discrepancy to a particular interaction. In particular, the
[finite-band calculation](../docs/SCREENED_ONSET.md) goes beyond the test
by including electronic structure and a separate screened interaction.

## Evidence and sensitivity

JP03 and JP06 use [Bercx et al., supplemental section 7](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf#page=17).
The 250 entries on pages 18–267 are selected upstream for successful
isotropic calculations. The audit uses the printed coupling λ, log energy
E in meV and experimental temperature range in K. Calculated temperatures
are excluded from the comparisons. Of 82 entries tagged
`known-exp-structure`, four have no reference and nine include zero.
The remaining 69 have strictly positive endpoints. None of this
constitutes a blind test, and compositions may overlap other datasets.

The source marks 27 of the 69 structures as confirmed. We also reviewed
their notes. In a separate sensitivity check, we flagged 15 pages with
composition, order, stability, relaxation or source-traceability issues.
For example, [page 34](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf#page=34)
compares perfect VC with carbon-deficient VC₀.₈₂. The archive lists
the flags. The remaining 12 still carry sample and model uncertainty.
The flags never enter a solver.

[YB₂C₂ on page 240](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf#page=240)
has a 3.6 K reference. [Michor et al.](https://iopscience.iop.org/article/10.1088/1742-6596/150/5/052160)
found a 1.0 K bulk transition and attributed the 3.6 K resistive anomaly
to traces of YC₂ in their sample. We retain the printed case and test
the 1.0 K reference separately, with identical phonon inputs.

Each count is a lower bound on the number of missed intervals when
each end is expanded outwards by the specified amount. An absent positive
root counts as a miss. Score bounds require a root for every record.

| References | Count | 0 K | 1 K | 2 K | 5 K |
| --- | ---: | ---: | ---: | ---: | ---: |
| As printed | 69 | 45 | 27 | 14 | 3 |
| YB₂C₂ at 1.0 K | 69 | 44 | 28 | 14 | 3 |
| Structure confirmed | 27 | 17 | 14 | 10 | 3 |
| After note review | 12 | 8 | 7 | 4 | 2 |
| Any one of those 12 removed | 11 | 7 | 6 | 3 | 1 |

JP08–10 give the following conservative bounds. Each sensitivity column
changes only one condition from the fixed case. The last two columns
recompute the variance and the conflict graph on the remaining records.
The ±10% column allows independent relative transfer errors at every
positive lag and temperature subject to the ordering assumptions below.
The radius is a stress test with no claim of measured uncertainty.

| References | MAE ≥ (K) | R² ≤ | R² ≤ with ±10% | R² ≤ after any single deletion | R² ≤ without MgB₂ |
| --- | ---: | ---: | ---: | ---: | ---: |
| As printed | 1.245652 | 0.814057 | 0.851120 | 0.841913 | 0.779407 |
| YB₂C₂ at 1.0 K | 1.253043 | 0.814886 | 0.852279 | 0.842538 | 0.781264 |
| Structure confirmed | 1.986666 | 0.792238 | 0.830067 | 0.824695 | 0.749770 |
| After note review | 2.247500 | 0.873325 | 0.896487 | 0.901924 | 0.730749 |

A separate check on the ten [JARVIS references](../docs/BROAD_SCAN.md#comparison-test-after-solving)
uses the V versus V₃Si conflict alone. A shared response forces at least
one error above 5 K on the original grids. That gives R² ≤ 0.928811.
Even allowing each material to use either its grid or its pole gives an
error above 4 K and R² ≤ 0.954439. Those bounds use the [JV17
certificates](shared_response.json) with no MC3D inputs.

## Derivation and checks

JP01 assumes the [JV01–03 isotropic kernel](../docs/BROAD_SCAN.md#mathematical-checks)
with the same phonon transfer in pairing and the normal self-energy,
no additional interaction, and the same block size or infinite limit.
A hit requires a positive temperature where the top eigenvalue equals
one inside the expanded reference interval. Identifying that onset with
the observed transition is a hypothesis. Each material has a different
phonon pole. Only the vertex function F is shared. For j ≥ 1 use

    Dᵢⱼ(T) = λᵢ / (1 + (2πj kB T / Eᵢ)²)
    filtered transfer = Dᵢⱼ(T) F(2πj kB T)².

For two intervals compare t = upper(A) + d and u = lower(B) − d with
0 < t < u. The ratio D_A(t)/D_B(u) is fractional linear in j².
Its infimum R is the lesser of its value at j = 1 and its limit
λ_A E_A² u² / (λ_B E_B² t²). We use the source decimals as rationals,
the SI value of kB in meV/K, and the JV15 rational bounds on π. For the
first ratio, round π down in the numerator and up in the denominator.
A lower bound R > 1 survives any common positive nonincreasing F.
JV03 and homogeneity give r_A(t) ≥ R r_B(u) for the two top eigenvalues.
Simultaneous hits require r_A(t) ≤ 1 and r_B(u) ≥ 1, a contradiction.
With relative perturbations bounded by η, require R > (1+η)/(1−η).
Transfers must remain positive, summable, nonincreasing in lag and
decreasing with temperature, with the same normal and pairing kernel.

One example after the note review is [V₃Pt](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf#page=44)
against [MgB₂](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf#page=48).
The printed references are 3 and 39 K. At d = 10 K the comparison
temperatures are 13 and 29 K and R ≥ 1.013708. At least one error
exceeds 10 K if both roots exist. The supplement itself shows how
sensitive MgB₂ is to resolving anisotropy. The larger 13 K conflict
involving VC is confounded by sample composition.

JP02 constructs disjoint chains of conflicting records by bipartite
matching. It verifies every pair within each chain. Each chain of length
k forces at least k−1 misses. This bound requires no optimal matching.
JP05 varies the half-width over integer K for single-pair witnesses.
For scores, JP09 finds the last certified width for each pair on a
0.01 K grid by bisection. Each ratio bound decreases with width.
Rebuild the chains at every distinct positive last width. The independent
[JP07 test](../tests/test_phase_audit.py) checks all 4,096 subsets of
the 12 reviewed cases and uses direct cross products at each grid point
for both perturbation cases. A subset without an edge need not admit
a shared response.

For any selected references yᵢ inside [lᵢ,uᵢ], let eᵢ be the absolute
error. At widths 0 = d₀ < d₁ < …, the verified lower bound mⱼ on the
number of errors above dⱼ gives, for p = 1 or 2,

    Σᵢ eᵢᵖ ≥ Lₚ = Σⱼ mⱼ (dⱼᵖ − dⱼ₋₁ᵖ).

This follows by summing the increments up to each error. It never
counts the same error twice within a width. Let c be the average of
the interval midpoints. The reference sum of squared deviations around
its own mean is at most B = Σᵢ max((lᵢ−c)²,(uᵢ−c)²). Thus MAE ≥ L₁/n,
and for nonzero reference variance R² = 1 − SSE/SST ≤ 1 − L₂/B.
This is the coefficient of determination without rescaling predictions.
No Pearson correlation is used. All deductions are conditional on the
printed inputs, with unknown physical errors from the single-pole
approximation, measurements and sample identity.

## Looking up the static-window candidates

JP04 checks the [15 dual witnesses at 10 K](../docs/STATIC_WINDOW.md).
Two are sheets. LiBe₂Ru changes space group from 123 to 99 when the
symmetry tolerance changes from 10⁻⁵ to 10⁻⁶ Å. Of the other 12, nine
lack a match. Only MoN, NbRu₃C and TaS have possible links by reduced
composition and space group. Their source categories differ. Matching
these fields cannot identify a sample or transfer its temperature.

Both 20 K witnesses require particular care.

- JVASP-16897 is hexagonal MoN, group 187. [Page 18](https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf#page=18)
  lists a 4–6 K experimental range for δ₁-MoN and raises the issue of
  order. [Diffraction work](https://www.sciencedirect.com/science/article/pii/S0022459606003100)
  discusses disorder in the nitrogen layers.
- JVASP-19694 is cubic VRu, group 221. [Marezio et al.](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.4.2825)
  observed a tetragonal distortion on cooling in ordered near-equiatomic
  alloys. The low-temperature structure needs independent verification.

Neither the flat frequency window nor a corresponding 20 K bulk
transition has been established for either structure.

## Reproduce

Use the installed checkout, Poppler's `pdftotext` with UTF-8 output and
the [pinned bulk archive](../docs/BROAD_SCAN.md#reproduce-the-scan).
Only derived results are checked in. Both external files are hashed
before parsing.

```sh
curl -fL 'https://journals.aps.org/prxenergy/supplemental/10.1103/sb28-fjc9/SI2_21082025033827.pdf' -o /tmp/phases.pdf
export OPENBLAS_NUM_THREADS=1 SPGLIB_OLD_ERROR_HANDLING=0
python -m evaluation.phase_audit /tmp/phases.pdf /tmp/3d.zip > /tmp/phase_checks.json
cmp /tmp/phase_checks.json evaluation/phase_checks.json
SC_AUDIT_SUPPLEMENT=/tmp/phases.pdf python -m pytest -q tests/test_phase_audit.py
```
