# A shared internal response fails a cross-material test

For these electron–phonon spectra, **no common positive, nonincreasing
frequency filter applied at both vertices can place all ten isotropic
pairing onsets at the quoted experimental temperatures**. This conclusion
survives arbitrary changes in the filter's energy scale. It requires
identical mass and pairing kernels and zero additional interactions.
Equating pairing onset to bulk order is itself a testable assumption.

The [eight conflicting pairs](../evaluation/shared_response.json) are a
constraint on a proposed extension of WvdM. The electron model supplies
neither the assumed filter nor the input phonon spectra. Crystal-dependent
screening, different angular channels, magnetic interactions, input errors
and loss of phase coherence remain possible explanations. No new free
parameter or bulk transition estimate follows.

## The population and what the temperatures mean

The [JARVIS-SuperconDB archive, v4](https://doi.org/10.6084/m9.figshare.21370572.v4)
contains selected calculations at reported zero pressure. See the
[3D study](https://doi.org/10.1038/s41524-022-00933-1) and
[2D study](https://doi.org/10.1021/acs.nanolett.2c04420).
The authors investigated broadening using known superconductors. This
sample is unsuitable for a blind estimate of discovery performance.
The solver ignores the supplied calculated Tc and all experimental labels.

JV06 uses each original 50-point grid, with energy interpreted in meV,
as a discrete measure. At each positive energy Eᵢ with nonzero ordinate yᵢ,
use weight wᵢ = 2 yᵢ ΔEᵢ/Eᵢ. The width is the average of adjacent
spacings, with a single spacing at each endpoint. A zero ordinate carries
no mass. The grid integration and broadening are approximations with
unknown physical error. The source describes its resampled array as
spanning 0 to 100 meV. We use the original axis, including its actual
upper endpoint, and cross-check its scale against the two reported moments.

| First applicable outcome | 3D | 2D |
| --- | ---: | ---: |
| Source reports unstable | 432 | 98 |
| Invalid grid or nonfinite ordinate | 8 | 0 |
| Negative spectral weight | 58 | 14 |
| Nonzero weight at nonpositive energy | 85 | 30 |
| Eligible for conditional comparison | 475 | 19 |

There is no clipping, smoothing, fitted normalization, discarded positive
tail or substitution for a rejected record. The median ratio of integrated
weight to source λ is 0.9955, spanning 0.787 to 1.271. For the weighted
geometric mean energy divided by kB times the source log temperature,
the median is 1.0030 and the range is 0.662 to 1.858. These discrepancies
matter. As a separate sensitivity control we also run one pole at the
source log energy with the reported λ. This changes both spectral shape
and possibly the moments. It cannot isolate one source of error.

For each representation the joint interval encloses the unfiltered
onset and every normalized positive mixture of WP01 poles with energies
at or above the electron rest energy. All calculations assume isotropic
pairing with no Coulomb term. “Reaches” means the pairing eigenvalue
reaches one at or above the query temperature under those assumptions.
A negative semidefinite correction can only preserve an upper exclusion.
A positive finding gives no guarantee once other interactions are included.

| Query (K) | Both reach | Grid only | Single pole only | Neither |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 223 | 8 | 13 | 250 |
| 10 | 98 | 3 | 8 | 385 |
| 20 | 30 | 1 | 3 | 460 |
| 40 | 3 | 1 | 0 | 490 |
| 77 | 0 | 0 | 0 | 494 |

At 77 K the second moment alone excludes 480 of 494 grids. Including
the actual frequency dependence excludes the other 14. No conclusion
is drawn about rejected structures or unconventional pairing.

All four 40 K grid cases are 3D. The space groups agree at 10⁻⁵ and
10⁻⁶ Å (XT01–02). Temperatures below are rounded outward. The IDs
identify the calculated structures, without asserting synthesizability.

| ID | Formula | Group | Grid (K) | Single pole (K) |
| --- | --- | ---: | ---: | ---: |
| JVASP-16897 | MoN | 187 | 49.60–49.66 | 47.95–48.02 |
| JVASP-36379 | CaB₂ | 191 | 49.76–49.86 | 49.63–49.68 |
| JVASP-91700 | B₂CN | 51 | 41.05–41.15 | 44.31–44.38 |
| JVASP-139314 | LiC | 11 | 44.74–44.83 | 34.88–34.92 |

LiC has a grid/source log-energy ratio of 1.417. Recompute its electron–
phonon spectrum before using it to choose a material. In particular,
the MoN structure here cannot be interchanged with cubic MoN.

## Comparison test after solving

JV11–17 use only the 14 ambient JIDs in
[Choudhary and Garrity, Table 1](https://arxiv.org/pdf/2205.00060#page=8).
The [experimental reference file](../evaluation/jarvis_targets.csv) is
read exclusively by the separate audit. Two records are flagged unstable
(Nb₃Al and YB₆) and two contain negative ordinates (MgB₂ and NbC).
YB₆ also changes symmetry under the tolerance check. The other ten
agree in formula and space group at both tolerances. Their lower
endpoints all exceed the experimental reference. This selected set has
no negative controls, and its sample conditions are incompletely specified.

Let h(T) = 2πkBT. Suppose the only change to a material's positive
transfer Dⱼ(T) is multiplication by the same F(hj)² in pairing and
normal self-energy, with F positive and nonincreasing. At two proposed
onsets tₐ < tᵦ compare material a at tₐ+d and b at tᵦ−d, in that order.
If the first temperature is still no higher than the second and
Dₐⱼ ≥ R Dᵦⱼ for every j ≥ 1 with R > 1, the same inequality holds
after filtering. By JV03 the first eigenvalue is at least R times
the second. Both errors cannot lie within d of their references, since
that would require the first eigenvalue ≤ 1 and the second ≥ 1.

For example V and V₃Si have references 5.3 and 17 K. With d = 5 K
the grid comparison at 10.3 and 12 K gives R ≥ 1.017283. One error
must exceed 5 K. Allowing each material to independently use either
representation still excludes a shared 4 K window. For V and Nb the
two comparison temperatures coincide at 7.3 K. Across all four choices
R ≥ 1.243104. Independent relative perturbations of each transfer by
up to 10% preserve this contradiction provided the resulting kernels
still satisfy the ordering premises. This is a mathematical tolerance,
not an estimate of DFPT uncertainty.

The grid rules out simultaneous exact matches for eight of 45 pairs.
All eight survive the mixed-representation test at d = 0. The single
pole alone adds Ta versus ZrN. Unflagged pairs are undecided. JV13,
JV16 and JV17 use the original decimal strings as rationals. For
xᵢ = (Eᵢ/h)², m = Σwᵢxᵢ, Dⱼ = Σwᵢxᵢ/(xᵢ+j²), we compare the first
63 transfers with outward rounding of each term in units of 10⁻¹².
For j ≥ 64 the ratio is bounded below by
mₐ j² / [mᵦ (max xₐ+j²)], increasing with j. The π enclosure follows
from Machin's identity and alternating arctangent sums. The script
reports the largest tested **integer** d and floors ratios in parts
per million. The rational check is conditional on those exact source
numbers and the energy convention.

As a separate inverse diagnostic (JV14–15), suppose a normalized
positive mixture alone must lower a pairing onset to its reference.
For static probability p below energy G, F ≥ (1−p)F_G. If a finite
block with the single pole G has eigenvalue rG > 1, the mixture
requires p ≥ 1−1/√rG. This also excludes support entirely above G.
Across the ten records the 128-mode upper limits on the lowest
internal energy range from about 5.49 to 34.36 meV. At G = mₑc²
at least 5.4% to 36.9% of the normalized static weight would have
to lie below G, depending on the record. These are separate necessary
conditions. They infer no actual pole or microscopic mechanism. The
audit also reports the minimum operator norm r−1 required of an
additive correction acting alone. All inverse checks are diagnostic
only and are excluded from the input pipeline.

## Mathematical checks

JV01–04 follow the comparison principle in
[Rens, preprint, sections 2–4](https://arxiv.org/abs/2611.20496)
and the [Kiessling–Altshuler–Yuzbashyan formulation](https://arxiv.org/abs/2409.00533).
The preprint discusses parallel work by Kondratev and discloses AI
assistance. We independently checked the finite argument and used
a separate tail estimate. Following the separation of claims and
verifiable artifacts in [OpenAI's math repository](https://github.com/openai/math),
the rational checks live alongside the numerical tests. We make no claim
of a new universal constant or a machine-verified proof of the whole model.

Write qₙ = 2n+1 for n ≥ 0, Dⱼ = Σwᵢ Eᵢ²/(Eᵢ² + j²h²) and
M₂ = ΣwᵢEᵢ². Use D or its filtered counterpart throughout.

    Hₙₘ = [(1−δₙₘ)D|n−m| + Dₙ₊ₘ₊₁ − 2δₙₘ Σⱼ₌₁ⁿ Dⱼ] / √(qₙqₘ).

D₀ cancels exactly. Finite blocks have positive off-diagonals. Taking
absolute values in the Rayleigh quotient gives a positive top vector
v, with eigenvalue r ≥ D₁. Write uₙ = vₙ/√qₙ and introduce any D₀ ≥ D₁
on both sides of the eigenvector equation. The reflected convolution
with D is divided componentwise by r qₙ + D₀ + 2Σⱼ₌₁ⁿDⱼ. This map preserves
positive decreasing u. Reflect about −1/2 and extend by zero. Each
convolution of two decreasing symmetric sequences is a positive
sum of overlap lengths of centered intervals and thus decreases away
from the center. The denominator increases. Iteration from a constant
converges to a positive multiple of u, since conjugation by the positive
fixed vector makes the map strictly positive and row stochastic, contracting
the range of the components. For unit v the coefficient of each Dⱼ
in its Rayleigh quotient is therefore nonnegative,

    2 Σₙ≥ⱼ uₙ(uₙ₋ⱼ − uₙ) + Σₙ₌₀ʲ⁻¹ uₙ uⱼ₋₁₋ₙ ≥ 0.

Use zero extension here. Testing the larger kernel on this vector proves
comparison even with mass subtraction. The bounded infinite operator
has spectral supremum equal to the supremum over finite blocks by
density. Signed projections or an additional interaction need a new
argument for monotonicity.

For γ, the spectral supremum at Dⱼ = 1/j², choose a positive integer
trial u. The smallest and largest ratios (Hv)ₙ/vₙ bracket the finite
value by multiplication with the positive top vector. The square roots
cancel and a common integer denominator clears the squares.
For any Dⱼ ≤ b/j² and S ≥ 2Σⱼ≥₁Dⱼ, split before even N and use Schur
weights 1/√qₙ. Dropping the negative diagonal bounds the tail spectral
top by c = S/(2N+1). This also bounds weighted sums from the head to
the tail. In the reverse direction the first N/2 columns have distances
at least N/2 and the other columns have q ≥ N+1. Weighted Cauchy–
Schwarz gives the squared cross-block norm bound

    t = c [8b Σₙ<N/2 (1/qₙ) / N² + S/(N+1)].

If a bounds the head from above and a > c, completing the square gives
the full upper bound a + t/(a−c). Otherwise use max(a,c)+√t.
For γ use b = 1 and S = 4 by integral comparison. The exact 128-mode
check gives 1.31814 < γ < 1.31853. In general b = M₂/h², and
S = min(4b, πΣwᵢEᵢ/h) by integrating each decreasing propagator.
JV03 then yields kBT ≤ √(γ M₂)/(2π) at onset.

### Turning the WvdM response test into a temperature bound

JV05 and JV08–10 extend [WP01–06](LOOP_KERNEL.md) to a probability
mixture of FΩ(z) = Ω²/(Ω²+z²) with Ω ≥ G, normalized at zero.
For a = 2M₂/G² the transfer change is at most min(a,b/j²).
The local diagonal changes by at most a. Sum the first L columns
of the nonlocal change with the same Schur weights, bounding their
harmonic sum by an integral. Each remaining distance occurs at most
twice, including reflection. Splitting the distance sum at L yields

    B(T) = a [3+ln(2L−1)] + 2(aL+b/L)/(2L+1).

This bounds the operator norm at any truncation and in the infinite
limit. Even a common bounded self-adjoint addition preserves the
absolute eigenvalue difference bound. The following temperature result
assumes no such addition.

For any unfiltered finite root t in [l,u] with l > 0 use
S = πΣwᵢEᵢ/h(l) and K = ceil(S). The top vector at t satisfies
1 ≤ SΣuₙ² ≤ S(Ku₀² + 1/(2K+1)) by the reflected row sum and normalization.
Thus u₀² ≥ 1/(2SK). Lowering t by a fraction ε ≤ 1/2 increases D₁ by
at least εA where A = h(l)² ΣwᵢEᵢ²/(Eᵢ²+h(u)²)². Its coefficient
is at least u₀² and every other change is favorable. Use B(l/2)
with L = ceil(G/(√2 h(l/2))). For ε = 2SK B(l/2)/A ≤ 1/2 the
filtered root can fall by at most uε kelvin.

This holds uniformly for all sufficiently large blocks once a lower
finite witness and an upper infinite exclusion are available. Finite
roots increase with block size. At any infinite crossing, large blocks
have top values approaching one and the same row-sum argument gives
a uniform positive lower bound on u₀². Cooling by any fixed fraction
then increases the first transfer strictly, giving a finite witness
below the crossing. The finite roots therefore approach the infinite
onset for either kernel. No extrapolation of a tiny floating subtraction
is needed.

## Reproduce the scan

Use the pinned bulk and sheet ZIP files from the dataset above. Run
from an installed checkout. The CLI verifies both SHA-256 hashes before
using their contents. The output metadata records the theory revision.
Only the derived summaries are checked in.

```sh
curl -fL 'https://ndownloader.figshare.com/files/38307921?download=1' -o /tmp/3d.zip
curl -fL 'https://ndownloader.figshare.com/files/38950433' -o /tmp/2d.zip
export OPENBLAS_NUM_THREADS=1 SPGLIB_OLD_ERROR_HANDLING=0
wvdm-sc spectrum-scan --bulk /tmp/3d.zip --sheet /tmp/2d.zip \
    --temperature-k 4 10 20 40 77 > /tmp/spectra.json
python scripts/summarize_spectra.py /tmp/spectra.json > /tmp/scan.csv 2> /tmp/meta.json
python -m scripts.check_shared_response /tmp/3d.zip > /tmp/checks.json
```

See [results](../evaluation/spectrum_scan.csv) and [metadata](../evaluation/spectrum_meta.json).
Blocks double from 32 to 256. Bisection retains separate finite lower
witnesses and infinite upper exclusions. Of 494 grid intervals, 351
reach the requested 0.1 K width. The widest spans at most 0.88 K.
A missing positive lower endpoint is left blank. For 446 grids the
temperature-shift bound is available, with median 1.56 × 10⁻⁸ K.
The remaining 48 have no such claim. Near an ambiguous query the
solver tests the eigenvalue directly at twice the maximum order and
can still return unresolved.

Repeat with `--max-n 512 --width-k 0.05`. All 988 intervals overlap
their first-pass counterparts and all 4,940 query decisions agree.
The inverse check compares blocks of 64 and 128. Only the γ certificate
and the transfer order checks use exact arithmetic. Material intervals
use ordinary floating point and bound truncation under the model.
They exclude neither floating-point error nor physical uncertainty.

The next input to seek is a matched screened interaction and electronic
density of states for each crystal, including magnetic and nonsuperconducting
controls. Compare them before proposing an extra internal vertex. Keep
a separate test for momentum dependence and sign-changing pairing.
