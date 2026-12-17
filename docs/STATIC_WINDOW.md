# Can arbitrarily strong static repulsion suppress the instability?

**Sometimes even infinite repulsion on a specified flat frequency window
cannot do so.** The test is an exact lower bound for the stated projection.
Its most useful result is a counterexample in vanadium. The same test
gives two conditional witnesses at 20 K across the 494 eligible records
from the [positive-spectrum scan](BROAD_SCAN.md).

## Results and interpretation

Each run keeps the original fixed spectral measure and a separate
single-pole control. We ask whether a signed trial gives a pairing
eigenvalue above one at a specified temperature, for every static
interaction satisfying the window condition below. Each sufficient
window starts at the lowest fermionic frequency. Its upper energy is
rounded **up**. The size is a requirement on a model that one wants to
test. No such flat window has been independently verified in the crystals.

| Query | Records | Grid witness | Pole witness | Both |
| --- | ---: | ---: | ---: | ---: |
| 10 K | 494 | 16 | 21 | 15 |
| 20 K | 494 | 2 | 2 | 2 |

| 20 K structure | Sufficient span for both | Grid lower bound | Pole lower bound |
| --- | ---: | ---: | ---: |
| MoN, JVASP-16897 | 11.084 eV | 1.070664 | 1.091196 |
| VRu, JVASP-19694 | 22.173 eV | 1.000961 | 1.016908 |

Both spans are large. The very small VRu margin could be lost to source
uncertainty. The [integer trials](../evaluation/static_scan.json) count
structures, including different phases of a composition. For MoN the 10 K
test already succeeds for a common span of 1.384 eV. The trials bound a
normal-state instability **at** the test temperature. We assume neither
monotonicity under repulsion nor the existence of phase coherence.
An unsuccessful search leaves the result open.

We repeated the test [separately](../evaluation/static_controls.json) at
the ten accessible experimental references from
[Choudhary and Garrity, Table 1](https://arxiv.org/pdf/2205.00060#page=8).
V at 5.3 K has lower bounds 1.010850 and 1.024770 for the two inputs
once the static form extends through 1.468 eV. Ta at 4.5 K requires
19.959 eV in our dyadic search. These are sufficient spans, without a
claim of minimality. A model meeting the assumptions cannot place
its leading linear crossing at those exact temperatures. V also has
a witness at 10 K for a wider window. This illustrates why a witness
cannot establish a material Tc. An energy-dependent interaction,
the normal self-energy, nonconstant electronic density of states,
magnetic fluctuations, input errors and the difference between pairing
and ordering remain distinct possibilities. The
[finite-band calculation](SCREENED_ONSET.md) relaxes the flat projection.

## Proof and verification

JC01–05 use the density-weighted reciprocity and matched mass and pairing
conventions of the [SuperMatics multiband supplement](https://github.com/SuperMatics-Inc/eliashberg-uniqueness).
Its attractive-model uniqueness theorem has a different scope. We use
only the stated hypotheses and give the compression argument here.

For a finite patch decomposition with positive probabilities pₐ summing
to one, impose pₐ Dₐᵦⱼ = pᵦ Dᵦₐⱼ. Write dₐⱼ = Σᵦ Dₐᵦⱼ, qₙ = 2n+1.
In the p-weighted inner product the linear operator has entries

    [Dₐᵦ,|n−m| + Dₐᵦ,ₙ₊ₘ₊₁
     − δₐᵦ δₙₘ (dₐ₀ + 2Σⱼ₌₁ⁿ dₐⱼ) − 2 Cₐᵦ] / √(qₙqₘ).

The static form C is weighted self-adjoint and independent of both
frequencies on the trial block. Its momentum dependence and size
are arbitrary. The normal-state diagonal shown here must remain valid.
These hypotheses describe a Fermi-surface projection with flat energy
integration. In particular the bound does **not** apply to arbitrary
W(ξ,ξ′) in a finite electronic band.

Choose the same vₙ = √qₙ uₙ on every patch, supported on n < N. The
denominator is Σ qₙ uₙ². Patch averaging the phonon terms gives exactly
JV01 with Dⱼ = Σₐ pₐ dₐⱼ. Thus allowing patch variation at fixed averaged
kernel can only raise the variational maximum relative to this trial.
This one-sided statement gives no anisotropic upper bound and carries
no conclusion about a d-wave channel. A patch-independent WvdM filter
commutes with this compression. The Coulomb numerator is
−2(Σₐᵦ pₐ Cₐᵦ)(Σₙ uₙ)², which vanishes exactly for a zero-sum trial.
Zero extension handles every larger block with the same principal part.

In the compressed problem project perpendicular to 1/√qₙ, and use the
FFT operator to propose a signed vector. The sign change is in frequency.
It carries no angular symmetry label. Round u times 10⁷ to integers
and repair the first entry to make their sum exactly zero. With zero
extension, the coefficient of Dⱼ in the numerator is

    Qⱼ = 2 Σₙ≥ⱼ uₙ uₙ₋ⱼ + Σₘ uₘ uⱼ₋₁₋ₘ − 2 Σₙ≥ⱼ uₙ².

The checker bounds every transfer for 1 ≤ j < 2N using the source
decimals, exact SI constants and the rational π enclosure of JV17.
For positive Qⱼ it takes the lower transfer bound, including a factor
[1 + (2πjkBT/G)²]⁻² with G = 500 keV, rounded down from the
[CODATA rest energy](https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev).
This covers the unfiltered and normalized, positive mixtures with
poles at or above the rest energy. Negative coefficients take the
unfiltered upper bound. Cauchy–Schwarz bounds all integer convolution
intermediates by 5 Σuₙ². The final sums use arbitrary-precision integers.
The reported millionths are floored. Only positive witnesses are saved.
Source and model uncertainty are outside the integer certificate.

## Replay

Use the [two pinned ZIPs](BROAD_SCAN.md#reproduce-the-scan).
Each proposal search starts at 2,048 modes for fixed queries or 8,192
for the separate reference check and halves the block while successful.
The verifier recomputes the bounds directly from the archived vectors
without an eigensolve. It checks the positive claims only. Rerun the
search to check coverage.

```sh
export OPENBLAS_NUM_THREADS=1
python -m scripts.check_static_window /tmp/3d.zip /tmp/2d.zip > /tmp/static_scan.json
python -m scripts.check_static_window /tmp/3d.zip /tmp/2d.zip --posthoc > /tmp/static_controls.json
python -m scripts.check_static_window /tmp/3d.zip /tmp/2d.zip --verify evaluation/static_scan.json
python -m scripts.check_static_window /tmp/3d.zip /tmp/2d.zip --verify evaluation/static_controls.json
```
