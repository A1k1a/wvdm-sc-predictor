# What changes when the full plotted YBCO spectrum is retained?

For ideal YBa₂Cu₃O₇, the isotropic phonon calculation at 8192 frequencies
gives **1.4553 K** on the 80 plotted bins. Compressing those same weights
to a single logarithmic energy gives **1.5468 K**. The hypothetical
rest-frequency vertex leaves the displayed results unchanged. In the
separate signed d projection, an upper bound excludes a crossing above
**0.00504 K** for these discrete inputs, even with infinitely many
Matsubara frequencies. These are conditional phonon results. They place
no upper bound on the material's actual transition.

## Independent input and digitization

[Heid et al., Table I and Fig. 5](https://arxiv.org/pdf/0908.4212#page=4)
report the LDA symmetry projections over all bands. The electronic
width is 0.2 eV and the plotted phonon broadening is 1 meV. YB01 reads
the dashed black s path and solid red d path in the reviewed v1 PDF,
using the axes at 0 and 80 meV and at 0 and 0.01 per meV. Each path
has 80 points. The largest displacement from 1 meV bin centers is
0.0037 meV or less. A checksum prevents silent changes of figure layout.

YB02 integrates the two piecewise linear curves between their first and
last points. The s and d areas are 0.245588 and 0.022208, respectively.
Both round to the independent entries in Table I, 0.246 and 0.022.
For the positive s density ρ in inverse meV, use the logarithmic moment

    ln(Elog/meV) = ∫ ρ(E) ln(E/meV) dE / ∫ ρ(E) dE.

The source defines a coupling density that integrates directly to λ.
There is no second factor of 1/E. See also [the logarithmic moment
definition on p. 7](https://arxiv.org/pdf/2503.07929v1#page=7).
Using 1, 4, 16 and 64 trapezoid subdivisions per segment gives
28.55756, 28.55178, 28.55141 and 28.55139 meV. The [21-system
comparison](LOOP_KERNEL.md) uses the tabulated λ and the rounded
28.55 meV, giving 1.5578 K. This derived moment has no published
error bar. The signed d density is never used as a probability density.

YB03 independently treats each point as the density at the center of a
1 meV bin. The s mass is 0.245562, its logarithmic energy is 28.55812 meV
and the signed d mass is 0.022231. Both areas still agree with the table
at its stated precision. The multi-line and compressed controls below
use these same unscaled bins. Neither interpolation nor grid refinement
accounts for missing tails, source broadening, digitization errors or
physical uncertainty. The authors report d coupling 0.027 when reducing
the electronic width to 0.1 eV. No rescaling of the plotted curve follows.

## Frequency-dependent comparison

YB04 extends [the single-mode matrix](PAIR_SCALE.md) by linearly adding
the pairing and self-energy contributions of the individual phonon lines.
Let Eᵢ be a center energy, Aᵢ the s weight in that bin and Bᵢ the s or
signed d weight. Write

    yⱼ = 2πj kBT,    Dᵢⱼ = Fⱼ² / [1 + (yⱼ/Eᵢ)²],
    Mⱼ = Σᵢ Aᵢ Dᵢⱼ,    Pⱼ = Σᵢ Bᵢ Dᵢⱼ,    wₙ = 1/√(2n+1),
    Hₙₘ = wₙwₘ [P|n−m| + Pₙ₊ₘ₊₁ − δₙₘ (M₀ + 2 Σⱼ₌₁ⁿ Mⱼ)].

All energies share units. Fⱼ equals one in the conventional arm and
1/[1+(yⱼ/mₑc²)²] in the [hypothetical arm](LOOP_KERNEL.md). This
includes both vertices. The crossing criterion is a largest eigenvalue
of one. The couplings are already inside H. With one s line the formula
reduces to λ times EP02. The separate d calculation assumes a separable
pairing projection and isotropic normal self-energy. Neither full momentum
dependence nor Coulomb repulsion is included. Both arms omit any extra
fitted interaction. The bound below needs only a nonnegative summable M.

YB06 uses the same convolution and 48 bisections as WP03, with the largest
bin center as reference energy. The two independent cutoffs in the table
share values for convenience. N limits the s solver. L splits a bound
that retains the entire d tail.

| N or L | s conventional (K) | s loop (K) | d crossing excluded strictly above (K, rounded up) |
|---:|---:|---:|---:|
| 128 | 1.446395 | 1.446395 | 0.11224 |
| 512 | 1.455231 | 1.455231 | 0.03593 |
| 2048 | 1.455276 | 1.455276 | 0.01243 |
| 8192 | 1.455276 | 1.455276 | 0.00504 |

The last s shift is about 1.7 × 10⁻⁷ K. This measures numerical drift only.
Printed digits support regression checks. Resolving a difference between
the vertices at this precision would require control of the physical inputs.

## A bound including the d tail

For the supplied discrete lines set b = Σ|Bᵢ| and h = Σ|Bᵢ|Eᵢ. The d
spectrum gives b = 0.075713, larger than its signed integral. Drop the
negative semidefinite mass term to bound the quadratic form above.
Since 0 ≤ Dᵢⱼ ≤ 1, the absolute value of the remaining matrix entries is
at most 2b wₙwₘ. Cauchy–Schwarz gives the finite YB05 upper bound
2b Σₙ₌₀ᴺ⁻¹ wₙ². At N = 8192 this is 0.830907 or less. It grows with N.

For YB07 apply 2|xₙxₘ| ≤ xₙ² wₘ/wₙ + xₘ² wₙ/wₘ to the symmetric
absolute matrix. The resulting weighted row sum removes wₙ and leaves
wₘ² in each term. For m < L use the previous bound. For m ≥ L replace
wₘ² by 1/(2L+1). Reflection m → −m−1 combines the two transfer indices
into a subset of the integers without duplicating sites. For each line
at positive T the sum of its Lorentzian over the integers is bounded by
the central value plus twice its integral over the positive half-line,
giving 1 + Eᵢ/(2kBT). The vertex has magnitude at most one. Hence

    sup spectrum(H) ≤ U + h / [2 kBT (2L+1)],
    U = 2b Σₘ₌₀ᴸ⁻¹ wₘ² + b/(2L+1).

The absolute bound for finitely supported vectors extends by density.
The mass diagonal is bounded at each positive T. At L = 8192 the right
side is approximately 0.83091069 + (0.000851505 K)/T. Solving for a
bound strictly below one gives the YB08 exclusion above 0.005036 K.
No crossing is inferred below the limit. The proof applies to the
discrete lines as given. A different spectrum requires a fresh bound.

## Reproduce

From the checkout obtain [the exact source PDF](https://arxiv.org/pdf/0908.4212v1).
Keep it outside version control. Then run

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.ybco_spectrum /path/to/ybco.pdf > ybco.json
python -m pytest -q tests/test_spectral_kernel.py
```

The [archived results](../data/ybco_spectrum.json) contain the checksum,
moments, roots, residuals and tail bounds. Tests use an independent dense
matrix with different signed pairing and positive mass spectra. They also
check the single-line limit and consistency with the label-free registry.
